"""Map a surface parcellation into the volume, hemisphere by hemisphere.

Surface atlases (the Yale Brain Atlas, freesurfer's aparc) only exist on the
cortical ribbon, so they are painted into the volume with a ribbon-constrained
mapping between the white and pial surfaces and then merged across
hemispheres. The result is an ordinary segmentation in subject T1w space, which
the contact lookup then reads like any other atlas.
"""

import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd


# how each mode maps a surface atlas into the volume:
#   workers      hemispheres mapped at once
#   voxel_subdiv samples per voxel edge inside the ribbon test, or None for
#                workbench's own default of 3 (so 3x3x3 = 27 samples a voxel)
MODES = {
    "slow": {"workers": 1, "voxel_subdiv": None},
    "parallel": {"workers": 2, "voxel_subdiv": None},
    "fast": {"workers": 2, "voxel_subdiv": 1},
}


def label_to_volume(
    label_gii, midthickness, white, pial, ref_vol, output_nii, voxel_subdiv=None
):
    """Run the workbench ribbon-constrained label to volume mapping.

    The ribbon test is where the time goes: every candidate voxel is split into
    ``voxel_subdiv**3`` samples and each is tested against the shell between
    the white and pial surfaces. Workbench defaults to 3, i.e. 27 samples a
    voxel; 1 tests the voxel centre alone.
    """
    command = [
        "wb_command",
        "-label-to-volume-mapping",
        label_gii,
        midthickness,
        ref_vol,
        output_nii,
        "-ribbon-constrained",
        white,
        pial,
    ]
    if voxel_subdiv:
        command += ["-voxel-subdiv", str(int(voxel_subdiv))]

    subprocess.run(command, check=True)

# the name annot_to_label_gii gives the key that collects unlabelled vertices
UNLABELLED_NAME = "???"


# freesurfer annotations name their unassigned entry "unknown", at key 0;
# that is no region either, while a real parcel at key 0 (Yale) is one
NOT_REGIONS = {UNLABELLED_NAME, "unknown"}


def is_region(name):
    """Whether a label-table name stands for a real region."""
    return str(name).strip().lower() not in NOT_REGIONS

def named_keys(label_gii):
    """The keys each hemisphere's label table names as a region.

    Only these may survive the merge: a voxel holding any other value has no
    row in the lookup table and shows up as an invalid segment. Deciding by
    what the table names, rather than by what the unlabelled key is called,
    keeps this independent of workbench, whose -label-resample moves the
    "???" name to key 0 when that key is free and drops the original entry,
    while the vertices keep the old value.
    """
    keys = []
    for label_file in label_gii:
        keys.append(
            {
                int(entry.key)
                for entry in nib.load(label_file).labeltable.labels
                if is_region(entry.label)
            }
        )

    return keys

def detect_background(data):
    """Return the label value that means "no parcel here" in ``data``.

    Nothing says an atlas has to call its unlabelled region zero. The Yale
    Brain Atlas numbers it 650, and ``-label-to-volume-mapping`` writes that
    key for every voxel outside the ribbon -- which is most of the head. Taking
    zero on faith then makes the first hemisphere claim the whole volume and
    the second one disappear.

    The eight corners of a whole-head grid cannot be cortex, so the value that
    holds most of them is the background. Ties resolve towards the lower value,
    which keeps the ordinary zero-background case answering zero.
    """
    edges = [np.unique([0, size - 1]) for size in data.shape]
    values, counts = np.unique(data[np.ix_(*edges)], return_counts=True)

    return int(values[np.argmax(counts)])


def merge_hemispheres(hemi_niis, key_offsets, output_nii, named=None):
    """Combine per-hemisphere label volumes into one segmentation.

    Surface parcellations usually number their parcels per hemisphere, so both
    hemispheres arrive with the same keys. ``key_offsets`` shifts each
    hemisphere into its own range before merging -- with 1000 and 2000 the
    result carries freesurfer's own ctx-lh/ctx-rh indices. Labels already
    unique across hemispheres take an offset of zero.

    Where the two hemispheres claim the same voxel the first one wins, so the
    (rare) overlap along the midline resolves deterministically rather than by
    file order.

    Returns the background value found in each hemisphere, so the lookup table
    can leave those keys out of the region list.
    """
    if named is None:
        named = [None] * len(hemi_niis)
    merged = None
    affine = None
    backgrounds = []
    for hemi_nii, offset,regions in zip(hemi_niis, key_offsets, named):
        img = nib.load(hemi_nii)
        data = np.rint(np.asarray(img.dataobj)).astype(np.int32)
        background = detect_background(data)
        backgrounds.append(background)
        # Keep a voxel only if it holds a key the label table names, and is
        # not the value workbench filled the untouched grid with (found from
        # the corners). Every surviving voxel then has a row in the lookup
        # table, so no unnamed segment can appear, and a real parcel at key 0
        # (Yale's L_TP1_A) survives whenever the fill is something else.
        keep = data != background
        if regions is not None:
            keep &= np.isin(data, list(regions))
        else:
            keep &= data != 0
        data = np.where(keep, data + offset, 0)
        if merged is None:
            merged, affine = data, img.affine
        else:
            merged = np.where(merged > 0, merged, data)

    out = nib.Nifti1Image(merged, affine)
    out.set_qform(affine, code=1)
    out.set_sform(affine, code=1)
    nib.save(out, output_nii)

    return backgrounds


def write_lookup_table(label_gii, key_offsets, hemis, output_tsv, backgrounds=None):
    """Write the lookup table for the merged volume, from the label tables.

    The parcel names and colours travel with the GIFTI, so they are read from
    it rather than assumed from a hard-coded list. A surface atlas whose
    parcels are not freesurfer's Desikan-Killiany set -- Destrieux, the Yale
    atlas, anything custom -- then names and colours its regions correctly
    without further configuration, including in the viewer colour tables.

    ``backgrounds`` is the per-hemisphere unlabelled key, as found in the
    volumes by :func:`detect_background`. Those keys were dropped from the
    segmentation, so they are not regions and must not be named as ones.
    """
    if backgrounds is None:
        backgrounds = [0] * len(label_gii)

    rows = []
    for label_file, offset, hemi, background in zip(
        label_gii, key_offsets, hemis, backgrounds
    ):
        table = nib.load(label_file).labeltable
        for entry in table.labels:
            if int(entry.key) == background or not is_region(entry.label):            
                continue
            rows.append(
                {
                    "label": int(entry.key) + offset,
                    "name": str(entry.label),
                    "hemi": hemi,
                    # every one of these labels was painted between the white
                    # and pial surfaces, so it is cortical grey matter by
                    # construction. Saying so lets the contact lookup report a
                    # tissue for an atlas that does not use freesurfer indices.
                    "tissue": "GM",
                    "r": int(round((entry.red or 0) * 255)),
                    "g": int(round((entry.green or 0) * 255)),
                    "b": int(round((entry.blue or 0) * 255)),
                }
            )

    pd.DataFrame(rows).to_csv(output_tsv, sep="\t", index=False)


def surface_atlas_to_volume(
    label_gii,
    midthickness,
    white,
    pial,
    ref_vol,
    key_offsets,
    hemis,
    output_nii,
    output_tsv,
    mode="slow",
):
    """
    Function that maps a surface atlas into subject volume space.

    Parameters
    ----------
    label_gii : list of str
        Per-hemisphere GIFTI label files.
    midthickness, white, pial : list of str
        Per-hemisphere surfaces, in the same order as ``label_gii``.
    ref_vol : str
        Reference volume defining the output grid.
    key_offsets : list of int
        Value added to the labels of each hemisphere before merging.
    hemis : list of str
        Hemisphere names, in the same order as ``label_gii``.
    output_nii : str
        Path to save the merged segmentation.
    output_tsv : str
        Path to save the lookup table naming the merged labels.
    mode : str
        One of ``MODES``: how many hemispheres to map at once, and at what
        voxel subdivision.

    Returns
    -------
    None
    """

    settings = MODES[mode]

    with tempfile.TemporaryDirectory() as tmpdir:
        hemi_niis = [
            str(Path(tmpdir) / f"hemi-{i}_dseg.nii.gz") for i in range(len(label_gii))
        ]

        # the hemispheres are independent, and each wb_command call is a
        # subprocess, so threads here really do run them side by side
        with ThreadPoolExecutor(max_workers=settings["workers"]) as pool:
            list(
                pool.map(
                    lambda i: label_to_volume(
                        label_gii[i],
                        midthickness[i],
                        white[i],
                        pial[i],
                        ref_vol,
                        hemi_niis[i],
                        voxel_subdiv=settings["voxel_subdiv"],
                    ),
                    range(len(label_gii)),
                )
            )

        backgrounds = merge_hemispheres(
            hemi_niis, key_offsets, output_nii, named=named_keys(label_gii)
        )

    write_lookup_table(label_gii, key_offsets, hemis, output_tsv, backgrounds)


if __name__ == "__main__":
    surface_atlas_to_volume(
        label_gii=snakemake.input.label_gii,
        midthickness=snakemake.input.midthickness,
        white=snakemake.input.white,
        pial=snakemake.input.pial,
        ref_vol=snakemake.input.ref_vol,
        key_offsets=snakemake.params.key_offsets,
        hemis=snakemake.params.hemis,
        output_nii=snakemake.output.atlas_dseg,
        output_tsv=snakemake.output.lut,
        mode=snakemake.params.mode,
    )
