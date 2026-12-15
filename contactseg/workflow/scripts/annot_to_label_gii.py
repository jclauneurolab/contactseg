"""Convert a freesurfer annotation to a GIFTI label file.

Keeps the colour table that ships with the annotation, so the parcellation
looks the same in workbench as it does in freeview.
"""

import nibabel as nib
import numpy as np

# name given to the key that collects every unlabelled vertex
UNLABELLED_NAME = "???"


def annot_to_label_gii(annot, output_gii, structure):
    """
    Function that writes a freesurfer annotation as a GIFTI label file.

    Parameters
    ----------
    annot : str
        Path to the freesurfer annotation (e.g. ``lh.aparc.DKTatlas.annot``).
    output_gii : str
        Path to save the GIFTI label file.
    structure : str
        Workbench structure name, e.g. ``CORTEX_LEFT``.

    Returns
    -------
    None
    """

    labels, ctab, names = nib.freesurfer.read_annot(annot)
    names = [name.decode() if isinstance(name, bytes) else name for name in names]

    # Only the entries this hemisphere actually uses belong in its label
    # table. Several published atlases -- the Yale set among them -- ship the
    # same whole-brain colour table in both hemispheres' annotation files, and
    # keeping all of it makes every parcel appear under both hemispheres in
    # the merged lookup table, half of them tagged with the wrong side.
    used = set(np.unique(labels[labels >= 0]).tolist())

    # read_annot returns -1 for unlabelled vertices. They cannot be folded
    # onto 0: an atlas may legitimately hold a real parcel there -- the Yale
    # set's L_TP1_A, 244 vertices -- and everything downstream reads 0 as
    # background, so that parcel would vanish. They get a key one past the end
    # of the colour table instead, which is never a real index in either
    # hemisphere;  surface_atlas_to_volume reads it back from the label table.
    if (labels < 0).any():
        unlabelled = len(names)
        labels = np.where(labels < 0, unlabelled, labels)
        names = list(names) + [UNLABELLED_NAME]
        ctab = np.vstack([ctab, np.zeros((1, ctab.shape[1]), dtype=ctab.dtype)])
        used.add(unlabelled)
    labels = labels.astype(np.int32)

    label_table = nib.gifti.GiftiLabelTable()
    for index, name in enumerate(names):
        if index not in used:
            continue

        red, green, blue, _, _ = ctab[index][:5]
        label = nib.gifti.GiftiLabel(
            key=index,
            red=red / 255.0,
            green=green / 255.0,
            blue=blue / 255.0,
            alpha=1.0,
        )
        label.label = name
        label_table.labels.append(label)

    meta = nib.gifti.GiftiMetaData()
    meta["AnatomicalStructurePrimary"] = structure

    gii = nib.gifti.GiftiImage(meta=meta, labeltable=label_table)
    gii.add_gifti_data_array(
        nib.gifti.GiftiDataArray(
            data=labels,
            intent="NIFTI_INTENT_LABEL",
            datatype="NIFTI_TYPE_INT32",
        )
    )
    nib.save(gii, output_gii)


if __name__ == "__main__":
    annot_to_label_gii(
        annot=snakemake.input.annot,
        output_gii=snakemake.output.label_gii,
        structure=snakemake.params.structure,
    )
