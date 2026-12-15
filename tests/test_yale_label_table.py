"""The merged lookup table for a surface atlas must name each parcel once.

Several published atlases ship the *same* whole-brain colour table in both
hemispheres' annotation files. The Yale set is the worked example: each of
``YBA_696_LH_fsaverage.annot`` and ``YBA_696_RH_fsaverage.annot`` carries all
650 names (324 ``L_*`` and 326 ``R_*``), and the vertices of each file index a
disjoint half of it -- LH uses 0-323, RH uses 324-649.

Writing the whole colour table into each hemisphere's GIFTI therefore makes
every parcel appear twice in the merged lookup table, once per hemisphere, so
half the rows carry a ``hemi`` that contradicts the ``L_``/``R_`` prefix in the
name. That is the ``LL``/``RR`` symptom.

These tests need no freesurfer subject and no connectome-workbench: the
``wb_command -label-to-volume-mapping`` step is stubbed with a volume built
from the keys the GIFTI itself declares, which is what workbench would paint.
"""

import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "contactseg" / "workflow" / "scripts"
ATLASES = Path(__file__).resolve().parents[1] / "contactseg" / "resources" / "atlases"
sys.path.insert(0, str(SCRIPTS))

from annot_to_label_gii import annot_to_label_gii  # noqa: E402
from surface_atlas_to_volume import (  # noqa: E402
    merge_hemispheres,
    write_lookup_table,
)

HEMIS = ("L", "R")
ANNOTS = {"L": "YBA_696_LH_fsaverage.annot", "R": "YBA_696_RH_fsaverage.annot"}
KEY_OFFSETS = {"L": 1, "R": 1000}
STRUCTURES = {"L": "CORTEX_LEFT", "R": "CORTEX_RIGHT"}


def _require_atlas(hemi):
    path = ATLASES / ANNOTS[hemi]
    if not path.exists() or path.stat().st_size < 10_000:
        pytest.skip(f"{path.name} missing or a git-lfs pointer; run `git lfs pull`")
    return path


def _background_key(label_gii):
    """The key workbench writes outside the ribbon: the unlabelled entry."""
    labels = nib.load(label_gii).labeltable.labels
    for entry in labels:
        if str(entry.label) in ("???", "Unknown", "unknown"):
            return int(entry.key)
    return 0


def _paint_volume(label_gii, out_nii, background, shape=(24, 24, 24)):
    """Stand in for ``wb_command -label-to-volume-mapping``.

    Workbench writes, for each voxel inside the ribbon, the key of the parcel
    covering it, and the unlabelled key everywhere else. The stub does the
    same: it fills the grid with ``background`` and then writes one voxel for
    every non-background key the GIFTI declares, so the volume carries exactly
    the keys that hemisphere claims.
    """
    keys = [int(e.key) for e in nib.load(label_gii).labeltable.labels]
    keys = [k for k in keys if k != background]

    data = np.full(shape, background, dtype=np.int32)
    flat = data.reshape(-1)
    # leave the grid corners as background so detect_background() finds it
    for i, key in enumerate(keys, start=1):
        flat[i] = key

    nib.save(nib.Nifti1Image(flat.reshape(shape), np.eye(4)), out_nii)


@pytest.fixture
def built(tmp_path):
    """Run the real pipeline end to end, with the workbench step stubbed."""
    giis, vols = [], []
    for hemi in HEMIS:
        annot = _require_atlas(hemi)
        gii = tmp_path / f"hemi-{hemi}_dseg.label.gii"
        annot_to_label_gii(
            annot=str(annot), output_gii=str(gii), structure=STRUCTURES[hemi]
        )
        vol = tmp_path / f"hemi-{hemi}_dseg.nii.gz"
        _paint_volume(str(gii), str(vol), background=_background_key(str(gii)))
        giis.append(str(gii))
        vols.append(str(vol))

    merged = tmp_path / "atlas-Yale_dseg.nii.gz"
    backgrounds = merge_hemispheres(
        vols, [KEY_OFFSETS[h] for h in HEMIS], str(merged)
    )

    tsv = tmp_path / "atlas-Yale_dseg.tsv"
    write_lookup_table(
        giis,
        [KEY_OFFSETS[h] for h in HEMIS],
        list(HEMIS),
        str(tsv),
        backgrounds=backgrounds,
    )
    return pd.read_csv(tsv, sep="\t"), nib.load(merged), giis


def test_each_hemisphere_declares_only_its_own_parcels(built):
    """A hemisphere's GIFTI must not claim the other hemisphere's parcels."""
    _, _, giis = built
    for hemi, gii in zip(HEMIS, giis):
        names = [
            str(e.label)
            for e in nib.load(gii).labeltable.labels
            if str(e.label) != "???"
        ]
        wrong = [n for n in names if not n.startswith(f"{hemi}_")]
        assert not wrong, (
            f"hemi {hemi} GIFTI declares {len(wrong)} parcels belonging to the "
            f"other hemisphere, e.g. {wrong[:5]}"
        )


def test_no_parcel_is_named_twice(built):
    """Every parcel appears exactly once in the merged lookup table."""
    table, _, _ = built
    counts = table["name"].value_counts()
    repeated = counts[counts > 1]
    assert repeated.empty, (
        f"{len(repeated)} parcel names appear more than once, "
        f"e.g. {repeated.head(3).to_dict()}"
    )


def test_hemi_column_agrees_with_the_name(built):
    """The hemi column must not contradict the L_/R_ prefix of the name."""
    table, _, _ = built
    mismatched = table[table["name"].str[:1] != table["hemi"]]
    assert mismatched.empty, (
        f"{len(mismatched)}/{len(table)} rows have a hemi that contradicts the "
        f"name, e.g.\n{mismatched.head(4)[['label', 'name', 'hemi']]}"
    )


def test_every_label_in_the_volume_is_named(built):
    """No key in the segmentation is missing from the lookup table."""
    table, merged, _ = built
    present = set(np.unique(np.asanyarray(merged.dataobj)).tolist()) - {0}
    named = set(table["label"].tolist())
    assert not present - named, f"unnamed keys in the volume: {sorted(present - named)}"


def test_first_left_parcel_survives(built):
    """L_TP1_A is a real parcel (244 vertices), not background."""
    table, _, _ = built
    assert "L_TP1_A" in set(table["name"]), "L_TP1_A was dropped as background"
