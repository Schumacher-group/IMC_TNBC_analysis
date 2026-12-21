"""Hand-checkable tests for the contact counting.

Run: python test_mixing.py
"""

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import celltypes
import mixing


def test_counts_on_hand_built_roi():
    """Five cells on a line, spacing 10 um, r = 15 so only adjacent cells touch.

      idx  0            1            2                3              4
      x    0            10           20               30             40
      lab  CD8 T cell   Cancer cell  CD8 T cell       Macrophage     Fibroblast

    Adjacent pairs within r=15: (0,1) (1,2) (2,3) (3,4). Non-adjacent are 20 um
    apart, outside r.

      n_cd8_tumour : (0,1) CD8-Cancer, (1,2) Cancer-CD8            -> 2
      n_cd8_cd8    : none adjacent (0 and 2 are 20 um apart)       -> 0
      n_cd8_immune : (2,3) CD8-Macrophage                          -> 1
                     (0,1)/(1,2) are tumour, (3,4) has no CD8,
                     Fibroblast is stromal so excluded from immune
    """
    labels = np.array(["CD8 T cell", "Cancer cell", "CD8 T cell",
                       "Macrophage", "Fibroblast"])
    pts = np.column_stack([np.arange(5) * 10.0, np.zeros(5)])
    tree = cKDTree(pts)
    pairs = tree.query_pairs(15, output_type="ndarray")
    pi, pj = pairs[:, 0], pairs[:, 1]
    assert len(pairs) == 4, f"expected 4 adjacent pairs, got {len(pairs)}"

    is_cd8 = np.isin(labels, ["CD8 T cell"])
    is_tumour = np.isin(labels, list(celltypes.TUMOUR))
    is_immune = np.isin(labels, list(celltypes.IMMUNE))

    n_ct = mixing._count_cross(pi, pj, is_cd8, is_tumour)
    n_cc = mixing._count_within(pi, pj, is_cd8)
    n_ci = mixing._count_cross(pi, pj, is_cd8, is_immune)
    assert n_ct == 2, f"n_cd8_tumour: expected 2, got {n_ct}"
    assert n_cc == 0, f"n_cd8_cd8: expected 0, got {n_cc}"
    assert n_ci == 1, f"n_cd8_immune: expected 1, got {n_ci}"
    print("hand-built ROI counts OK")


def test_cd8_cd8_included_in_immune():
    """Two CD8 cells 5 um apart: the pair must appear in BOTH n_cd8_cd8 and
    n_cd8_immune, since the spec defines the immune count as including other
    CD8-set cells."""
    labels = np.array(["CD8 T cell", "CD8 T cell"])
    pts = np.array([[0.0, 0.0], [5.0, 0.0]])
    pairs = cKDTree(pts).query_pairs(15, output_type="ndarray")
    pi, pj = pairs[:, 0], pairs[:, 1]
    is_cd8 = np.isin(labels, ["CD8 T cell"])
    is_immune = np.isin(labels, list(celltypes.IMMUNE))
    assert mixing._count_within(pi, pj, is_cd8) == 1
    assert mixing._count_cross(pi, pj, is_cd8, is_immune) == 1, \
        "CD8-CD8 pair must be inside n_cd8_immune"
    print("CD8-CD8 inclusion in immune count OK")


def test_no_double_counting_symmetric():
    """A CD8-Cancer pair must count once, not twice, regardless of index order."""
    for labels in (["CD8 T cell", "Cancer cell"], ["Cancer cell", "CD8 T cell"]):
        lab = np.array(labels)
        pts = np.array([[0.0, 0.0], [5.0, 0.0]])
        pairs = cKDTree(pts).query_pairs(15, output_type="ndarray")
        pi, pj = pairs[:, 0], pairs[:, 1]
        n = mixing._count_cross(pi, pj, np.isin(lab, ["CD8 T cell"]),
                                np.isin(lab, list(celltypes.TUMOUR)))
        assert n == 1, f"{labels}: expected 1, got {n}"
    print("no double counting, order independent OK")


def test_tumour_set_merges_prol():
    """All four cancer labels must land in the tumour set."""
    lab = np.array(["Cancer cell", "Cancer cell Prol", "B7H4 Cancer cell",
                    "B7H4 Cancer cell Prol"])
    assert np.isin(lab, list(celltypes.TUMOUR)).all()
    # A CD8 cell adjacent to each of the four counts 4 contacts.
    labels = np.concatenate([["CD8 T cell"], lab])
    pts = np.array([[0.0, 0.0], [3.0, 0.0], [-3.0, 0.0], [0.0, 3.0], [0.0, -3.0]])
    pairs = cKDTree(pts).query_pairs(5, output_type="ndarray")
    pi, pj = pairs[:, 0], pairs[:, 1]
    n = mixing._count_cross(pi, pj, np.isin(labels, ["CD8 T cell"]),
                            np.isin(labels, list(celltypes.TUMOUR)))
    assert n == 4, f"expected 4 CD8-tumour contacts, got {n}"
    print("tumour set merges Prol labels OK")


def test_per_roi_rows_shape_and_exclusion():
    """per_roi_rows emits one row per (CD8 set x radius) and flags small sets."""
    rng = np.random.default_rng(0)
    n = 300
    df = pd.DataFrame({
        "x": rng.uniform(0, 200, n),
        "y": rng.uniform(0, 200, n),
        "celltype": rng.choice(["CD8 T cell", "Cancer cell", "Macrophage"], n),
    })
    rows = mixing.per_roi_rows("TEST_1", df)
    assert len(rows) == len(celltypes.CD8_SETS) * len(mixing.RADII)
    r = pd.DataFrame(rows)
    # NK_CD8 has zero cells here -> too few, and mix_cd8 must be NaN not 0.
    nk = r[r.cd8_set == "NK_CD8"]
    assert nk.n_cd8.eq(0).all()
    assert nk.excl_too_few_cd8.all()
    assert nk.mix_cd8.isna().all(), "zero denominator must be NaN, never 0"
    # Counts must rise monotonically with radius.
    p = r[r.cd8_set == "CD8_primary"].sort_values("radius_um")
    assert p.n_cd8_tumour.is_monotonic_increasing
    assert p.n_cd8_cd8.is_monotonic_increasing
    print("per_roi_rows shape, exclusion flags and monotonicity OK")


if __name__ == "__main__":
    test_counts_on_hand_built_roi()
    test_cd8_cd8_included_in_immune()
    test_no_double_counting_symmetric()
    test_tumour_set_merges_prol()
    test_per_roi_rows_shape_and_exclusion()
    print("\nall tests passed")
