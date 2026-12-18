"""Revision cohort (808 ROIs, 63 patients) and shared helpers for manuscript replots.

The 808-ROI revision cohort is the 829-ROI cell table minus
  - patients LEAP149 and LEAP150 (16 ROIs; gives the 813-ROI submission cohort), and
  - five ROIs found during revision (below).
Pre-treatment subset: 593 ROIs, 62 patients (25 non-responders, 37 responders).

Patient-level aggregation uses the metadata `Patient_ID`, not LEAP_ID: four
patients contribute two pre-treatment LEAP_IDs each.

The per-cell table is 8 GB, so the two columns the replots need (fov and
cell_meta_cluster) are cached once to `cache/cells_min.parquet`.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CELLTABLE_DIR = ROOT / "CellTable_CleanCohort"
CELL_TABLE = CELLTABLE_DIR / "updated_cell_table_Ki67.csv"
METADATA = CELLTABLE_DIR / "CleanCohort_Metadata.csv"
NE_PRE = CELLTABLE_DIR / "neighbours_matrix_pretreatment.pkl"
NE_NONRESP = CELLTABLE_DIR / "neighbours_matrix_nonresponders.pkl"
CACHE = HERE / "cache"
OUT = ROOT / "figures" / "manuscript" / "replots"

EXCLUDED_PATIENTS = frozenset({"LEAP149", "LEAP150"})
EXCLUDED_ROIS = frozenset({
    "Leap005_2_1",  # duplicate of Leap005_1 (same ROI, different IMC run)
    "Leap005_2_2",  # duplicate of Leap005_2
    "Leap010_7",    # broken; retaken as Leap010_8
    "Leap094_7",    # broken; retaken as Leap094_10
    "Leap095_13",   # palette region, not tissue
})
EXPECTED = {
    "all": {"n_roi": 808, "n_patient": 63},
    "pre": {"n_roi": 593, "n_patient": 62},
}

# Manuscript colours for responder status (see Collagen_plots / Cell Counts).
PALETTE_RESPONSE = {"Responder": "darkgreen", "Non-Responder": "maroon"}
UNASSIGNED = "B cell"  # Pixie cluster with low CD20; "Unassigned" in the manuscript
# Cell table label -> name used in the manuscript and the NE matrices
# (same renames as Cell Counts.ipynb).
MANUSCRIPT_NAMES = {"Macrophage": "Macrophage M1", "Monocyte": "NonCl Monocyte",
                    UNASSIGNED: "Unassigned"}


def leap_id(fov: str) -> str:
    """'Leap084a_1' -> 'LEAP084', 'Leap066_11' -> 'LEAP066'."""
    return fov.split("_", 1)[0].upper()[:7]


def in_revision_cohort(fov: str) -> bool:
    return fov not in EXCLUDED_ROIS and leap_id(fov) not in EXCLUDED_PATIENTS


def load_cells_min(force: bool = False) -> pd.DataFrame:
    """fov and cell_meta_cluster for every cell of the 829-ROI table (cached)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "cells_min.parquet"
    if path.exists() and not force:
        return pd.read_parquet(path)
    parts = []
    for chunk in pd.read_csv(CELL_TABLE, usecols=["fov", "cell_meta_cluster"],
                             chunksize=1_000_000):
        parts.append(chunk)
    df = pd.concat(parts, ignore_index=True)
    df["fov"] = df["fov"].astype(str)
    df["cell_meta_cluster"] = df["cell_meta_cluster"].astype("category")
    df.to_parquet(path, index=False)
    return df


def roi_table(fovs) -> pd.DataFrame:
    """Metadata for the revision-cohort ROIs among `fovs`."""
    meta = pd.read_csv(METADATA).set_index("LEAP_ID")
    df = pd.DataFrame({"fov": sorted({str(f) for f in fovs if in_revision_cohort(str(f))})})
    df["leap_id"] = df.fov.map(leap_id)
    for col, src in [("patient_id", "Patient_ID"), ("response", "Response"),
                     ("sample_type", "Sample_Type_(pre/post treatment)"),
                     ("stain_batch", "Stain_Batch")]:
        df[col] = df.leap_id.map(meta[src])
    missing = df[df.patient_id.isna()]
    if len(missing):
        raise ValueError(f"ROIs without metadata: {list(missing.fov)[:10]}")
    return df


def check(df: pd.DataFrame, which: str) -> None:
    got = {"n_roi": df.fov.nunique(), "n_patient": df.patient_id.nunique()}
    if got != EXPECTED[which]:
        raise AssertionError(f"cohort {which!r}: expected {EXPECTED[which]}, got {got}")


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def cliffs_delta(a, b) -> float:
    """Positive when values in `a` tend to exceed those in `b`."""
    from scipy.stats import rankdata
    a, b = np.asarray(a, float), np.asarray(b, float)
    n, m = len(a), len(b)
    r = rankdata(np.concatenate([a, b]))
    return float(2 * (r[:n].sum() - n * (n + 1) / 2) / (n * m) - 1)


def save(fig, stem: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.png", dpi=600, bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
