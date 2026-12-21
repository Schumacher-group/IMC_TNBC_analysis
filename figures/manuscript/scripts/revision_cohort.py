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


def save(fig, stem: str, dpi: int = 300) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.png", dpi=dpi, bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")


# --------------------------------------------------------------------------
# Neighbourhood enrichment (stored per-ROI squidpy z-score matrices)
# --------------------------------------------------------------------------
# Cell type order for heatmaps (Cell Counts.ipynb order, without Unassigned).
CELL_TYPES = ['Antigen presenting cell', 'B cell + HLA', 'B7H4 Cancer cell', 'B7H4 Cancer cell Prol',
              'CD8 T cell', 'Cancer cell', 'Cancer cell Prol', 'Cl Monocyte', 'Endothelial cell',
              'Fibroblast', 'Int Monocyte', 'Macrophage M1', 'Macrophage + HLA', 'Macrophage M2',
              'Memory CD4 T cell', 'Memory CD8 T cell', 'NonCl Monocyte', 'NK/CD8', 'Neutrophil',
              'Regulatory T cell']


def load_ne(which: str):
    """Per-ROI NE matrices and the revision-cohort ROI table they cover.

    which = 'pre'      pre-treatment ROIs, responders and non-responders
                       (neighbours_matrix_pretreatment.pkl; source of Fig. 4A, S4-2)
            'nonresp'  non-responders, pre and post
                       (neighbours_matrix_nonresponders.pkl; source of Fig. 5C, S5-1B/C)
    The two files are separate squidpy runs without a fixed permutation seed,
    so the same pre-treatment ROI differs slightly between them.
    """
    import pickle
    with open(NE_PRE if which == "pre" else NE_NONRESP, "rb") as fh:
        ne = pickle.load(fh)
    rois = roi_table(ne.keys())
    if which == "pre":
        rois = rois[rois.sample_type == "pre"].reset_index(drop=True)
        check(rois, "pre")
    else:
        rois = rois[rois.response == "Non-Responder"].reset_index(drop=True)
    return ne, rois


def ne_pair_per_patient(ne: dict, rois: pd.DataFrame, a: str, b: str,
                        by=("patient_id", "response", "sample_type")) -> pd.DataFrame:
    """Mean z for the pair over each patient's ROIs that contain both types.

    A patient with no such ROI is left out (the published notebooks set it to 0).
    NaN z-scores inside a matrix are set to 0, as in the published matrices.
    """
    rows = []
    for fov in rois.fov:
        m = ne[fov]
        if a in m.index and b in m.columns:
            z = m.loc[a, b]
            rows.append((fov, 0.0 if pd.isna(z) or np.isinf(z) else float(z)))
    z = pd.DataFrame(rows, columns=["fov", "z"]).merge(rois, on="fov")
    return z.groupby(list(by), as_index=False).z.mean()


def ne_stack(ne: dict, fovs, types=CELL_TYPES) -> np.ndarray:
    """ROIs x types x types array; types absent from an ROI and inf/NaN set to 0,
    as in Neighbourhood_Enrichment.ipynb."""
    out = np.zeros((len(fovs), len(types), len(types)))
    for i, fov in enumerate(fovs):
        m = ne[fov].replace([np.inf, -np.inf], np.nan).fillna(0)
        m = m.reindex(index=types, columns=types).fillna(0)
        out[i] = m.values
    return out


# --------------------------------------------------------------------------
# Per-cell marker intensities (whole-cell columns, the Table S1 scale)
# --------------------------------------------------------------------------
MARKERS = ["Alpha-SMA", "B7-H4", "Beta-Catenin", "CD107a", "CD11b", "CD14", "CD16", "CD163",
           "CD20", "CD27", "CD3", "CD31", "CD366", "CD38", "CD4", "CD44", "CD45", "CD45RO",
           "CD68", "CD8a", "Collage-Type_I", "E-Cadherin", "EGFR", "FOXP3", "Granzyme-B",
           "HLA-DR-DQ-DP", "Ki-67", "PD-1", "PD-L1", "PD-L2", "Pan-keratin", "Tbet", "VEGF",
           "Vimentin", "p53"]


def load_cells_markers(force: bool = False) -> pd.DataFrame:
    """fov, cell_meta_cluster and all whole-cell marker columns for the
    808-ROI revision cohort (float32, cached; ~0.6 GB)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "cells_markers.parquet"
    if path.exists() and not force:
        return pd.read_parquet(path)
    parts = []
    dtypes = {m: "float32" for m in MARKERS}
    for chunk in pd.read_csv(CELL_TABLE, usecols=["fov", "cell_meta_cluster"] + MARKERS,
                             dtype=dtypes, chunksize=1_000_000):
        chunk["fov"] = chunk["fov"].astype(str)
        parts.append(chunk[chunk.fov.map(in_revision_cohort)])
    df = pd.concat(parts, ignore_index=True)
    df["cell_meta_cluster"] = df["cell_meta_cluster"].astype("category")
    df.to_parquet(path, index=False)
    return df
