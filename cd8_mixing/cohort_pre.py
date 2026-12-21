"""Cohort construction for the CD8-tumour intermixing analysis.

Primary cohort: 593 pre-treatment ROIs / 62 patients.

Why 593 and not the 582 the spec asserts
----------------------------------------
The 11 `Leap084a_*` ROIs have no metadata row under `fov.split('_')[0]`
("LEAP084A"). The repo's canonical loader
(phenotyping_utils.generate_anndata_from_cell_table) truncates the LEAP_ID to 7
characters -> "LEAP084" -> pre-treatment, so it keeps them. 582 comes from the
first convention, 593 from the second.

The cross-PCF -- the analysis this work exists to corroborate -- used 593. That
is verified directly from its exported inputs, not inferred: the SpOOx TSVs in
results_analysis/spatial_stats/data/ hold 433 responder + 160 non-responder =
593 pre-treatment ROIs, including all 11 Leap084a ROIs, with no LEAP149 and none
of the revision-excluded ROIs. Matching the comparator exactly means any
difference in result is the method, not the cohort.

582 is retained as a sensitivity cohort. Both counts are asserted; a mismatch
stops the run.
"""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CELL_TABLE = ROOT / "CellTable_CleanCohort" / "updated_cell_table_Ki67.csv"
METADATA = ROOT / "CellTable_CleanCohort" / "CleanCohort_Metadata.csv"
CACHE = Path(__file__).resolve().parent / "data" / "cohort_cells.parquet"

USECOLS = ["fov", "cell_meta_cluster", "centroid-0", "centroid-1"]
CHUNK = 500_000

# Revision-cohort exclusions (the 808-ROI definition). See tda_pilot/cohort.py.
EXCLUDED_PATIENTS = frozenset({"LEAP149", "LEAP150"})
EXCLUDED_ROIS = frozenset({
    "Leap005_2_1",  # duplicate of Leap005_1
    "Leap005_2_2",  # duplicate of Leap005_2
    "Leap010_7",    # broken; retaken as Leap010_8
    "Leap094_7",    # broken; retaken as Leap094_10
    "Leap095_13",   # palette region, not tissue
})

# Sensitivity cohort drops these; the primary cohort keeps them.
LEAP084A_PREFIX = "leap084a"

EXPECTED = {
    "primary": {"n_roi": 593, "n_patient": 62},
    "sensitivity": {"n_roi": 582, "n_patient": 62},
    "post": {"n_roi": 177, "n_patient": 22},
}


def leap_id(fov: str) -> str:
    """fov -> LEAP_ID, using the repo's canonical 7-character truncation.

    'Leap084a_1'   -> 'LEAP084'   (not 'LEAP084A')
    'Leap084_b_12' -> 'LEAP084'
    'Leap066_11'   -> 'LEAP066'
    """
    return fov.split("_", 1)[0].upper()[:7]


def is_cohort_member(fov: str) -> bool:
    """True if the ROI belongs to the 808-ROI revision cohort."""
    return fov not in EXCLUDED_ROIS and leap_id(fov) not in EXCLUDED_PATIENTS


def build_cache(force: bool = False) -> Path:
    """One pass over the cell table -> parquet of all revision-cohort cells.

    Columns: fov, x, y, celltype. Coordinates are micrometres
    (Hyperion, 1 px = 1 um): centroid-1 -> x, centroid-0 -> y, matching
    build_pilot_data.py and the SpOOx export. No qc_pass filter, matching the
    cross-PCF.
    """
    if CACHE.exists() and not force:
        return CACHE
    CACHE.parent.mkdir(parents=True, exist_ok=True)

    parts, n_rows = [], 0
    for chunk in pd.read_csv(CELL_TABLE, usecols=USECOLS, chunksize=CHUNK):
        n_rows += len(chunk)
        sub = chunk[chunk["fov"].map(is_cohort_member)]
        if len(sub):
            parts.append(sub)
    df = pd.concat(parts, ignore_index=True)
    out = pd.DataFrame({
        "fov": df["fov"].astype(str),
        "x": df["centroid-1"].astype(float),
        "y": df["centroid-0"].astype(float),
        "celltype": df["cell_meta_cluster"].astype(str),
    })
    out.to_parquet(CACHE, index=False)
    print(f"scanned {n_rows:,} rows -> cached {len(out):,} cohort cells "
          f"across {out.fov.nunique()} ROIs at {CACHE}")
    return CACHE


def roi_metadata() -> pd.DataFrame:
    """One row per revision-cohort ROI: patient, response, sample type, cohort flags.

    `patient_id` is the metadata Patient_ID, not LEAP_ID: four patients
    contribute two pre-treatment LEAP_IDs each, and patient-level aggregation
    must not count them twice.
    """
    meta = pd.read_csv(METADATA).set_index("LEAP_ID")
    fovs = sorted(pd.read_parquet(CACHE, columns=["fov"]).fov.unique())

    df = pd.DataFrame({"roi_id": fovs})
    df["leap_id"] = df.roi_id.map(leap_id)
    df["patient_id"] = df.leap_id.map(meta["Patient_ID"])
    df["response"] = df.leap_id.map(meta["Response"])
    df["sample_type"] = df.leap_id.map(meta["Sample_Type_(pre/post treatment)"])
    df["is_leap084a"] = df.roi_id.str.lower().str.startswith(LEAP084A_PREFIX)

    unmatched = df[df.patient_id.isna()]
    if len(unmatched):
        raise ValueError(
            f"{len(unmatched)} ROIs have no metadata row: "
            f"{sorted(unmatched.roi_id)[:10]}"
        )
    return df


def select(which: str = "primary") -> pd.DataFrame:
    """Return the ROI table for a named cohort, asserting its expected counts.

    which: 'primary' (593 pre), 'sensitivity' (582 pre), 'post' (177 post),
           or 'pooled' (pre + post, for the negative-control check only).
    """
    df = roi_metadata()
    if which == "primary":
        sel = df[df.sample_type == "pre"]
    elif which == "sensitivity":
        sel = df[(df.sample_type == "pre") & ~df.is_leap084a]
    elif which == "post":
        sel = df[df.sample_type == "post"]
    elif which == "pooled":
        sel = df[df.sample_type.isin(["pre", "post"])]
    else:
        raise ValueError(f"unknown cohort {which!r}")

    sel = sel.reset_index(drop=True)
    if which in EXPECTED:
        exp = EXPECTED[which]
        got = {"n_roi": len(sel), "n_patient": sel.patient_id.nunique()}
        if got != exp:
            raise AssertionError(
                f"cohort {which!r}: expected {exp}, got {got}. "
                "Refusing to proceed on a cohort that does not match the spec."
            )
    return sel


def summarise(sel: pd.DataFrame, which: str) -> str:
    pat = sel[["patient_id", "response"]].drop_duplicates()
    return (
        f"cohort {which!r}: {len(sel)} ROIs, {sel.patient_id.nunique()} patients "
        f"| patients {pat.response.value_counts().to_dict()} "
        f"| ROIs {sel.response.value_counts().to_dict()}"
    )


if __name__ == "__main__":
    build_cache()
    for which in ("primary", "sensitivity", "post"):
        print(summarise(select(which), which))
