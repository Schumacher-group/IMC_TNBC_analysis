#!/usr/bin/env python
"""One pass over the final annotated cell table -> data/cells.parquet.

Source: CellTable_CleanCohort/updated_cell_table_Ki67.csv (21 cell_meta_cluster
labels incl. the Prol splits; plain `B cell` is the manuscript's Unassigned).
Keeps the 808-ROI revision cohort (patient 57 = LEAP149/LEAP150 and the five
duplicate/broken/palette ROIs removed, as in cd8_mixing/cohort_pre.py). No
cell-level filter; the retired qc_pass column is not read.

Marker values are the whole-cell columns, the scale on which the Table S1
refinement thresholds reproduce exactly (treg_bcell_resolvability/SUMMARY.md).
Coordinates: centroid-1 -> x, centroid-0 -> y, micrometres (1 px = 1 um).
Per-cell data stay on this machine (data/ is git-ignored).
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "cd8_mixing"))
import cohort_pre  # noqa: E402

SRC = ROOT / "CellTable_CleanCohort" / "updated_cell_table_Ki67.csv"
OUT = HERE / "data" / "cells.parquet"
MARKERS = ["Pan-keratin", "E-Cadherin", "B7-H4", "Beta-Catenin", "CD3", "CD4",
           "FOXP3", "CD8a", "CD20", "CD45", "Ki-67", "HLA-DR-DQ-DP", "CD68"]
COLS = ["fov", "cell_meta_cluster", "centroid-0", "centroid-1", "area"] + MARKERS


def main():
    parts, n = [], 0
    for chunk in pd.read_csv(SRC, usecols=COLS, chunksize=1_000_000):
        n += len(chunk)
        chunk = chunk[chunk["fov"].map(cohort_pre.is_cohort_member)]
        out = pd.DataFrame({
            "fov": chunk["fov"].astype(str),
            "label": chunk["cell_meta_cluster"].astype(str),
            "x": chunk["centroid-1"].astype("float32"),
            "y": chunk["centroid-0"].astype("float32"),
            "area": chunk["area"].astype("float32"),
        })
        for m in MARKERS:
            out[m] = chunk[m].astype("float32").to_numpy()
        parts.append(out)
        print(f"read {n:,} rows", flush=True)
    df = pd.concat(parts, ignore_index=True)
    df["fov"] = df["fov"].astype("category")
    df["label"] = df["label"].astype("category")
    df.to_parquet(OUT)
    print(f"{n:,} rows scanned -> {len(df):,} cohort cells, {df.fov.nunique()} ROIs -> {OUT}")


if __name__ == "__main__":
    main()
