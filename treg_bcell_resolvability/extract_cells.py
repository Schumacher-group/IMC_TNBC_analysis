#!/usr/bin/env python
"""Slim per-cell extract of the final annotated cell table for the Treg / B cell
resolvability check. One pass over the 8 GB CSV; writes data/cells.parquet.

Source: CellTable_CleanCohort/updated_cell_table_Ki67.csv (21 final labels, incl. Prol).
Keeps all cells (no cell-level filter). The retired qc_pass flag is not extracted.
"""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "CellTable_CleanCohort" / "updated_cell_table_Ki67.csv"
MARKERS = ["FOXP3", "CD20", "CD3", "CD4", "CD8a", "CD45", "CD45RO", "HLA-DR-DQ-DP",
           "B7-H4", "E-Cadherin", "Pan-keratin", "CD68", "CD11b"]
COLS = ["fov", "cell_meta_cluster", "cell_size"] + MARKERS + \
       ["FOXP3_nuclear", "CD20_nuclear"]

parts = []
for chunk in pd.read_csv(SRC, usecols=COLS, chunksize=1_000_000):
    for c in MARKERS + ["FOXP3_nuclear", "CD20_nuclear", "cell_size"]:
        chunk[c] = chunk[c].astype("float32")
    chunk["cell_meta_cluster"] = chunk["cell_meta_cluster"].astype("category")
    parts.append(chunk)
df = pd.concat(parts, ignore_index=True)
df["cell_meta_cluster"] = df["cell_meta_cluster"].astype("category")
df["fov"] = df["fov"].astype("category")
df.to_parquet(HERE / "data" / "cells.parquet")
print(len(df), df["fov"].nunique())
print(df["cell_meta_cluster"].value_counts())
