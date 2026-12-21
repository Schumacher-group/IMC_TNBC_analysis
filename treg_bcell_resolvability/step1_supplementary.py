#!/usr/bin/env python
"""Supplementary diagnostics for the Step 1 gate (revision cohort, 808 ROIs).

(a) Is the Treg cluster generally bright in every channel (spillover / large masks)?
(b) Tregs split by B7-H4 <= 0.70 (likely Memory-CD4 parent) vs > 0.70 (likely B7H4-cancer
    parent): marker profile. Diagnostic only -- NOT a substitute Treg definition.
(c) CD20 > 0.98 cells outside "B cell + HLA": does an HLA cut separate them from the
    "B cell" (Unassigned) cluster?
Writes output/step1_supplementary.md
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tda_pilot"))
import cohort  # noqa: E402

df = pd.read_parquet(HERE / "data" / "cells.parquet")
df["fov"] = df["fov"].astype(str)
df["cell_meta_cluster"] = df["cell_meta_cluster"].astype(str)
df = df[df["fov"].apply(cohort.is_cohort_member)]
L = []
MK = ["FOXP3", "CD20", "CD3", "CD4", "CD8a", "CD45", "CD45RO", "HLA-DR-DQ-DP", "B7-H4",
      "E-Cadherin", "Pan-keratin", "CD68", "CD11b"]

# (a) overall brightness
df["mean_all_markers"] = df[MK].mean(axis=1)
g = df.groupby("cell_meta_cluster").agg(n=("cell_size", "size"),
                                        median_cell_size=("cell_size", "median"),
                                        median_mean_marker=("mean_all_markers", "median"))
L.append("## (a) Cell size and mean intensity over 13 markers, by final label\n")
L.append(g.sort_values("median_mean_marker", ascending=False).round(3).to_markdown())

# (b) Treg by proxy origin
tr = df[df.cell_meta_cluster == "Regulatory T cell"].copy()
tr["proxy_origin"] = np.where(tr["B7-H4"] > 0.70, "B7-H4 > 0.70 (cancer-parent-like)",
                              "B7-H4 <= 0.70 (MemCD4-parent-like)")
ref = df[df.cell_meta_cluster.isin(["Memory CD4 T cell", "CD8 T cell", "B7H4 Cancer cell"])]
prof = pd.concat([tr.groupby("proxy_origin")[MK].median(),
                  ref.groupby("cell_meta_cluster")[MK].median()])
prof.insert(0, "n", list(tr.proxy_origin.value_counts().reindex(prof.index[:2])) +
            list(ref.cell_meta_cluster.value_counts().reindex(prof.index[2:])))
L.append("\n## (b) Median marker intensity: Tregs split by B7-H4 (diagnostic only)\n")
L.append(prof.round(3).to_markdown())

# (c) CD20 > 0.98 outside B cell + HLA
hi = df[df.CD20 > 0.98]
L.append("\n## (c) Cells with CD20 > 0.98, by final label\n")
L.append(hi.cell_meta_cluster.value_counts().to_frame("cells").to_markdown())
bh = df.loc[df.cell_meta_cluster == "B cell + HLA", "HLA-DR-DQ-DP"]
bc = hi.loc[hi.cell_meta_cluster == "B cell", "HLA-DR-DQ-DP"]
L.append(f"\nHLA-DR in 'B cell + HLA': min {bh.min():.3f}, median {bh.median():.3f}; "
         f"HLA-DR in CD20>0.98 cells labelled 'B cell': max {bc.max():.3f}, median {bc.median():.3f}")
(HERE / "output" / "step1_supplementary.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
