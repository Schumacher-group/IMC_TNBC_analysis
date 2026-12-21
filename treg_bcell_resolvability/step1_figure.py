#!/usr/bin/env python
"""Figure for the Step 1 gate: marker intensity in the reconstructed parent pools vs a
non-lymphoid reference, with the Table S1 threshold. Writes output/step1_intensity.png."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tda_pilot"))
import cohort  # noqa: E402

df = pd.read_parquet(HERE / "data" / "cells.parquet", columns=["fov", "cell_meta_cluster", "FOXP3", "CD20"])
df["fov"] = df["fov"].astype(str)
df["cell_meta_cluster"] = df["cell_meta_cluster"].astype(str)
df = df[df["fov"].apply(cohort.is_cohort_member)]

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
REF = ["Cancer cell", "Fibroblast", "Endothelial cell"]
panels = [
    ("Regulatory T cell", "FOXP3", 0.96, [
        ("Memory CD4 T cell + Treg (requested pool)", ["Memory CD4 T cell", "Regulatory T cell"], BLUE),
        ("+ B7H4 Cancer cell (+Prol) (full Table S1 pool)",
         ["Memory CD4 T cell", "B7H4 Cancer cell", "B7H4 Cancer cell Prol", "Regulatory T cell"], YELLOW)]),
    ("B cell + HLA", "CD20", 0.98, [
        ("CD8 T cell + APC + B cell+HLA (Table S1 pool)",
         ["CD8 T cell", "Antigen presenting cell", "B cell + HLA"], BLUE)]),
]
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
bins = np.linspace(0, 1, 101)
for ax, (ct, m, t, pools) in zip(axes, panels):
    for lab, members, col in pools:
        ax.hist(df.loc[df.cell_meta_cluster.isin(members), m], bins=bins, density=True,
                histtype="step", lw=2, color=col, label=lab)
    ax.hist(df.loc[df.cell_meta_cluster.isin(REF), m], bins=bins, density=True, histtype="step",
            lw=2, color=AQUA, label="reference: " + " / ".join(REF))
    ax.axvline(t, color=ORANGE, lw=2, label=f"Table S1 threshold {t} (cells above -> {ct})")
    ax.set_xlabel(f"{m}, whole-cell normalised intensity")
    ax.set_ylabel("density")
    ax.set_title(f"{ct}: {m}", loc="left", fontsize=11)
    ax.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
fig.suptitle("Revision cohort, 808 ROIs, all cells. In the full Table S1 pools (yellow, right-hand blue) density is still falling at the threshold: no antimode.\n"
             "The step up above 0.96 in the requested FOXP3 pool (left-hand blue) is compositional: 71% of Tregs carry B7H4-cancer-parent signal (B7-H4 > 0.70).",
             fontsize=9, x=0.01, ha="left")
fig.savefig(HERE / "output" / "step1_intensity.png", dpi=150)
