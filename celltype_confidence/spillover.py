#!/usr/bin/env python
"""Diagnostic: are flagged CD8 T cells misclassified tumour cells, or T cells
with epithelial signal spilling in from neighbours?

Pre-treatment primary cohort (593 ROIs). For `CD8 T cell`:
  1. flag rate by distance to the nearest cancer cell (any of the 4 labels);
  2. flag rate by the subtype of the nearest cancer cell (B7H4+ vs B7H4-),
     for CD8 cells with a cancer cell within 15 um;
  3. lineage markers (CD3, CD8a, CD45) of flagged vs unflagged CD8 cells,
     against the cancer cells of the same ROIs.
Writes output/spillover.md and output/spillover.png.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import common as c

BINS = [0, 10, 15, 20, 30, 50, 100, np.inf]
B7POS = {"B7H4 Cancer cell", "B7H4 Cancer cell Prol"}


def main():
    pre = c.pre_cohort("primary")
    df = c.load_cells()
    c.add_flags(df)
    df = df[df.fov.isin(pre.fov)]
    recs = []
    for fov, g in df.groupby("fov", sort=False):
        can = g[g.label.isin(c.CANCER)]
        cd8 = g[g.label == "CD8 T cell"]
        if len(can) == 0 or len(cd8) == 0:
            continue
        d, i = cKDTree(can[["x", "y"]].to_numpy()).query(cd8[["x", "y"]].to_numpy(), k=1)
        recs.append(pd.DataFrame({
            "d_cancer": d, "nn_b7h4pos": can.label.to_numpy()[i].astype(str),
            "flag_a40": cd8.flag_a40.to_numpy(), "flag_aS": cd8.flag_aS.to_numpy(),
            "CD3": cd8.CD3.to_numpy(), "CD8a": cd8.CD8a.to_numpy(), "CD45": cd8.CD45.to_numpy(),
            "Pan-keratin": cd8["Pan-keratin"].to_numpy()}))
    r = pd.concat(recs, ignore_index=True)
    r["nn_b7h4pos"] = r.nn_b7h4pos.isin(B7POS)
    r["d_bin"] = pd.cut(r.d_cancer, BINS, right=False)
    by_d = r.groupby("d_bin", observed=True).agg(n=("flag_aS", "size"), flag_aS=("flag_aS", "mean"),
                                                  flag_a40=("flag_a40", "mean"))
    near = r[r.d_cancer < 15]
    by_sub = near.groupby("nn_b7h4pos").agg(n=("flag_aS", "size"), flag_aS=("flag_aS", "mean"),
                                            flag_a40=("flag_a40", "mean"))
    by_sub.index = by_sub.index.map({True: "nearest cancer cell B7H4+", False: "nearest cancer cell B7H4-"})
    can = df[df.label.isin(c.CANCER)]
    mk = pd.DataFrame({
        "CD8 T cell, not flagged (aS)": r.loc[~r.flag_aS, ["CD3", "CD8a", "CD45", "Pan-keratin"]].median(),
        "CD8 T cell, flagged (aS)": r.loc[r.flag_aS, ["CD3", "CD8a", "CD45", "Pan-keratin"]].median(),
        "cancer cells (4 labels)": can[["CD3", "CD8a", "CD45", "Pan-keratin"]].median(),
    }).T
    lines = ["# Spillover diagnostic (CD8 T cell, pre-treatment, 593 ROIs)\n",
             "Flag rate by distance to the nearest cancer cell:\n", by_d.to_markdown(floatfmt=".3f"),
             "\nCD8 cells within 15 um of a cancer cell, by subtype of that nearest cancer cell:\n",
             by_sub.to_markdown(floatfmt=".3f"),
             "\nMedian lineage markers:\n", mk.to_markdown(floatfmt=".3f")]
    (c.OUT / "spillover.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    x = np.arange(len(by_d))
    axes[0].bar(x - 0.2, by_d.flag_a40, 0.4, label="> 0.40", color="#dd8452")
    axes[0].bar(x + 0.2, by_d.flag_aS, 0.4, label="stroma-calibrated", color="#4c72b0")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([str(b) for b in by_d.index], rotation=30, fontsize=8)
    axes[0].set_xlabel("distance to nearest cancer cell (um)")
    axes[0].set_ylabel("fraction of CD8 T cells flagged")
    axes[0].legend(frameon=False, fontsize=8)
    mk[["CD3", "CD8a", "CD45", "Pan-keratin"]].T.plot.bar(ax=axes[1], color=["#55a868", "#c44e52", "0.5"])
    axes[1].set_ylabel("median intensity")
    axes[1].legend(frameon=False, fontsize=7)
    axes[1].tick_params(axis="x", rotation=0)
    fig.tight_layout()
    fig.savefig(c.OUT / "spillover.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
