#!/usr/bin/env python
"""Fig. 3D and 3E: relative abundance of cell types across all ROIs.

As in the Fig. 3 legend, abundance is computed at the dataset level by pooling
every cell of every ROI: for each cell type, its number of cells divided by the
total number of cells. Cohort: all 808 ROIs of the revision cohort (pre- and
post-treatment).

  D  proliferating cancer clusters merged into their parents
     (Cancer cell Prol -> Cancer cell, B7H4 Cancer cell Prol -> B7H4 Cancer cell)
  E  as labelled, with the two cancer clusters split by Ki-67

Labels are renamed as in Cell Counts.ipynb (Macrophage -> Macrophage M1,
Monocyte -> NonCl Monocyte). The Pixie cluster `B cell` is the manuscript's
"Unassigned" (low CD20, see the cell type label notes). It is shown as "Unassigned" and counted in the total,
so the bars sum to 1. Pass --drop-unassigned to leave it out of the total.

First run reads the 8 GB cell table once and caches two columns
(cache/cells_min.parquet, about 5 minutes).
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import revision_cohort as rc

MERGE_PROL = {"Cancer cell Prol": "Cancer cell", "B7H4 Cancer cell Prol": "B7H4 Cancer cell"}
CANCER_COLOUR = "#4d4d4d"
OTHER_COLOUR = "#9e9e9e"


def bars(ax, frac: pd.Series, title: str, highlight) -> None:
    frac = frac.sort_values()
    colours = [CANCER_COLOUR if k in highlight else OTHER_COLOUR for k in frac.index]
    ax.barh(frac.index, frac.values, color=colours)
    ax.set_xlabel("Fraction of all cells")
    ax.set_title(title, fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drop-unassigned", action="store_true")
    args = ap.parse_args()

    cells = rc.load_cells_min()
    rois = rc.roi_table(cells.fov.unique())
    rc.check(rois, "all")
    cells = cells[cells.fov.isin(set(rois.fov))]
    labels = cells.cell_meta_cluster.astype(str).replace(rc.MANUSCRIPT_NAMES)
    if args.drop_unassigned:
        labels = labels[labels != "Unassigned"]

    split = labels.value_counts(normalize=True)
    merged = labels.replace(MERGE_PROL).value_counts(normalize=True)

    tag = "fig3de_abundance" + ("_no-unassigned" if args.drop_unassigned else "")
    rc.OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"fig3D_merged": merged, "fig3E_split": split}).to_csv(rc.OUT / f"{tag}.csv")

    cancer = {"Cancer cell", "B7H4 Cancer cell", *MERGE_PROL}
    for panel, frac, title in [("D", merged, "Proliferating cells not split"),
                               ("E", split, "Cancer clusters split by Ki-67")]:
        fig, ax = plt.subplots(figsize=(4.2, 0.22 * len(frac) + 0.8))
        bars(ax, frac, title, cancer)
        rc.save(fig, f"{tag}_{panel}")
        plt.close(fig)

    print(f"cohort: {rois.fov.nunique()} ROIs, {rois.patient_id.nunique()} patients, "
          f"{len(labels):,} cells")
    print(pd.DataFrame({"D merged": merged, "E split": split}).round(4).to_string())


if __name__ == "__main__":
    main()
