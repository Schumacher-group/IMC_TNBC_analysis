#!/usr/bin/env python
"""Cell type annotation figures.

    S3-1A  the same for the initial (unrefined) SOM meta clusters
    S3-1B  marker histograms for every Table S1 split, with the threshold
    S3-2   ranked Wilcoxon scores of each channel, cell type vs all other cells
    S4-2C  marker abundance in NK/CD8 cells, non-responders vs responders

Heatmaps follow 3_Pixie_Cluster_Cells.ipynb section 4.3: channel means per
cluster, z-scored per channel across clusters, clipped to [-3, 3], rows and
columns ordered by hierarchical clustering.
S3-1A replots the committed Pixie artefact for the 12 initial meta clusters
(phenotyping/pixie/published_run/.../cell_meta_cluster_channel_avg.csv), which
describes the whole Pixie run.
(The committed cell_meta_cluster_channel_avg_prol.csv does not describe the
final clusters: its 21 rows are copies of the 12 initial-cluster rows under
mismatched names, for example its "B7H4 Cancer cell" row is the Fibroblast row.)

S3-1B: no per-cell pre-refinement label is stored, so each split is shown on
the cells that ended up in its two daughter types (final labels): the < t
daughter and the > t daughter, with the Table S1 threshold t. A daughter type
can also receive cells from another parent (for example Cancer cell from the
APC E-Cadherin split), so these are the final populations, not the exact pool
that was split. The CSV gives, per split, the share of each daughter on the
expected side of t, which checks Table S1 against the cell table.
The published S3-1B shows the clusters before splitting and has no script; two of
its titles were corrected on the image (FOXP3, t = 0.96: B7-H4 cancer cell;
E-Cadherin, t = 0.40: Memory CD8 T cell), as in Table S1.

S3-2: Wilcoxon rank-sum score (normal approximation without tie correction, as
in scanpy rank_genes_groups) of each channel in each cell type vs all other
cells, on all cells of the 808-ROI cohort. As in the published panel,
proliferating cancer cells are pooled with their parent type and Unassigned is
shown. The cell table's "Carboplatin" channel is left out: it was derived in
preprocessing and is not one of the measured markers.

S4-2C: NK/CD8 cells in the 593 pre-treatment ROIs. The figure shows the
cell-level Wilcoxon rank-sum score, non-responders vs responders, for the
annotation channels, Ki-67 and collagen, as published. Cells are not
independent, so the scores rank markers and are not evidence of a patient-level
difference; the CSV gives the patient-level test (patient median over NK/CD8
cells, Mann-Whitney U, BH across markers).
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu, rankdata

import revision_cohort as rc

PIXIE = rc.ROOT / "phenotyping" / "pixie" / "published_run" / "pixie" / "clean_cell_output_dir"
ANNOT_CHANNELS = ["CD3", "CD4", "CD8a", "CD11b", "CD14", "CD16", "CD20", "CD44", "CD45", "CD45RO",
                  "CD68", "CD107a", "CD163", "CD366", "Pan-keratin", "FOXP3", "E-Cadherin",
                  "HLA-DR-DQ-DP", "Beta-Catenin", "B7-H4", "Granzyme-B", "Alpha-SMA", "Vimentin",
                  "CD31"]
# Table S1: (marker, unrefined cluster, threshold, final type < t, final type(s) > t)
CANCER = ["Cancer cell", "Cancer cell Prol"]
B7H4 = ["B7H4 Cancer cell", "B7H4 Cancer cell Prol"]
SPLITS = [
    ("CD20", "CD8 T cell", 0.98, ["CD8 T cell"], ["B cell + HLA"]),
    ("CD20", "Antigen presenting cell", 0.98, ["Antigen presenting cell"], ["B cell + HLA"]),
    ("B7-H4", "Cancer cell", 0.70, CANCER, B7H4),
    ("E-Cadherin", "Antigen presenting cell", 0.30, ["Antigen presenting cell"], CANCER + B7H4),
    ("FOXP3", "Memory CD4 T cell", 0.96, ["Memory CD4 T cell"], ["Regulatory T cell"]),
    ("FOXP3", "B7-H4 cancer cell", 0.96, B7H4, ["Regulatory T cell"]),
    ("CD31", "Fibroblast", 0.94, ["Fibroblast"], ["Endothelial cell"]),
    ("Granzyme-B", "Neutrophil", 0.94, ["Neutrophil"], ["NK/CD8"]),
    ("CD163", "Macrophage", 0.90, ["Macrophage M1"], ["Macrophage M2"]),
    ("CD107a", "Macrophage M2", 0.90, ["Macrophage M2"], ["NK/CD8"]),
    ("E-Cadherin", "Memory CD8 T cell", 0.40, ["Memory CD8 T cell"], CANCER + B7H4),
    ("CD14", "Monocyte", 0.60, ["NonCl Monocyte"], ["Cl Monocyte"]),
    ("CD16", "Cl Monocyte", 0.64, ["Cl Monocyte"], ["Int Monocyte"]),
    ("HLA-DR-DQ-DP", "Macrophage", 0.86, ["Macrophage M1"], ["Macrophage + HLA"]),
    ("HLA-DR-DQ-DP", "Macrophage M2", 0.86, ["Macrophage M2"], ["Macrophage + HLA"]),
    ("Ki-67", "Cancer cell", 0.40, ["Cancer cell"], ["Cancer cell Prol"]),
    ("Ki-67", "B7-H4 cancer cell", 0.40, ["B7H4 Cancer cell"], ["B7H4 Cancer cell Prol"]),
]
NKCD8_CHANNELS = ANNOT_CHANNELS + ["Ki-67", "Collage-Type_I"]
DNA = ["DNA1", "DNA2"]
DISPLAY = {"Collage-Type_I": "Collagen Type I"}  # cell table column -> figure label
POOL_PROL = {"Cancer cell Prol": "Cancer cell", "B7H4 Cancer cell Prol": "B7H4 Cancer cell"}


def cells_labelled() -> pd.DataFrame:
    c = rc.load_cells_markers()
    c["label"] = c.cell_meta_cluster.astype(str).replace(rc.MANUSCRIPT_NAMES)
    return c


def heatmap(df: pd.DataFrame, stem: str) -> None:
    """Rows keep the names of the initial clusters (before Table S1 splits)."""
    df = df[ANNOT_CHANNELS].copy()
    df.to_csv(rc.OUT / f"{stem}_means.csv")
    z = ((df - df.mean()) / df.std()).clip(-3, 3)
    g = sns.clustermap(z, cmap="vlag", vmin=-3, vmax=3, figsize=(10, 0.35 * len(z) + 3),
                       dendrogram_ratio=(0.08, 0.08), cbar_pos=(1.0, 0.35, 0.02, 0.2), cbar_kws={"label": "z-score"},
                       xticklabels=True, yticklabels=True)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=60, ha="right", rotation_mode="anchor")
    rc.save(g.fig, stem)
    plt.close(g.fig)


def split_histograms(cells: pd.DataFrame) -> None:
    n = len(SPLITS)
    ncol = 4
    fig, axes = plt.subplots(int(np.ceil(n / ncol)), ncol, figsize=(4 * ncol, 2.8 * np.ceil(n / ncol)))
    rows = []
    for ax, (m, parent, t, lo, hi) in zip(axes.flat, SPLITS):
        a = cells.loc[cells.label.isin(lo), m]
        b = cells.loc[cells.label.isin(hi), m]
        bins = np.linspace(0, 1, 81)
        ax.hist(a, bins=bins, color="#7f7f7f", alpha=0.7, label=f"< t: {' / '.join(lo)}", density=True)
        ax.hist(b, bins=bins, color="#d62728", alpha=0.6, label=f"> t: {' / '.join(hi)}", density=True)
        ax.axvline(t, c="k", ls="--", lw=1)
        ax.set_yscale("log")
        ax.set_title(f"{m} in {parent} (t = {t:.2f})", fontsize=9)
        ax.set_xlabel(f"{m} (normalised)", fontsize=8)
        ax.legend(fontsize=6, frameon=False, loc="upper center")
        sns.despine(ax=ax)
        rows.append({"marker": m, "unrefined_cluster": parent, "threshold": t,
                     "below_type": "/".join(lo), "above_type": "/".join(hi),
                     "n_below_type": len(a), "n_above_type": len(b),
                     "share_below_type_under_t": (a < t).mean(),
                     "share_above_type_over_t": (b > t).mean()})
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.tight_layout()
    rc.save(fig, "figS3-1B_split_histograms")
    plt.close(fig)
    out = pd.DataFrame(rows)
    out.to_csv(rc.OUT / "figS3-1B_split_histograms.csv", index=False)
    print(out.drop(columns=["unrefined_cluster"]).round(3).to_string(index=False))


def load_dna(cells: pd.DataFrame) -> pd.DataFrame:
    """DNA1 and DNA2 for the rows of rc.load_cells_markers(), in the same order (cached)."""
    path = rc.CACHE / "cells_dna.parquet"
    if path.exists():
        dna = pd.read_parquet(path)
    else:
        parts = []
        for chunk in pd.read_csv(rc.CELL_TABLE, usecols=["fov"] + DNA,
                                 dtype={c: "float32" for c in DNA}, chunksize=1_000_000):
            chunk["fov"] = chunk["fov"].astype(str)
            parts.append(chunk[chunk.fov.map(rc.in_revision_cohort)])
        dna = pd.concat(parts, ignore_index=True)
        dna.to_parquet(path, index=False)
    if not np.array_equal(dna.fov.values, cells.fov.astype(str).values):
        raise ValueError("DNA cache and marker cache list different cells")
    return dna[DNA]


def ranksum_scores(x: pd.DataFrame, groups: pd.Series, levels) -> pd.DataFrame:
    """Rank-sum z score of every column of x, each level vs all other rows."""
    n = float(len(x))  # float: k(n - k)(n + 1) overflows int64 at this cohort size
    masks = {g: (groups == g).to_numpy() for g in levels}
    out = {}
    for m in x.columns:
        r = rankdata(x[m].to_numpy())
        out[m] = {}
        for g, k in masks.items():
            nk = float(k.sum())
            out[m][g] = (r[k].sum() - nk * (n + 1) / 2) / np.sqrt(nk * (n - nk) * (n + 1) / 12)
    return pd.DataFrame(out)


def rank_panel(ax, scores: pd.Series, title: str, fontsize: float) -> None:
    """Channel names at their score, in decreasing order (scanpy layout)."""
    s = scores.sort_values(ascending=False)
    pad = s.max() - s.min()
    ax.set_xlim(-0.9, len(s) - 0.1)
    ax.set_ylim(s.min() - 0.03 * pad, s.max() + 0.48 * pad)
    for i, (m, v) in enumerate(s.items()):
        ax.text(i, v, DISPLAY.get(m, m), rotation=90, ha="center", va="bottom", fontsize=fontsize)
    ax.set_title(title, fontsize=fontsize + 4)


def ranked_wilcoxon(cells: pd.DataFrame) -> None:
    x = pd.concat([cells[rc.MARKERS], load_dna(cells)], axis=1).fillna(0)
    label = cells.label.replace(POOL_PROL)
    levels = sorted(label.unique())
    sc = ranksum_scores(x, label, levels)
    sc.rename(columns=DISPLAY).to_csv(rc.OUT / "figS3-2_ranked_wilcoxon.csv", index_label="cell_type")
    ncol = 4
    nrow = int(np.ceil(len(levels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 3.8 * nrow))
    for i, (ax, g) in enumerate(zip(axes.flat, levels)):
        rank_panel(ax, sc.loc[g], f"{g} vs. rest", 8)
        if i % ncol == 0:
            ax.set_ylabel("Wilcoxon score")
        if i + ncol >= len(levels):
            ax.set_xlabel("ranking")
    for ax in axes.flat[len(levels):]:
        ax.axis("off")
    fig.tight_layout()
    rc.save(fig, "figS3-2_ranked_wilcoxon")
    plt.close(fig)


def nkcd8_markers(cells: pd.DataFrame) -> None:
    rois = rc.roi_table(cells.fov.unique())
    pre = rois[rois.sample_type == "pre"]
    rc.check(pre, "pre")
    nk = cells[(cells.label == "NK/CD8") & cells.fov.isin(set(pre.fov))]
    nk = nk.merge(pre[["fov", "patient_id", "response"]], on="fov")
    score = ranksum_scores(nk[NKCD8_CHANNELS].fillna(0), nk.response, ["Non-Responder"]).loc["Non-Responder"]

    per_pat = nk.groupby(["patient_id", "response"])[rc.MARKERS].median().reset_index()
    rows = []
    for m in rc.MARKERS:
        r = per_pat.loc[per_pat.response == "Responder", m]
        n = per_pat.loc[per_pat.response == "Non-Responder", m]
        u, p = mannwhitneyu(r, n, alternative="two-sided")
        rows.append({"marker": m, "cell_level_score_NR_vs_R": score.get(m, np.nan),
                     "median_R": r.median(), "median_NR": n.median(), "U": u, "p": p,
                     "cliffs_delta_R_vs_NR": rc.cliffs_delta(r, n)})
    st = pd.DataFrame(rows)
    st["q_BH"] = rc.bh(st.p)
    st["marker"] = st.marker.replace(DISPLAY)
    st.to_csv(rc.OUT / "figS4-2C_nkcd8_markers_stats.csv", index=False)
    print(f"\nNK/CD8 cells: {len(nk)} in {per_pat.patient_id.nunique()} patients")
    print(st.dropna().sort_values("cell_level_score_NR_vs_R", ascending=False).round(4).to_string(index=False))

    fig, ax = plt.subplots(figsize=(6.4, 5))
    rank_panel(ax, score, "Non-Responder vs. Responder", 10)
    ax.set_xlabel("Markers [ranking]")
    ax.set_ylabel("Wilcoxon [score]")
    fig.tight_layout()
    rc.save(fig, "figS4-2C_nkcd8_markers")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=["S3-1A", "S3-1B", "S3-2", "S4-2C"])
    args = ap.parse_args()
    rc.OUT.mkdir(parents=True, exist_ok=True)
    if "S3-1A" in args.only:
        init = pd.read_csv(PIXIE / "cell_meta_cluster_channel_avg.csv")
        heatmap(init.set_index("cell_meta_cluster_rename"), "figS3-1A_initial_cluster_heatmap")
    if {"S3-1B", "S3-2", "S4-2C"} & set(args.only):
        cells = cells_labelled()
        if "S3-1B" in args.only:
            split_histograms(cells)
        if "S3-2" in args.only:
            ranked_wilcoxon(cells)
        if "S4-2C" in args.only:
            nkcd8_markers(cells)
    print(f"\nwritten to {rc.OUT}")


if __name__ == "__main__":
    main()
