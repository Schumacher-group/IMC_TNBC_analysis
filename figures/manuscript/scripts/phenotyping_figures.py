#!/usr/bin/env python
"""Cell type annotation figures.

    3B     cell type x channel heatmap, final clusters
    S3-1A  the same for the initial (unrefined) SOM meta clusters
    S3-1B  marker histograms for every Table S1 split, with the threshold
    S3-2   ranked Wilcoxon scores of each channel, cell type vs all other cells
    S4-2C  marker abundance in NK/CD8 cells, responders vs non-responders

Heatmaps follow 3_Pixie_Cluster_Cells.ipynb section 4.3: channel means per
cluster, z-scored per channel across clusters, clipped to [-3, 3], rows and
columns ordered by hierarchical clustering.
S3-1A replots the committed Pixie artefact for the 12 initial meta clusters
(phenotyping/pixie/published_run/.../cell_meta_cluster_channel_avg.csv), which
describes the whole Pixie run.
3B is computed from the cell table (mean whole-cell intensity per final label,
808-ROI cohort). The committed cell_meta_cluster_channel_avg_prol.csv is not
used: its 21 rows are copies of the 12 initial-cluster rows under the final
names, mismatched (for example its "B7H4 Cancer cell" row is the Fibroblast
row), so it does not describe the final clusters.

S3-1B: no per-cell pre-refinement label is stored, so each split is shown on
the cells that ended up in its two daughter types (final labels): the < t
daughter and the > t daughter, with the Table S1 threshold t. A daughter type
can also receive cells from another parent (for example Cancer cell from the
APC E-Cadherin split), so these are the final populations, not the exact pool
that was split. The CSV gives, per split, the share of each daughter on the
expected side of t, which checks Table S1 against the cell table.

S3-2: scanpy rank_genes_groups (Wilcoxon) on whole-cell intensities of the
annotation channels, on a random 200,000-cell sample (seed 0) of the 808-ROI
cohort; Unassigned is left out.

S4-2C: NK/CD8 cells in the 593 pre-treatment ROIs; per patient, the median of
each marker over its NK/CD8 cells; Mann-Whitney U, BH across markers.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu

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
NKCD8_MARKERS = ["Pan-keratin", "Beta-Catenin", "E-Cadherin", "Collage-Type_I", "CD8a", "CD3",
                 "Granzyme-B", "CD107a", "CD45", "Vimentin", "Alpha-SMA", "B7-H4"]


def cells_labelled() -> pd.DataFrame:
    c = rc.load_cells_markers()
    c["label"] = c.cell_meta_cluster.astype(str).replace(rc.MANUSCRIPT_NAMES)
    return c


def heatmap(df: pd.DataFrame, stem: str) -> None:
    df = df[ANNOT_CHANNELS].copy()
    df.index = [rc.MANUSCRIPT_NAMES.get(i, i) for i in df.index]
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


def ranked_wilcoxon(cells: pd.DataFrame, n: int = 200_000) -> None:
    import anndata as ad
    import scanpy as sc
    c = cells[cells.label != "Unassigned"].sample(n=n, random_state=0)
    a = ad.AnnData(c[ANNOT_CHANNELS + ["Ki-67"]].to_numpy(np.float32),
                   obs=pd.DataFrame({"cell_type": pd.Categorical(c.label.values)}))
    a.var_names = ANNOT_CHANNELS + ["Ki-67"]
    sc.tl.rank_genes_groups(a, "cell_type", method="wilcoxon")
    sc.pl.rank_genes_groups(a, n_genes=10, sharey=False, ncols=5, show=False, fontsize=9)
    fig = plt.gcf()
    rc.save(fig, "figS3-2_ranked_wilcoxon", dpi=200)
    plt.close(fig)
    res = sc.get.rank_genes_groups_df(a, group=None)
    res.to_csv(rc.OUT / "figS3-2_ranked_wilcoxon.csv", index=False)


def nkcd8_markers(cells: pd.DataFrame) -> None:
    rois = rc.roi_table(cells.fov.unique())
    pre = rois[rois.sample_type == "pre"]
    rc.check(pre, "pre")
    nk = cells[(cells.label == "NK/CD8") & cells.fov.isin(set(pre.fov))]
    nk = nk.merge(pre[["fov", "patient_id", "response"]], on="fov")
    per_pat = nk.groupby(["patient_id", "response"])[rc.MARKERS].median().reset_index()
    rows = []
    for m in rc.MARKERS:
        r = per_pat.loc[per_pat.response == "Responder", m]
        n = per_pat.loc[per_pat.response == "Non-Responder", m]
        u, p = mannwhitneyu(r, n, alternative="two-sided")
        rows.append({"marker": m, "median_R": r.median(), "median_NR": n.median(), "U": u, "p": p,
                     "cliffs_delta_R_vs_NR": rc.cliffs_delta(r, n)})
    st = pd.DataFrame(rows)
    st["q_BH"] = rc.bh(st.p)
    st.to_csv(rc.OUT / "figS4-2C_nkcd8_markers_stats.csv", index=False)
    print(f"\nNK/CD8 cells: {len(nk)} in {per_pat.patient_id.nunique()} patients")
    print(st.set_index("marker").loc[NKCD8_MARKERS].round(4).to_string())

    long = per_pat.melt(id_vars=["patient_id", "response"], value_vars=NKCD8_MARKERS,
                        var_name="marker", value_name="intensity")
    fig, axes = plt.subplots(2, 6, figsize=(15, 5.5))
    lv = ["Non-Responder", "Responder"]
    for ax, m in zip(axes.flat, NKCD8_MARKERS):
        d = long[long.marker == m]
        sns.boxplot(data=d, x="response", y="intensity", order=lv, hue="response", hue_order=lv,
                    palette=rc.PALETTE_RESPONSE, showfliers=False, width=0.5,
                    boxprops={"alpha": 0.4}, ax=ax, legend=False)
        sns.stripplot(data=d, x="response", y="intensity", order=lv, hue="response", hue_order=lv,
                      palette=rc.PALETTE_RESPONSE, size=3, jitter=0.15, ax=ax, legend=False)
        row = st.set_index("marker").loc[m]
        ax.set_title(f"{m}\np = {row.p:.2g}, q = {row.q_BH:.2g}", fontsize=9)
        ax.set_xlabel("")
        ax.set_ylabel("patient median" if ax in axes[:, 0] else "")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["NR", "R"])
        sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, "figS4-2C_nkcd8_markers")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=["3B", "S3-1A", "S3-1B", "S3-2", "S4-2C"])
    args = ap.parse_args()
    rc.OUT.mkdir(parents=True, exist_ok=True)
    if "S3-1A" in args.only:
        init = pd.read_csv(PIXIE / "cell_meta_cluster_channel_avg.csv")
        heatmap(init.set_index("cell_meta_cluster_rename"), "figS3-1A_initial_cluster_heatmap")
    if {"3B", "S3-1B", "S3-2", "S4-2C"} & set(args.only):
        cells = cells_labelled()
        if "3B" in args.only:
            heatmap(cells.groupby("label")[ANNOT_CHANNELS].mean(), "fig3B_cluster_heatmap")
        if "S3-1B" in args.only:
            split_histograms(cells)
        if "S3-2" in args.only:
            ranked_wilcoxon(cells)
        if "S4-2C" in args.only:
            nkcd8_markers(cells)
    print(f"\nwritten to {rc.OUT}")


if __name__ == "__main__":
    main()
