#!/usr/bin/env python
"""Neighbourhood enrichment figures other than Fig. 4A, on the 808-ROI cohort.

    S4-2A  NE heatmaps, responders and non-responders, pre-treatment
    S4-2B  difference, responders minus non-responders
    5C     NE violins for four pairs, non-responders pre vs post
    S5-1B  NE heatmaps, non-responders pre and post
    S5-1C  difference, pre minus post
    Table 1 and S5-2
           all pairs ranked by (R pre - NR pre) + (NR pre - NR post); the top
           four shown per patient in three groups

Data: the stored per-ROI squidpy z-score matrices (see revision_cohort.load_ne).
Pre vs post and S5-2 post values come from the non-responder file, the
responder vs non-responder contrasts from the pre-treatment file, as in the
published notebooks (Neighbourhood_Enrichment.ipynb, nbr_enrich_violins.ipynb).

Heatmaps follow Neighbourhood_Enrichment.ipynb: types absent from an ROI count
as 0, and each cell shows mean / standard deviation of z across the group's
ROIs; only the lower triangle is drawn.

Violins and Table 1 are patient level (Patient_ID): mean z over the ROIs that
contain both types. Pre vs post: two-sided Mann-Whitney U, as published, plus
the Wilcoxon signed-rank test on patients with both time points (the samples
are matched), and BH across the four pairs.

Outputs go to figures/manuscript/replots/.
"""
import itertools

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu, wilcoxon

import revision_cohort as rc

PALETTE_PREPOST = {"pre": "gold", "post": "darkmagenta"}
FIG5C_PAIRS = [
    ("Macrophage M1", "Memory CD4 T cell"),
    ("Antigen presenting cell", "Regulatory T cell"),
    ("Cancer cell Prol", "CD8 T cell"),
    ("Macrophage M1", "Fibroblast"),
]
GROUPS_S52 = ["Non-Responder (pre)", "Responder (pre)", "Non-Responder (post)"]
PALETTE_S52 = {"Non-Responder (pre)": "maroon", "Responder (pre)": "darkgreen",
               "Non-Responder (post)": "darkmagenta"}


def mean_over_std(stack: np.ndarray) -> pd.DataFrame:
    with np.errstate(invalid="ignore", divide="ignore"):
        v = np.nanmean(stack, axis=0) / np.nanstd(stack, axis=0)
    return pd.DataFrame(v, index=rc.CELL_TYPES, columns=rc.CELL_TYPES)


def heatmap(df: pd.DataFrame, title: str, cmap: str, label: str, stem: str) -> None:
    df = df.copy()
    np.fill_diagonal(df.values, 0)
    mask = np.triu(np.ones_like(df, dtype=bool))
    fig, ax = plt.subplots(figsize=(9, 8))
    sns.heatmap(df, mask=mask, cmap=cmap, center=0, xticklabels=True, yticklabels=True,
                cbar_kws={"label": label}, ax=ax)
    ax.set_title(title)
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right", rotation_mode="anchor")
    fig.tight_layout()
    rc.save(fig, stem)
    plt.close(fig)
    df.to_csv(rc.OUT / f"{stem}.csv")


def heatmaps(ne_pre, rois_pre, ne_nr, rois_nr) -> None:
    groups = {}
    for resp in ("Responder", "Non-Responder"):
        fovs = rois_pre.fov[rois_pre.response == resp].tolist()
        groups[resp] = mean_over_std(rc.ne_stack(ne_pre, fovs))
    for st in ("pre", "post"):
        fovs = rois_nr.fov[rois_nr.sample_type == st].tolist()
        groups[st] = mean_over_std(rc.ne_stack(ne_nr, fovs))

    lab = "mean / s.d. of NE z-score across ROIs"
    heatmap(groups["Responder"], "Responders (pre-treatment)", "seismic", lab, "figS4-2A_ne_responders")
    heatmap(groups["Non-Responder"], "Non-responders (pre-treatment)", "seismic", lab,
            "figS4-2A_ne_nonresponders")
    heatmap(groups["Responder"] - groups["Non-Responder"], "Responders minus non-responders",
            "PuOr_r", "more co-localised in responders", "figS4-2B_ne_difference")
    heatmap(groups["pre"], "Non-responders, pre-treatment", "seismic", lab, "figS5-1B_ne_pre")
    heatmap(groups["post"], "Non-responders, post-treatment", "seismic", lab, "figS5-1B_ne_post")
    heatmap(groups["pre"] - groups["post"], "Pre- minus post-treatment (non-responders)",
            "PuOr_r", "more co-localised pre-treatment", "figS5-1C_ne_difference")


def fig5c(ne_nr, rois_nr) -> pd.DataFrame:
    stats, data = [], []
    for a, b in FIG5C_PAIRS:
        pp = rc.ne_pair_per_patient(ne_nr, rois_nr, a, b)
        pre = pp[pp.sample_type == "pre"].set_index("patient_id").z
        post = pp[pp.sample_type == "post"].set_index("patient_id").z
        u, p = mannwhitneyu(pre, post, alternative="two-sided")
        both = pre.index.intersection(post.index)
        w, pw = wilcoxon(pre[both], post[both])
        stats.append({"a": a, "b": b, "n_pre": len(pre), "n_post": len(post),
                      "median_pre": pre.median(), "median_post": post.median(),
                      "U": u, "p_MWU": p, "n_paired": len(both), "W": w, "p_signed_rank": pw})
        pp["pair"] = f"{a}\n{b}"
        data.append(pp)
    stats = pd.DataFrame(stats)
    stats["q_MWU_BH"] = rc.bh(stats.p_MWU)
    stats.to_csv(rc.OUT / "fig5C_ne_prepost_stats.csv", index=False)
    data = pd.concat(data, ignore_index=True)
    data.to_csv(rc.OUT / "fig5C_ne_prepost_per_patient.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(7, 7))
    for ax, (a, b), (_, row) in zip(axes.flat, FIG5C_PAIRS, stats.iterrows()):
        d = data[data.pair == f"{a}\n{b}"]
        sns.violinplot(data=d, x="sample_type", y="z", order=["pre", "post"], hue="sample_type",
                       palette=PALETTE_PREPOST, inner="box", cut=0, saturation=1, ax=ax,
                       legend=False)
        ax.set_title(f"{a} -\n{b}", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("NE (z-score)")
        ax.text(0.5, 1.0, f"U = {row.U:.0f}, p = {row.p_MWU:.2g}", transform=ax.transAxes,
                ha="center", va="top", fontsize=8)
        sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, "fig5C_ne_prepost")
    plt.close(fig)
    return stats


def table1_and_s52(ne_pre, rois_pre, ne_nr, rois_nr) -> pd.DataFrame:
    rows = []
    for a, b in itertools.combinations(rc.CELL_TYPES, 2):
        pp = rc.ne_pair_per_patient(ne_pre, rois_pre, a, b)
        nr = rc.ne_pair_per_patient(ne_nr, rois_nr, a, b)
        r_pre = pp.loc[pp.response == "Responder", "z"].mean()
        nr_pre = pp.loc[pp.response == "Non-Responder", "z"].mean()
        nr_pre_nrfile = nr.loc[nr.sample_type == "pre", "z"].mean()
        nr_post = nr.loc[nr.sample_type == "post", "z"].mean()
        d1, d2 = r_pre - nr_pre, nr_pre_nrfile - nr_post
        rows.append({"pair": f"{a} - {b}", "a": a, "b": b,
                     "NE_Rpre_minus_nRpre": d1, "NE_nRpre_minus_nRpost": d2, "NE_total": d1 + d2})
    t = pd.DataFrame(rows).dropna()
    t = t.reindex(t.NE_total.abs().sort_values(ascending=False).index).reset_index(drop=True)
    t.index += 1
    t.index.name = "rank"
    t.to_csv(rc.OUT / "table1_ne_ranked_pairs.csv")

    top = t.head(4)
    fig, axes = plt.subplots(2, 2, figsize=(8, 8))
    for ax, (_, row) in zip(axes.flat, top.iterrows()):
        pp = rc.ne_pair_per_patient(ne_pre, rois_pre, row.a, row.b)
        nr = rc.ne_pair_per_patient(ne_nr, rois_nr, row.a, row.b)
        d = pd.concat([
            pp[pp.response == "Non-Responder"].assign(group="Non-Responder (pre)"),
            pp[pp.response == "Responder"].assign(group="Responder (pre)"),
            nr[nr.sample_type == "post"].assign(group="Non-Responder (post)"),
        ])
        sns.boxplot(data=d, x="group", y="z", order=GROUPS_S52, width=0.3, showcaps=False,
                    showfliers=False, whiskerprops={"linewidth": 0},
                    boxprops={"facecolor": "none"}, ax=ax)
        sns.stripplot(data=d, x="group", y="z", order=GROUPS_S52, hue="group",
                      palette=PALETTE_S52, size=4, jitter=0.15, alpha=0.8, ax=ax, legend=False)
        ax.set_title(f"{row.a} -\n{row.b}", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("NE (z-score), patient mean")
        plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
        sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, "figS5-2_ne_top_pairs")
    plt.close(fig)
    return t


def main():
    ne_pre, rois_pre = rc.load_ne("pre")
    ne_nr, rois_nr = rc.load_ne("nonresp")
    rc.OUT.mkdir(parents=True, exist_ok=True)
    for name, r in [("pre-treatment file", rois_pre), ("non-responder file", rois_nr)]:
        g = r.groupby(["response", "sample_type"]).agg(ROIs=("fov", "size"),
                                                      patients=("patient_id", "nunique"))
        print(f"{name}:\n{g}\n")
    heatmaps(ne_pre, rois_pre, ne_nr, rois_nr)
    s = fig5c(ne_nr, rois_nr)
    with pd.option_context("display.width", 200, "display.precision", 3):
        print("Fig. 5C\n", s.to_string(index=False), "\n")
        t = table1_and_s52(ne_pre, rois_pre, ne_nr, rois_nr)
        print("Table 1 (top 6)\n", t.head(6).drop(columns=["a", "b"]).to_string())
    print(f"\nwritten to {rc.OUT}")


if __name__ == "__main__":
    main()
