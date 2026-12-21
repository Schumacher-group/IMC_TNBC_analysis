#!/usr/bin/env python
"""Fig. 4A and Fig. 5C from the regenerated published-label NE matrices
(output/ne_regen/neighbours_matrix_orig_2026-12-18.pkl, see ne_regen.py).

Fig. 4A: the six literature pairs of figures/manuscript/scripts/fig4a_ne_pairs.py
(CORE, imported, not edited) as one set and Memory CD4 : CD8 and Cancer cell Prol :
CD8 as a separately marked prespecified set; BH within each set. Per patient
(Patient_ID) mean z over the ROIs with both types; two-sided Mann-Whitney U;
plotting copied from fig4a_ne_pairs.main, with q annotated per pair.
Fig. 5C: the four pairs of ne_figures.FIG5C_PAIRS, plotting copied from
ne_figures.fig5c, with BH q added to each panel's annotation.
Writes output/ne_regen/fig4a_2026-12-18.* and fig5c_2026-12-18.* (png, pdf, stats csv).
"""
import pickle
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu, wilcoxon

import common as c

sys.path.insert(0, str(c.ROOT / "figures" / "manuscript" / "scripts"))
import revision_cohort as rc  # noqa: E402
import fig4a_ne_pairs as f4  # noqa: E402
import ne_figures as nf  # noqa: E402

OUTD = c.OUT / "ne_regen"
PKL = OUTD / "neighbours_matrix_orig_2026-12-18.pkl"
PRESPEC = {"cd4_cd8": ("Memory CD4 T cell", "CD8 T cell"),
           "cancerprol_cd8": ("Cancer cell Prol", "CD8 T cell")}


def save(fig, stem):
    fig.savefig(OUTD / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTD / f"{stem}.pdf", bbox_inches="tight")


def fig4a(ne):
    rois = rc.roi_table(ne.keys())
    rois = rois[rois.sample_type == "pre"].reset_index(drop=True)
    rc.check(rois, "pre")
    data, stats = [], []
    for setname, pairs in (("literature", f4.CORE), ("prespecified CD8", PRESPEC)):
        block = []
        for key, (a, b) in pairs.items():
            pp = f4.per_patient(ne, rois, a, b)
            nr = pp.loc[pp.response == "Non-Responder", "z"].to_numpy()
            r = pp.loc[pp.response == "Responder", "z"].to_numpy()
            u, p = mannwhitneyu(nr, r, alternative="two-sided")
            block.append({"key": key, "a": a, "b": b, "set": setname, "n_NR": len(nr), "n_R": len(r),
                          "median_NR": pd.Series(nr).median(), "median_R": pd.Series(r).median(),
                          "U": u, "p": p, "cliffs_delta_NR_minus_R": rc.cliffs_delta(nr, r)})
            pp["pair"] = f"{f4.DISPLAY.get(a, a)}\n{f4.DISPLAY.get(b, b)}"
            data.append(pp)
        q = rc.bh([x["p"] for x in block])
        for x, qq in zip(block, q):
            x["q_BH_within_set"] = qq
        stats.extend(block)
    stats = pd.DataFrame(stats)
    data = pd.concat(data, ignore_index=True)
    stats.to_csv(OUTD / "fig4a_2026-12-18_stats.csv", index=False)
    data.to_csv(OUTD / "fig4a_2026-12-18_per_patient.csv", index=False)

    order = list(dict.fromkeys(data.pair))
    hue_order = ["Responder", "Non-Responder"]
    fig, ax = plt.subplots(figsize=(1.6 * len(order) + 1, 4))
    n_lit = len(f4.CORE)
    ax.axvspan(n_lit - 0.5, len(order) - 0.5, color="0.93", zorder=0, lw=0)
    sns.violinplot(data=data, x="pair", y="z", hue="response", order=order,
                   hue_order=hue_order, palette=rc.PALETTE_RESPONSE, inner=None,
                   cut=0, saturation=1, linewidth=0.8, ax=ax)
    for coll in ax.collections:
        coll.set_alpha(0.35)
    sns.stripplot(data=data, x="pair", y="z", hue="response", order=order,
                  hue_order=hue_order, palette=rc.PALETTE_RESPONSE, dodge=True,
                  size=3, jitter=0.15, ax=ax, legend=False)
    ax.axhline(0, color="grey", lw=0.6, ls="--")
    ymax = data.z.max()
    for i, row in stats.iterrows():
        ax.text(i, ymax * 1.05 + 0.5, f"q = {row.q_BH_within_set:.2g}", ha="center", va="bottom", fontsize=8)
    ytop = ymax * 1.05 + 0.5 + (ymax * 0.12 + 1.2)
    ax.text((n_lit - 1) / 2, ytop, "Literature pairs (BH across 6)", ha="center", va="bottom", fontsize=8.5,
            fontweight="bold")
    ax.text(n_lit + (len(order) - n_lit - 1) / 2, ytop, "Prespecified CD8 pairs (BH across 2)", ha="center",
            va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("Neighbourhood enrichment (z-score)\nmean over each patient's ROIs")
    ax.legend(title="", frameon=False, loc="lower left")
    sns.despine(ax=ax)
    save(fig, "fig4a_2026-12-18")
    plt.close(fig)
    return stats


def fig5c(ne):
    rois = rc.roi_table(ne.keys())
    rois = rois[rois.response == "Non-Responder"].reset_index(drop=True)
    stats, data = [], []
    for a, b in nf.FIG5C_PAIRS:
        pp = rc.ne_pair_per_patient(ne, rois, a, b)
        pre = pp[pp.sample_type == "pre"].set_index("patient_id").z
        post = pp[pp.sample_type == "post"].set_index("patient_id").z
        u, p = mannwhitneyu(pre, post, alternative="two-sided")
        both = pre.index.intersection(post.index)
        w, pw = wilcoxon(pre[both], post[both])
        stats.append({"a": a, "b": b, "n_pre": len(pre), "n_post": len(post),
                      "median_pre": pre.median(), "median_post": post.median(),
                      "U": u, "p_MWU": p, "n_paired": len(both), "W": w, "p_signed_rank": pw,
                      "cliffs_delta_post_minus_pre": rc.cliffs_delta(post, pre)})
        pp["pair"] = f"{a}\n{b}"
        data.append(pp)
    stats = pd.DataFrame(stats)
    stats["q_MWU_BH"] = rc.bh(stats.p_MWU)
    stats["q_signed_rank_BH"] = rc.bh(stats.p_signed_rank)
    stats.to_csv(OUTD / "fig5c_2026-12-18_stats.csv", index=False)
    data = pd.concat(data, ignore_index=True)
    data.to_csv(OUTD / "fig5c_2026-12-18_per_patient.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(7, 7))
    for ax, (a, b), (_, row) in zip(axes.flat, nf.FIG5C_PAIRS, stats.iterrows()):
        d = data[data.pair == f"{a}\n{b}"]
        sns.violinplot(data=d, x="sample_type", y="z", order=["pre", "post"], hue="sample_type",
                       palette=nf.PALETTE_PREPOST, inner="box", cut=0, saturation=1, ax=ax,
                       legend=False)
        ax.set_title(f"{a} -\n{b}", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("NE (z-score)")
        ax.text(0.5, 1.0, f"U = {row.U:.0f}, p = {row.p_MWU:.2g}, q = {row.q_MWU_BH:.2g}",
                transform=ax.transAxes, ha="center", va="top", fontsize=8)
        sns.despine(ax=ax)
    fig.tight_layout()
    save(fig, "fig5c_2026-12-18")
    plt.close(fig)
    return stats


def main():
    ne = pickle.load(open(PKL, "rb"))
    s4 = fig4a(ne)
    s5 = fig5c(ne)
    with pd.option_context("display.width", 220, "display.precision", 4):
        print(s4.drop(columns=["key"]).to_string(index=False))
        print(s5.to_string(index=False))


if __name__ == "__main__":
    main()
