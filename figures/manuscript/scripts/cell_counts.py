#!/usr/bin/env python
"""Cell type fractions per ROI and cancer cell ratios, on the 808-ROI cohort.

    S4-1A  fraction of each cell type per ROI, responders vs non-responders
           (pre-treatment, 593 ROIs)
    S4-1B  Wilcoxon rank-sum score of those fractions, responders vs non-responders
    S4-1C  B7H4 Cancer cell / Cancer cell, B7H4 Cancer cell Prol / Cancer cell Prol
    S4-1D  B7H4 Cancer cell Prol / B7H4 Cancer cell, Cancer cell Prol / Cancer cell
    S5-1A  as S4-1A, non-responders pre vs post (330 ROIs)
    5B     the four ratios of S4-1C/D, non-responders pre vs post

Replaces figures/manuscript/Notebooks/Cell Counts.ipynb, with the same
definitions: per-ROI counts divided by the ROI's total (Unassigned left out of
the total), the derived "Pro-Tumour Agents" (Regulatory T cell + B7H4 Cancer
cell + Macrophage M2), bars at the median with bootstrapped 95% CIs, one point
per ROI, Kruskal-Wallis tests (BH across cell types in A; one test per ratio).
A ratio is computed only in ROIs whose denominator type is present.
S4-1B: the rank-sum z statistic per cell type, positive when the fraction is
higher in responders.

Unit: ROI, as published. The CSVs also give a patient-level test (patient
median over ROIs, Mann-Whitney U) for reference.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import kruskal, mannwhitneyu, ranksums

import revision_cohort as rc

ORDER = rc.CELL_TYPES + ["Pro-Tumour Agents"]
PALETTE_PREPOST = {"pre": "gold", "post": "darkmagenta"}
RATIOS = [  # (numerator, denominator, panel)
    ("B7H4 Cancer cell", "Cancer cell", "C"),
    ("B7H4 Cancer cell Prol", "Cancer cell Prol", "C"),
    ("B7H4 Cancer cell Prol", "B7H4 Cancer cell", "D"),
    ("Cancer cell Prol", "Cancer cell", "D"),
]


def stars(p: float) -> str:
    return "****" if p <= 1e-4 else "***" if p <= 1e-3 else "**" if p <= 1e-2 else \
        "*" if p <= 0.05 else "ns"


def roi_fractions(cells: pd.DataFrame, rois: pd.DataFrame) -> pd.DataFrame:
    counts = (cells[cells.fov.isin(set(rois.fov))]
              .groupby(["fov", "label"], observed=True).size().unstack(fill_value=0))
    counts = counts.drop(columns=["Unassigned"], errors="ignore")
    counts = counts.reindex(columns=rc.CELL_TYPES, fill_value=0)
    frac = counts.div(counts.sum(axis=1), axis=0)
    frac["Pro-Tumour Agents"] = frac[["Regulatory T cell", "B7H4 Cancer cell", "Macrophage M2"]].sum(axis=1)
    return frac.join(rois.set_index("fov")[["patient_id", "response", "sample_type"]])


def test_groups(frac: pd.DataFrame, group: str, levels, cols) -> pd.DataFrame:
    rows = []
    a_lab, b_lab = levels
    pat = frac.groupby(["patient_id", group])[cols].median().reset_index()
    for c in cols:
        a = frac.loc[frac[group] == a_lab, c]
        b = frac.loc[frac[group] == b_lab, c]
        a, b = a.dropna(), b.dropna()
        h, p = kruskal(a, b)
        z, _ = ranksums(b, a)  # positive: higher in the second level
        pa = pat.loc[pat[group] == a_lab, c].dropna()
        pb = pat.loc[pat[group] == b_lab, c].dropna()
        _, pp = mannwhitneyu(pa, pb, alternative="two-sided")
        rows.append({"cell_type": c, f"median_{a_lab}": a.median(), f"median_{b_lab}": b.median(),
                     "n_" + a_lab: len(a), "n_" + b_lab: len(b), "H": h, "p_KW": p,
                     "ranksum_z": z, "p_patient_MWU": pp})
    return pd.DataFrame(rows)


def barplot(frac, group, levels, palette, stats, stem, figsize=(18, 6)):
    long = frac.reset_index().melt(id_vars=["fov", "patient_id", "response", "sample_type"],
                                   value_vars=ORDER, var_name="cell_type", value_name="fraction")
    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(data=long, x="cell_type", y="fraction", hue=group, hue_order=levels, order=ORDER,
                estimator="median", errorbar=("ci", 95), palette=palette, edgecolor="white",
                linewidth=1, ax=ax, seed=0)
    sns.stripplot(data=long, x="cell_type", y="fraction", hue=group, hue_order=levels,
                  order=ORDER, dodge=True, size=2, palette=palette, alpha=0.4, ax=ax,
                  legend=False)
    ymax = long.fraction.max()
    for i, ct in enumerate(ORDER):
        q = stats.set_index("cell_type").loc[ct, "q_KW_BH"]
        if q <= 0.05:
            top = long.loc[long.cell_type == ct, "fraction"].max()
            ax.text(i, top + 0.01 * ymax, stars(q), ha="center", va="bottom", fontsize=11)
    ax.set_xlabel("Cell type", fontsize=14)
    ax.set_ylabel("Cell type count / ROI total cell count", fontsize=14)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels(ORDER, rotation=45, ha="right", fontsize=12)
    ax.set_ylim(bottom=0)
    ax.legend(title="", frameon=False)
    sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, stem)
    plt.close(fig)


def ratio_panels(frac, group, levels, palette, ratios, stem):
    fig, axes = plt.subplots(1, len(ratios), figsize=(3.2 * len(ratios), 4.5))
    rows = []
    for ax, (num, den, _) in zip(np.atleast_1d(axes), ratios):
        d = frac[frac[den] > 1e-7].copy()
        d["ratio"] = d[num] / d[den]
        a = d.loc[d[group] == levels[0], "ratio"]
        b = d.loc[d[group] == levels[1], "ratio"]
        h, p = kruskal(a, b)
        rows.append({"numerator": num, "denominator": den, f"n_{levels[0]}": len(a),
                     f"n_{levels[1]}": len(b), f"median_{levels[0]}": a.median(),
                     f"median_{levels[1]}": b.median(), "H": h, "p_KW": p})
        sns.barplot(data=d, x=group, y="ratio", order=levels, hue=group, hue_order=levels,
                    estimator="median", errorbar=("ci", 95), palette=palette, edgecolor="white",
                    ax=ax, seed=0, legend=False)
        top = ax.get_ylim()[1]
        ax.plot([0, 0, 1, 1], [top * 1.02, top * 1.05, top * 1.05, top * 1.02], c="k", lw=1)
        ax.text(0.5, top * 1.06, stars(p), ha="center", va="bottom")
        ax.set_ylim(0, top * 1.15)
        ax.set_xlabel("")
        ax.set_ylabel(f"{num} /\n{den} per ROI", fontsize=10)
        sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, stem)
    plt.close(fig)
    out = pd.DataFrame(rows)
    out.to_csv(rc.OUT / f"{stem}_stats.csv", index=False)
    return out


def ranksum_panel(stats, stem):
    s = stats.set_index("cell_type").ranksum_z.drop("Pro-Tumour Agents").sort_values()
    fig, ax = plt.subplots(figsize=(5, 6))
    colours = [rc.PALETTE_RESPONSE["Responder"] if v > 0 else rc.PALETTE_RESPONSE["Non-Responder"]
               for v in s.values]
    ax.barh(s.index, s.values, color=colours)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_xlabel("Wilcoxon rank-sum score\n(> 0: higher in responders)")
    sns.despine(ax=ax)
    fig.tight_layout()
    rc.save(fig, stem)
    plt.close(fig)


def main():
    cells = rc.load_cells_min()
    cells["label"] = cells.cell_meta_cluster.astype(str).replace(rc.MANUSCRIPT_NAMES)
    rois = rc.roi_table(cells.fov.unique())
    rc.check(rois, "all")
    rc.OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)

    # S4-1: responders vs non-responders, pre-treatment
    pre = rois[rois.sample_type == "pre"]
    rc.check(pre, "pre")
    f = roi_fractions(cells, pre)
    lv = ["Non-Responder", "Responder"]
    s = test_groups(f, "response", lv, ORDER)
    s["q_KW_BH"] = rc.bh(s.p_KW)
    s.to_csv(rc.OUT / "figS4-1AB_fractions_response_stats.csv", index=False)
    barplot(f, "response", lv, rc.PALETTE_RESPONSE, s, "figS4-1A_fractions_response")
    ranksum_panel(s, "figS4-1B_ranksum_response")
    r = ratio_panels(f, "response", lv, rc.PALETTE_RESPONSE, RATIOS, "figS4-1CD_ratios_response")
    print("S4-1A/B\n", s.round(4).to_string(index=False), "\n\nS4-1C/D\n", r.round(4).to_string(index=False))

    # S5-1A and 5B: non-responders, pre vs post
    nr = rois[rois.response == "Non-Responder"]
    f = roi_fractions(cells, nr)
    lv = ["pre", "post"]
    s = test_groups(f, "sample_type", lv, ORDER)
    s["q_KW_BH"] = rc.bh(s.p_KW)
    s.to_csv(rc.OUT / "figS5-1A_fractions_prepost_stats.csv", index=False)
    barplot(f, "sample_type", lv, PALETTE_PREPOST, s, "figS5-1A_fractions_prepost")
    r = ratio_panels(f, "sample_type", lv, PALETTE_PREPOST, RATIOS, "fig5B_ratios_prepost")
    print(f"\nnon-responders: {len(nr)} ROIs, {nr.patient_id.nunique()} patients")
    print("S5-1A\n", s.round(4).to_string(index=False), "\n\n5B\n", r.round(4).to_string(index=False))
    print(f"\nwritten to {rc.OUT}")


if __name__ == "__main__":
    main()
