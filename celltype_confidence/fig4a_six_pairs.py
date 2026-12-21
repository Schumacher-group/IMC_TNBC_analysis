#!/usr/bin/env python
"""Fig. 4A as one list of six pairs: fig4a_ne_pairs.CORE without the two Macrophage M2 pairs,
plus Memory CD4 : CD8 and Cancer cell Prol : CD8, BH across these six. Same per-patient NE values (regenerated
published-label matrix, ne_regen) and two-sided Mann-Whitney U as fig4a5c_regen.fig4a.
Cleaned labels (rmS matrix): same tests, own BH across six, added as columns.
Pairs ordered by published p. Writes output/ne_regen/fig4a_six_pairs_2026-12-20.{png,pdf}
and _stats.csv. Changes no existing file."""
import pickle

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu

from fig4a5c_regen import OUTD, PRESPEC, rc, f4

PAIRS = {k: v for k, v in {**f4.CORE, **PRESPEC}.items() if "Macrophage M2" not in v}
assert len(PAIRS) == 6, PAIRS
STEM = "fig4a_six_pairs_2026-12-20"


def run(pkl):
    ne = pickle.load(open(OUTD / pkl, "rb"))
    rois = rc.roi_table(ne.keys())
    rois = rois[rois.sample_type == "pre"].reset_index(drop=True)
    rc.check(rois, "pre")
    rows, data = [], []
    for key, (a, b) in PAIRS.items():
        pp = f4.per_patient(ne, rois, a, b)
        nr = pp.loc[pp.response == "Non-Responder", "z"].to_numpy()
        r = pp.loc[pp.response == "Responder", "z"].to_numpy()
        u, p = mannwhitneyu(nr, r, alternative="two-sided")
        rows.append({"pair": f"{a} : {b}", "n_R": len(r), "n_NR": len(nr), "U": u, "p": p,
                     "cliffs_delta_NR_minus_R": rc.cliffs_delta(nr, r)})
        pp["pair"] = f"{f4.DISPLAY.get(a, a)}\n{f4.DISPLAY.get(b, b)}"
        pp["key"] = f"{a} : {b}"
        data.append(pp)
    s = pd.DataFrame(rows)
    s["q_BH6"] = rc.bh(s.p)
    return s, pd.concat(data, ignore_index=True)


def main():
    pub, data = run("neighbours_matrix_orig_2026-12-18.pkl")
    cln, _ = run("neighbours_matrix_rmS_2026-12-18.pkl")
    cln = cln.rename(columns={c: f"{c}_cleaned" for c in cln.columns if c != "pair"})
    st = pub.merge(cln, on="pair").sort_values("p").reset_index(drop=True)
    data = data[data.key.isin(st.pair)]
    st.to_csv(OUTD / f"{STEM}_stats.csv", index=False)

    keymap = dict(zip(data.key, data.pair))
    order = [keymap[k] for k in st.pair]
    hue_order = ["Responder", "Non-Responder"]
    fig, ax = plt.subplots(figsize=(1.6 * len(order) + 1, 4))
    sns.violinplot(data=data, x="pair", y="z", hue="response", order=order,
                   hue_order=hue_order, palette=rc.PALETTE_RESPONSE, inner=None,
                   cut=0, saturation=1, linewidth=0.8, ax=ax)
    for coll in ax.collections:
        coll.set_alpha(0.35)
    sns.stripplot(data=data, x="pair", y="z", hue="response", order=order,
                  hue_order=hue_order, palette=rc.PALETTE_RESPONSE, dodge=True,
                  size=3, jitter=0.15, ax=ax, legend=False)
    ax.axhline(0, color="grey", lw=0.6, ls="--")
    ytxt = data.z.max() * 1.05 + 0.5
    for i, row in st.iterrows():
        ax.text(i, ytxt, f"q = {row.q_BH6:.2g}", ha="center", va="bottom", fontsize=8)
    ax.set_xlabel("")
    ax.set_ylabel("Neighbourhood enrichment (z-score)\nmean over each patient's ROIs")
    ax.legend(title="", frameon=False, loc="lower left")
    sns.despine(ax=ax)
    fig.savefig(OUTD / f"{STEM}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTD / f"{STEM}.pdf", bbox_inches="tight")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.precision", 4):
        print(st.to_string(index=False))


if __name__ == "__main__":
    main()
