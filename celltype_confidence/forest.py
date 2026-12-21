#!/usr/bin/env python
"""Side-by-side table and forest plot of original vs sensitivity results.
Writes output/side_by_side.csv and output/forest.png."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import common as c

SC = ["orig", "rmS", "rlS", "rm40", "rl40", "rm30", "rl30", "tregStrict"]


def main():
    rows = []
    x = pd.read_csv(c.OUT / "crosspcf_stats.csv")
    for t in ("Cancer cell", "all tumour"):
        for _, r in x[(x.cohort == 593) & (x.target == t)].iterrows():
            rows.append(dict(result=f"Cross-PCF CD8 -> {t}, 10-180 um (NR-R)", scenario=r.scenario,
                             effect=r.cliffs_delta, lo=r.ci_low, hi=r.ci_high, p=r.p, measure="Cliff's delta"))
    ne = pd.read_csv(c.OUT / "ne_stats.csv")
    for _, r in ne.iterrows():
        rows.append(dict(result=f"NE {r.pair} (NR-R)", scenario=r.scenario, effect=r.cliffs_delta,
                         lo=r.ci_low, hi=r.ci_high, p=r.p, measure="Cliff's delta"))
    ab = pd.read_csv(c.OUT / "abundance_stats.csv")
    for ct in ("Regulatory T cell", "CD8 T cell", "Antigen presenting cell", "NonCl Monocyte", "Macrophage M2"):
        for _, r in ab[ab.cell_type == ct].iterrows():
            rows.append(dict(result=f"Abundance {ct} (NR-R)", scenario=r.scenario, effect=r.cliffs_delta,
                             lo=r.ci_low, hi=r.ci_high, p=r.p, measure="Cliff's delta"))
    b7 = pd.read_csv(c.OUT / "b7h4_stats.csv")
    for (eff, stat), g in b7.groupby(["effector", "statistic"]):
        for _, r in g.iterrows():
            rows.append(dict(result=f"B7H4+ vs B7H4- tumour, {eff}, {stat} (paired)", scenario=r.scenario,
                             effect=r.rank_biserial, lo=r.rb_lo, hi=r.rb_hi, p=r.p_pooled,
                             measure="rank-biserial r"))
    df = pd.DataFrame(rows)
    df.to_csv(c.OUT / "side_by_side.csv", index=False)

    show = ["Cross-PCF CD8 -> Cancer cell, 10-180 um (NR-R)", "NE CD8-MemoryCD4 (NR-R)",
            "NE CD8-CancerProl (NR-R)", "NE MacHLA-Cancer (NR-R)", "NE B7H4Prol-Cancer (NR-R)",
            "Abundance Regulatory T cell (NR-R)", "B7H4+ vs B7H4- tumour, CD8, O/E 20 um (paired)",
            "B7H4+ vs B7H4- tumour, NK/CD8, O/E 20 um (paired)"]
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    for ax, res in zip(axes.ravel(), show):
        d = df[df.result == res].set_index("scenario").reindex([s for s in SC if s in set(df[df.result == res].scenario)])
        y = range(len(d))[::-1]
        cols = ["k" if s == "orig" else ("#4c72b0" if s.endswith("S") else "#dd8452" if "40" in s else
                                         "#c44e52" if "30" in s else "#55a868") for s in d.index]
        ax.hlines(list(y), d.lo, d.hi, colors=cols)
        ax.scatter(d.effect, list(y), c=cols, zorder=3)
        ax.axvline(0, color="0.5", ls=":")
        ax.set_yticks(list(y))
        ax.set_yticklabels(d.index, fontsize=8)
        ax.set_title(res.replace(" (NR-R)", "\nCliff's delta, NR - R").replace(" (paired)", "\nrank-biserial, paired"),
                     fontsize=8.5)
        ax.set_xlim(-1, 1)
    fig.tight_layout()
    fig.savefig(c.OUT / "forest.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
