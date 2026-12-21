#!/usr/bin/env python
"""Fig. S3-X: sensitivity of label-dependent results to cell type annotation errors.

A  fraction of cells flagged for epithelial signal per label (stroma 95th percentile threshold)
B  flagged fraction of immune-labelled cells vs distance to the nearest cancer cell
C  patient-level Cliff's delta (NR - R), published labels vs flagged cells removed
D  flagged fraction of non-cancer cells per staining batch

Pre-treatment cohort (593 ROIs, 62 patients) for A-C; D uses all 808 revision ROIs
so that every batch is shown. Reads the per-cell parquet in data/ (local only) and
the aggregate CSVs in output/ written by crosspcf.py, ne.py, abundance.py, b7h4.py.
Writes output/fig_s3x.pdf and output/fig_s3x.png (300 dpi).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree

import common as c

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5,
                     "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "legend.fontsize": 6.5, "axes.linewidth": 0.6, "pdf.fonttype": 42})

THR = [("flag_aS", "Stroma 95th percentile")]
COL = {"orig": "0.15", "rmS": "#4c72b0", "rm40": "#dd8452", "rm30": "#c44e52", "tregStrict": "#55a868",
       "flag_aS": "#4c72b0", "flag_a40": "#dd8452", "flag_a30": "#c44e52"}
GROUPS = [  # display name (Fig. 3B), labels pooled
    ("CD8 T cell", ["CD8 T cell"]),
    ("Memory CD8 T cell", ["Memory CD8 T cell"]),
    ("NK/CD8", ["NK/CD8"]),
    ("Antigen presenting cell", ["Antigen presenting cell"]),
    ("Memory CD4 T cell", ["Memory CD4 T cell"]),
    ("Regulatory T cell", ["Regulatory T cell"]),
    ("Monocytes (NonCl, Cl, Int)", ["Monocyte", "Cl Monocyte", "Int Monocyte"]),
    ("Macrophages (M1, M2, + HLA)", ["Macrophage", "Macrophage M2", "Macrophage + HLA"]),
    ("Fibroblast (reference)", ["Fibroblast"]),
    ("Endothelial cell (reference)", ["Endothelial cell"]),
]
IMMUNE = [l for _, ls in GROUPS[:8] for l in ls] + ["B cell + HLA", "Neutrophil"]
DBINS = [0, 10, 20, 30, 50, 100, np.inf]
DLAB = ["0-10", "10-20", "20-30", "30-50", "50-100", ">100"]


def letter(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")


def panel_a(ax, pre):
    rows = [(name, pre[pre.label.isin(ls)]) for name, ls in GROUPS]
    y = np.arange(len(rows))[::-1]
    v = [g["flag_aS"].mean() for _, g in rows]
    ax.barh(y, v, 0.65, color=COL["flag_aS"], edgecolor="none")
    for yy, vv in zip(y, v):
        ax.text(vv + 0.01, yy, f"{vv:.0%}", va="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, 0.7)
    ax.set_xlabel("Fraction of cells flagged\n(Pan-keratin or E-cadherin above stromal 95th percentile)")
    ax.axhline(1.5, color="0.6", lw=0.5, ls=":")


def panel_b(ax, pre):
    recs = []
    for fov, g in pre.groupby("fov", sort=False):
        can = g[g.label.isin(c.CANCER)]
        imm = g[g.label.isin(IMMUNE)]
        if len(can) == 0 or len(imm) == 0:
            continue
        d, _ = cKDTree(can[["x", "y"]].to_numpy()).query(imm[["x", "y"]].to_numpy(), k=1)
        recs.append(pd.DataFrame({"d": d, **{f: imm[f].to_numpy() for f, _ in THR},
                                  "cd8": (imm.label == "CD8 T cell").to_numpy()}))
    r = pd.concat(recs, ignore_index=True)
    r["bin"] = pd.cut(r.d, DBINS, right=False, labels=DLAB)
    x = np.arange(len(DLAB))
    m = r.groupby("bin", observed=False)["flag_aS"].mean()
    ax.plot(x, m.to_numpy(), "-o", color=COL["flag_aS"], ms=3, lw=1.2)
    m8 = r[r.cd8].groupby("bin", observed=False)["flag_aS"].mean()
    ax.plot(x, m8.to_numpy(), "--s", color=COL["flag_aS"], ms=2.6, lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(DLAB)
    ax.set_xlabel("Distance to nearest cancer cell (µm)")
    ax.set_ylabel("Fraction of cells flagged")
    ax.set_ylim(0, 0.35)
    h = [Line2D([], [], color=COL["flag_aS"], lw=1.2, marker="o", ms=3, label="All immune labels"),
         Line2D([], [], color=COL["flag_aS"], lw=1.0, ls="--", marker="s", ms=2.6, label="CD8 T cell")]
    leg = ax.legend(handles=h, frameon=False, loc="upper right")
    ax.add_artist(leg)
    return r


def forest_rows():
    x = pd.read_csv(c.OUT / "crosspcf_stats.csv")
    x = x[(x.cohort == 593) & (x.target == "Cancer cell")]
    ne = pd.read_csv(c.OUT / "ne_stats.csv")
    ab = pd.read_csv(c.OUT / "abundance_stats.csv")
    b7 = pd.read_csv(c.OUT / "b7h4_stats.csv")
    b7 = b7[(b7.effector == "NK/CD8") & (b7.statistic == "O/E 20 um")].rename(
        columns={"interaction_delta": "cliffs_delta", "int_lo": "ci_low", "int_hi": "ci_high"})
    spec = [
        ("CD8 T cell to cancer cell (cross-PCF)\n(mean g(r), 10-180 µm)", x),
        ("NE CD8 T cell : Memory CD4 T cell (Fig. 4A)", ne[ne.pair == "CD8-MemoryCD4"]),
        ("NE CD8 T cell : Cancer cell Prol (Fig. 4A)", ne[ne.pair == "CD8-CancerProl"]),
        ("NE Cancer cell : Macrophage + HLA (Fig. 4A)", ne[ne.pair == "MacHLA-Cancer"]),
        ("NE B7H4 Cancer cell : Cancer cell (Fig. 4A)", ne[ne.pair == "B7H4-Cancer"]),
        ("Regulatory T cell abundance (Fig. S4-1)", ab[ab.cell_type == "Regulatory T cell"]),
        ("CD8 T cell abundance (Fig. S4-1)", ab[ab.cell_type == "CD8 T cell"]),
        ("NK/CD8 near B7H4+ vs B7H4- tumour\n(O/E at 20 µm; NR vs R)", b7),
    ]
    return spec


def panel_c(ax):
    spec = forest_rows()
    variants = ["orig", "rmS", "tregStrict"]
    off = {"orig": 0.15, "rmS": -0.15, "tregStrict": -0.45}
    ys, labels = [], []
    y0 = 0.0
    for name, d in spec:
        d = d.set_index("scenario")
        have = [v for v in variants if v in d.index and (v != "tregStrict" or "Regulatory" in name)]
        for v in have:
            r = d.loc[v]
            yy = y0 + off[v]
            ax.hlines(yy, r.ci_low, r.ci_high, color=COL[v], lw=1.1)
            ax.plot(r.cliffs_delta, yy, "o", color=COL[v], ms=3.2, zorder=3)
        ys.append(y0)
        labels.append(name)
        y0 -= 1.15 if "tregStrict" in have else 0.85
    ax.axvline(0, color="#d62728", lw=0.8, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_xlim(-1, 1)
    ax.set_ylim(y0 + 0.3, 0.5)
    ax.set_xlabel("Cliff's δ (non-responder − responder), patient-level bootstrap 95% CI")
    ax.text(0.02, 1.01, "← higher in responders", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5)
    ax.text(0.98, 1.01, "higher in non-responders →", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=6.5)
    for yy in ys[1:]:
        ax.axhline(yy + 0.42, color="0.85", lw=0.4)


def panel_d(ax, allc):
    nc = allc[~allc.label.isin(c.CANCER + [c.UNASSIGNED])]
    g = nc.groupby("stain_batch")
    npat = allc.groupby("stain_batch").patient_id.nunique()
    b = sorted(g.groups)
    x = np.arange(len(b))
    ax.bar(x, g["flag_aS"].mean().reindex(b).to_numpy(), 0.6, color=COL["flag_aS"])
    ax.set_xticks(x)
    ax.set_xticklabels([f"{int(s)}\n{npat[s]}" for s in b])
    ax.set_xlabel("Staining batch (number of patients below)")
    ax.set_ylabel("Fraction of non-cancer\ncells flagged")
    ax.set_ylim(0, 0.25)


def main():
    df = c.load_cells(["fov", "label", "x", "y", "Pan-keratin", "E-Cadherin", "B7-H4", "CD3", "CD4", "CD20"])
    c.add_flags(df)
    rt = c.roi_table()
    df = df.merge(rt[["fov", "patient_id", "stain_batch"]], on="fov")
    pre = df[df.fov.isin(c.pre_cohort().fov)]

    fig = plt.figure(figsize=(7.5, 8.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.45, 0.62], width_ratios=[1.0, 1.0],
                          hspace=0.55, wspace=0.55, left=0.31, right=0.98, top=0.97, bottom=0.06)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])
    ax_d = fig.add_subplot(gs[2, 0])
    panel_a(ax_a, pre)
    r = panel_b(ax_b, pre)
    panel_c(ax_c)
    panel_d(ax_d, df)
    ax_l = fig.add_subplot(gs[2, 1])
    ax_l.axis("off")
    h2 = [Line2D([], [], color=COL[v], marker="o", ms=3.2, lw=1.1, label=l) for v, l in
          (("orig", "Published labels"), ("rmS", "Flagged cells removed"),
           ("tregStrict", "Regulatory T cell restricted to CD3+ CD4+,\nB7-H4 \u2264 0.70 (published labels)"))]
    ax_l.legend(handles=h2, frameon=False, loc="upper left", bbox_to_anchor=(-0.25, 1.0),
                title="Labels used (C)", title_fontsize=7, alignment="left")
    for ax, s in ((ax_a, "A"), (ax_b, "B"), (ax_c, "C"), (ax_d, "D")):
        letter(ax, s, x={ax_a: -0.75, ax_b: -0.25, ax_c: -0.36, ax_d: -0.32}[ax])
    for ax in (ax_a, ax_b, ax_c, ax_d):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.savefig(c.OUT / "fig_s3x.pdf")
    fig.savefig(c.OUT / "fig_s3x.png", dpi=300)
    # numbers quoted in the legend
    b_imm = r.groupby(pd.cut(r.d, DBINS, right=False, labels=DLAB), observed=False)["flag_aS"].mean()
    print("immune flag_aS by distance:", b_imm.round(3).to_dict())
    print("n pre immune cells:", len(r))


if __name__ == "__main__":
    main()
