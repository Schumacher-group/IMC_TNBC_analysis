#!/usr/bin/env python
"""ROI-level QC for the preprocessing failure Luciana described (18 Dec 2026), and a
sensitivity check of the Fig. S3-X panel C results excluding failing ROIs.

Failure mode: weakly stained, collagen-rich ROIs where contrast adjustment (CLAHE)
amplified background until CD8a and Pan-keratin were near-saturated and no longer
separated CD8 T cells from cancer cells (Leap032_9, Leap034_1; Leap042_6 is her
example of an ROI that processed well).

Per ROI, pre-treatment cohort (593 ROIs), published labels, whole-cell intensities:
  auc_keratin   AUROC of Pan-keratin, cancer cells (4 labels) vs CD8 T cells
  auc_cd8a      AUROC of CD8a, CD8 T cells vs cancer cells
                (both need >= MIN_N cells of each kind, else NaN)
  stroma_keratin, stroma_cd8a   median in fibroblasts + endothelial cells, i.e. the
                level of signal in cells that should be negative (background proxy;
                the uncorrected per-cell table is not on this Mac, see ROI_QC.md)
  keratin_contrast  median Pan-keratin in cancer cells minus that in stroma
  collagen_frac fibre area / ROI area, from the fibre segmentation object table
  flag_noncancer, flag_cd8   stroma 95th percentile flag (aS) fractions
Rules: (1) auc_keratin below the Tukey lower fence (Q1 - 1.5 IQR) of its own distribution
(an outlier rule; excludes nothing, because the distribution is broad, not a few outliers);
(2) auc_keratin < 0.5, i.e. labelled CD8 T cells are brighter for Pan-keratin than labelled
cancer cells in that ROI. 0.5 is chance level, fixed before looking at the results.
Writes output/roi_qc_metrics.csv, output/roi_qc_stats.csv, output/roi_qc.png.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
import statsutil  # noqa: E402
import b7h4_contact as bc  # noqa: E402

MIN_N = 20
NAMED = {"Leap032_9": "bad (Luciana)", "Leap034_1": "bad (Luciana)", "Leap042_6": "good (Luciana)"}
FIBRE = c.ROOT / "results_analysis" / "collagen" / "fiber_segmentation_processed_data" / "fiber_object_table.csv"
NE_PAIRS = {"CD8-MemoryCD4": "NE CD8 T cell : Memory CD4 T cell",
            "CD8-CancerProl": "NE CD8 T cell : Cancer cell Prol",
            "MacHLA-Cancer": "NE Cancer cell : Macrophage + HLA",
            "B7H4-Cancer": "NE B7H4 Cancer cell : Cancer cell"}
BAND = slice(1, 18)   # annuli 10-180 um, as crosspcf.py (EDGES[:-1] in 10..170)


def auroc(pos, neg):
    """P(pos > neg) + 0.5 P(tie), via ranks."""
    if len(pos) < MIN_N or len(neg) < MIN_N:
        return np.nan
    r = rankdata(np.concatenate([pos, neg]))
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def roi_metrics(cells, pre):
    fib = pd.read_csv(FIBRE, usecols=["fov", "area"]).groupby("fov").area.sum()
    rows = []
    for fov, g in cells.groupby("fov", sort=False):
        can = g.label.isin(c.CANCER).to_numpy()
        cd8 = (g.label == "CD8 T cell").to_numpy()
        st = g.label.isin(c.STROMA).to_numpy()
        nc = (~can) & (g.label != c.UNASSIGNED).to_numpy()
        k, a8 = g["Pan-keratin"].to_numpy(), g["CD8a"].to_numpy()
        roi_area = (g.x.max() + 1) * (g.y.max() + 1)
        rows.append(dict(
            fov=fov, n_cells=len(g), n_cancer=int(can.sum()), n_cd8=int(cd8.sum()), n_stroma=int(st.sum()),
            auc_keratin=auroc(k[can], k[cd8]), auc_cd8a=auroc(a8[cd8], a8[can]),
            cancer_keratin=np.median(k[can]) if can.any() else np.nan,
            stroma_keratin=np.median(k[st]) if st.any() else np.nan,
            stroma_cd8a=np.median(a8[st]) if st.any() else np.nan,
            cd8_cd8a=np.median(a8[cd8]) if cd8.any() else np.nan,
            collagen_frac=fib.get(fov, np.nan) / roi_area if fov in fib.index else np.nan,
            flag_noncancer=g.flag_aS.to_numpy()[nc].mean() if nc.any() else np.nan,
            flag_cd8=g.flag_aS.to_numpy()[cd8].mean() if cd8.any() else np.nan))
    m = pd.DataFrame(rows)
    m["keratin_contrast"] = m.cancer_keratin - m.stroma_keratin
    return m.merge(pre[["fov", "patient_id", "response", "stain_batch"]], on="fov")


def pct(m, col, fov):
    v = m[col].dropna()
    x = m.loc[m.fov == fov, col]
    if x.empty or np.isnan(x.iloc[0]):
        return np.nan
    return 100 * (v < x.iloc[0]).mean()


def effect(pat, col):
    r = statsutil.compare_groups(pat, col)
    return r["cliffs_delta"], r["ci_low"], r["ci_high"], r["n_Non-Responder"], r["n_Responder"]


def panel_c(keep, pre, lab, strict):
    """Patient-level Cliff's delta for each panel C row, published labels and rmS,
    on ROIs in `keep` only."""
    out = []
    # cross-PCF
    x = pd.read_csv(c.OUT / "crosspcf_per_roi_sums.csv")
    x = x[(x.target == "Cancer cell") & x.fov.isin(keep)]
    sc = [f"s{k}" for k in range(20)]
    for scen in ("orig", "rmS"):
        p = x[x.scenario == scen].groupby(["patient_id", "response"])[sc + ["n_a"]].sum().reset_index()
        g = p[sc].to_numpy() / p[["n_a"]].to_numpy()
        p["v"] = g[:, BAND].mean(axis=1)
        out.append(("Cross-PCF CD8 T cell to cancer cell", scen, *effect(p, "v")))
    # NE
    ne = pd.read_csv(c.OUT / "ne_per_roi.csv")
    ne = ne[ne.fov.isin(keep)]
    for pair, name in NE_PAIRS.items():
        for scen in ("orig", "rmS"):
            p = ne[(ne.pair == pair) & (ne.scenario == scen)].groupby(["patient_id", "response"]).z.mean()
            out.append((name, scen, *effect(p.reset_index(), "z")))
    # abundance
    sub = lab[lab.fov.isin(keep)]
    for scen, col in (("orig", "lab_orig"), ("rmS", "lab_rmS"), ("tregStrict", "strict")):
        labs = strict[lab.fov.isin(keep).to_numpy()] if col == "strict" else sub[col]
        d = pd.DataFrame({"fov": sub.fov.to_numpy(), "label": np.asarray(labs, dtype=object)}).dropna()
        d = d[d.label != c.UNASSIGNED]
        ct = d.groupby(["fov", "label"]).size().unstack(fill_value=0)
        fr = ct.div(ct.sum(axis=1), axis=0).reset_index().merge(pre[["fov", "patient_id", "response"]], on="fov")
        p = fr.groupby(["patient_id", "response"])[["Regulatory T cell", "CD8 T cell"]].mean().reset_index()
        out.append(("Regulatory T cell abundance", scen, *effect(p, "Regulatory T cell")))
        if scen != "tregStrict":
            out.append(("CD8 T cell abundance", scen, *effect(p, "CD8 T cell")))
    # B7-H4 contrast, NK/CD8, O/E 20 um, NR vs R
    meta = pre[["fov", "patient_id", "response"]]
    for scen in ("orig", "rmS"):
        cl = sub[["fov", "x", "y"]].assign(celltype=sub[f"lab_{scen}"].to_numpy())
        cl = cl[cl.celltype.notna()]
        roi = bc.roi_counts(cl, bc.EFFECTORS["NK/CD8"])
        _, pat = bc.per_patient(roi, meta)
        it = bc.interaction(pat, "d_oe")
        out.append(("NK/CD8 near B7H4+ vs B7H4- tumour (NR vs R)", scen, it["delta"], it["lo"], it["hi"],
                    int((pat.response == "Non-Responder").sum()), int((pat.response == "Responder").sum())))
    return pd.DataFrame(out, columns=["result", "scenario", "delta", "lo", "hi", "n_nr", "n_r"])


def plot(m, rule_cut):
    fig, axes = plt.subplots(1, 3, figsize=(7.5, 2.4))
    for ax, (xc, yc) in zip(axes, (("auc_keratin", "auc_cd8a"), ("auc_keratin", "stroma_keratin"),
                                    ("auc_keratin", "flag_cd8"))):
        ax.scatter(m[xc], m[yc], s=3, c="0.6", lw=0)
        for fov, tag in NAMED.items():
            r = m[m.fov == fov]
            ax.scatter(r[xc], r[yc], s=14, c="#c44e52" if tag.startswith("bad") else "#55a868", zorder=3)
            ax.annotate(fov, (r[xc].iloc[0], r[yc].iloc[0]), fontsize=5, xytext=(2, 2), textcoords="offset points")
        l34 = m[m.fov.str.startswith("Leap034") & ~m.fov.isin(NAMED)]
        ax.scatter(l34[xc], l34[yc], s=10, facecolors="none", edgecolors="#c44e52", zorder=3)
        ax.axvline(rule_cut, color="0.3", lw=0.6, ls="--")
        ax.set_xlabel(xc, fontsize=6.5)
        ax.set_ylabel(yc, fontsize=6.5)
        ax.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(c.OUT / "roi_qc.png", dpi=200)


def main():
    pre = c.pre_cohort("primary")
    cells = c.load_cells(["fov", "label", "x", "y", "Pan-keratin", "E-Cadherin", "CD8a", "CD3", "CD4",
                          "B7-H4", "CD20"])
    c.add_flags(cells)
    pcells = cells[cells.fov.isin(pre.fov)].reset_index(drop=True)
    m = roi_metrics(pcells, pre)

    v = m.auc_keratin.dropna()
    q1, q3 = v.quantile([0.25, 0.75])
    cut = q1 - 1.5 * (q3 - q1)
    m["qc_fail_fence"] = m.auc_keratin < cut
    m["qc_fail"] = m.auc_keratin < 0.5
    m.sort_values("auc_keratin").to_csv(c.OUT / "roi_qc_metrics.csv", index=False)

    print("ROIs below fence:", int(m.qc_fail_fence.sum()))
    print("auc_keratin deciles:", v.quantile(np.arange(0.1, 1, 0.1)).round(2).tolist())
    print("auc_keratin < 0.5 by batch (fraction of batch ROIs):",
          m.groupby("stain_batch").qc_fail.agg(["sum", "size", "mean"]).round(2).to_dict("index"))
    print("auc_keratin < 0.5 by response:", m.groupby("response").qc_fail.agg(["sum", "size"]).to_dict("index"))
    pf = m.groupby("patient_id").qc_fail.mean()
    print("patients with >=1 failing ROI:", int((pf > 0).sum()), "; all ROIs failing:", int((pf == 1).sum()))
    print(f"auc_keratin: n={len(v)} (NaN {m.auc_keratin.isna().sum()}), median {v.median():.3f}, "
          f"Q1 {q1:.3f}, Q3 {q3:.3f}, fence {cut:.3f}")
    print("auc_cd8a median", round(m.auc_cd8a.median(), 3))
    cols = ["auc_keratin", "auc_cd8a", "stroma_keratin", "stroma_cd8a", "keratin_contrast", "collagen_frac",
            "flag_noncancer", "flag_cd8", "n_cells"]
    named = [f for f in m.fov if f in NAMED or f.startswith("Leap034")]
    tab = []
    for f in sorted(named):
        r = m[m.fov == f].iloc[0]
        tab.append({"fov": f, "batch": r.stain_batch, "fail": r.qc_fail,
                    **{k: f"{r[k]:.3f} (p{pct(m, k, f):.0f})" for k in cols}})
    print(pd.DataFrame(tab).to_string(index=False))
    rho = {k: spearmanr(m.auc_keratin, m[k], nan_policy="omit")[0] for k in cols[1:]}
    print("Spearman with auc_keratin:", {k: round(x, 2) for k, x in rho.items()})
    fail = m[m.qc_fail]
    print(f"fail: {len(fail)} ROIs, {fail.patient_id.nunique()} patients; by batch",
          fail.stain_batch.value_counts().sort_index().to_dict(), "; by response",
          fail.groupby("response").fov.size().to_dict())
    print(fail[["fov", "stain_batch", "response", "auc_keratin", "auc_cd8a", "n_cancer", "n_cd8"]]
          .round(3).to_string(index=False))
    keep = set(m.fov[~m.qc_fail])
    left = pre[pre.fov.isin(keep)].groupby("patient_id").response.first()
    gone = sorted(set(pre.patient_id) - set(left.index))
    print("patients dropped entirely:", gone, pre[pre.patient_id.isin(gone)].groupby("patient_id").response.first().to_dict())
    plot(m, 0.5)

    lab = c.build_scenario_labels()
    lab = lab[lab.fov.isin(pre.fov)].reset_index(drop=True)
    assert (pcells.fov.to_numpy() == lab.fov.to_numpy()).all()
    strict = pcells.label.to_numpy().astype(object)
    strict[pcells.flag_b.to_numpy()] = None
    allc = panel_c(set(pre.fov), pre, lab, strict).assign(rois="all")
    qc = panel_c(keep, pre, lab, strict).assign(rois="QC pass (AUROC >= 0.5)")
    st = pd.concat([allc, qc])
    st.to_csv(c.OUT / "roi_qc_stats.csv", index=False)
    st["txt"] = st.apply(lambda r: f"{r.delta:+.2f} ({r.lo:+.2f}, {r.hi:+.2f})", axis=1)
    print(st.pivot_table(index="result", columns=["scenario", "rois"], values="txt", aggfunc="first").to_string())
    print(st.groupby("rois")[["n_nr", "n_r"]].max())


if __name__ == "__main__":
    main()
