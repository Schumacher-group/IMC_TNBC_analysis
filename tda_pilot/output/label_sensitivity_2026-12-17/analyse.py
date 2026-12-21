#!/usr/bin/env python
"""Field-effect statistics for every label variant; tidy CSVs for the summary.

Exclusion score, B7-H4+ fraction, covariates and per-patient aggregation follow
tda_pilot/day2_b7h4_roi_level.py exactly (its partial_spearman is imported):
  exclusion = (rd(ker1-avg_length) - rd(ker1-num_bars)) / sqrt(2), rd = (obs - null mean)/null mean
  b7h4_frac = n("B7H4 Cancer cell") / (n("B7H4 Cancer cell") + n("Cancer cell")), Prol included
  covariates = log(n_CD8+1), log(n_B7H4-neg+1), log density, log hull area  [+ CD8:tumour ratio]
Variant-specific: n_CD8 (and so the CD8:tumour ratio) is the variant's own CD8 count.
Fixed across variants: tumour counts, B7-H4+ fraction (cleaning never touches cancer cells,
asserted in run_variants.py) and tissue geometry (output/roi_geometry.csv).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

W = Path(__file__).resolve().parent
TDA = W.parents[1]
sys.path.insert(0, str(TDA))
import day2_b7h4_roi_level as r  # noqa: E402

RES = W / "results"
OUT = W / "tables"
OUT.mkdir(exist_ok=True)
N_RAND = 20


def base_table():
    counts = pd.read_csv(RES / "variant_counts.csv")
    meta = pd.read_csv(TDA / "per_roi_counts.csv").rename(
        columns={"fov": "roi_id", "Patient_ID": "pid", "Response": "resp"})[["roi_id", "pid", "resp"]]
    geom = pd.read_csv(TDA / "output" / "roi_geometry.csv")[["roi_id", "density", "hull_area"]]
    rows = []
    for fov in counts.roi_id:
        c = pd.read_csv(W / "inputs" / "rois" / f"{fov}.csv", usecols=["celltype"]).celltype
        rows.append({"roi_id": fov, "n_b7h4": int((c == "B7H4 Cancer cell").sum()),
                     "n_cancer_neg": int((c == "Cancer cell").sum())})
    b = pd.DataFrame(rows).merge(meta, on="roi_id").merge(geom, on="roi_id")
    b["b7h4_frac"] = b.n_b7h4 / (b.n_b7h4 + b.n_cancer_neg)
    return b.merge(counts, on="roi_id")


def load_tag(tag):
    cached = pd.read_parquet(TDA / "output" / "perm_null_CD8_primary_other_only.parquet")
    if tag == "orig_B99":
        return cached
    d = pd.read_parquet(RES / f"perm_null_{tag}.parquet")
    if tag.endswith("_B99"):  # ROIs whose CD8 set is unchanged keep the published values
        v = tag.split("_")[0]
        counts = pd.read_csv(RES / "variant_counts.csv")
        same = set(counts.roi_id[~counts[f"changed_{v}"]])
        d = pd.concat([d, cached[cached.roi_id.isin(same)]], ignore_index=True)
    return d


def scores(tag, base):
    d = load_tag(tag)
    d = d[d.status == "ok"].copy()
    for s in ("ker1-avg_length", "ker1-num_bars"):
        m = d[f"{s}__null_mean"]
        d[f"rd_{s}"] = np.where(m != 0, (d[f"{s}__obs"] - m) / m, np.nan)
    d["exclusion"] = (d["rd_ker1-avg_length"] - d["rd_ker1-num_bars"]) / np.sqrt(2)
    d = d.dropna(subset=["exclusion"])
    d = d.merge(base, on="roi_id", suffixes=("", "_base"))
    assert (d.n_tumour == d.n_tumour_base).all(), tag
    d = d.rename(columns={"n_other": "n_cd8"})
    assert (d.n_tumour == d.n_b7h4 + d.n_cancer_neg).all(), tag
    d["cd8_ratio"] = d.n_cd8 / d.n_tumour
    d["tag"] = tag
    return d


def stats(d):
    cov = [np.log(d.n_cd8 + 1), np.log(d.n_cancer_neg + 1), np.log(d.density), np.log(d.hull_area)]
    out = {"n_roi": len(d), "n_patient": d.pid.nunique()}
    out["roi_raw_rho"], out["roi_raw_p"] = spearmanr(d.b7h4_frac, d.exclusion)
    out["roi_partial_rho"], out["roi_partial_p"] = r.partial_spearman(d.b7h4_frac, d.exclusion, cov)
    out["roi_partial_ratio_rho"], out["roi_partial_ratio_p"] = r.partial_spearman(
        d.b7h4_frac, d.exclusion, cov + [d.cd8_ratio])
    for agg in ("median", "mean"):
        pat = d.groupby(["pid", "resp"], as_index=False)[["b7h4_frac", "exclusion"]].agg(agg)
        out[f"pat_{agg}_rho"], out[f"pat_{agg}_p"] = spearmanr(pat.b7h4_frac, pat.exclusion)
        for g, lab in (("Responder", "R"), ("Non-Responder", "NR")):
            q = pat[pat.resp == g]
            out[f"pat_{agg}_{lab}_rho"], out[f"pat_{agg}_{lab}_p"] = spearmanr(q.b7h4_frac, q.exclusion)
            out[f"pat_{agg}_{lab}_n"] = len(q)
    return {k: float(v) if not isinstance(v, int) else v for k, v in out.items()}


def main():
    base = base_table()
    tags = ["orig_B99", "rmS_B99", "rm40_B99", "orig_B19", "rmS_B19"] + \
           [f"rand{k:02d}_B19" for k in range(N_RAND)]
    have = [t for t in tags if t == "orig_B99" or (RES / f"perm_null_{t}.parquet").exists()]
    rois, pats, rows = [], [], []
    for t in have:
        d = scores(t, base)
        s = {"tag": t, "complete": len(load_tag(t)) == len(base)}
        s["cd8_removed_frac"] = 1 - d.n_cd8.sum() / d.n_cd8_orig.sum()
        s.update(stats(d))
        rows.append(s)
        rois.append(d[["tag", "roi_id", "pid", "resp", "n_cd8_orig", "n_cd8", "n_tumour", "n_b7h4",
                       "n_cancer_neg", "b7h4_frac", "cd8_ratio", "rd_ker1-avg_length",
                       "rd_ker1-num_bars", "exclusion"]])
        p = d.groupby(["pid", "resp"]).agg(n_roi=("roi_id", "size"),
                                           b7h4_frac_median=("b7h4_frac", "median"),
                                           b7h4_frac_mean=("b7h4_frac", "mean"),
                                           exclusion_median=("exclusion", "median"),
                                           exclusion_mean=("exclusion", "mean")).reset_index()
        p.insert(0, "tag", t)
        pats.append(p)
    st = pd.DataFrame(rows)
    pd.concat(rois).to_csv(OUT / "per_roi.csv", index=False)
    pd.concat(pats).to_csv(OUT / "per_patient.csv", index=False)
    st.to_csv(OUT / "variant_stats.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
    show = ["tag", "complete", "n_roi", "n_patient", "cd8_removed_frac", "pat_median_rho", "pat_median_p",
            "pat_mean_rho", "pat_mean_p", "roi_partial_rho", "roi_partial_ratio_rho", "roi_partial_ratio_p"]
    print(st[show].round(4).to_string(index=False))
    print(st[["tag"] + [c for c in st.columns if "_R_" in c or "_NR_" in c]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
