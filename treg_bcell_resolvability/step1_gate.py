#!/usr/bin/env python
"""Step 1 (gate): can the final Pixie annotation resolve Regulatory T cells and B cells?

Cell types tested (final annotation, updated_cell_table_Ki67.csv):
  - "Regulatory T cell"  -- Table S1: FOXP3 > 0.96 split off "Memory CD4 T cell" and off
                            "B7-H4 cancer cell".
  - "B cell + HLA"       -- Table S1: CD20 > 0.98 split off "CD8 T cell" and off
                            "Antigen presenting cell". (The plain "B cell" Pixie cluster is
                            relabelled "Unassigned" in the manuscript and is NOT tested.)

The per-cell pre-refinement label is not stored anywhere, so each threshold's parent pool is
reconstructed from final labels as (final parent cells) U (final child cells). Two pools per
marker: the one named in the request, and the full Table S1 pool.

Intensities are the whole-cell columns of the cell table (the scale on which Table S1
reproduces the labels exactly -- checked in this script).

Cohort: revision cohort, 808 ROIs (tda_pilot/cohort.py), i.e. patient 57 (LEAP149/LEAP150)
and the five duplicate/broken ROIs removed. LEAP084A ROIs aliased to LEAP084 as in
tda_pilot/roi_counts.py.

Inputs : data/cells.parquet (from extract_cells.py)
Outputs: output/step1_*.csv, output/step1_results.md (figure: step1_figure.py)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.special import logit
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import KFold

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "tda_pilot"))
import cohort  # noqa: E402

OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
META = ROOT / "CellTable_CleanCohort" / "CleanCohort_Metadata.csv"
SEED = 20261215
LEAP_ID_ALIASES = {"LEAP084A": "LEAP084"}

TREG, BHLA = "Regulatory T cell", "B cell + HLA"
TESTS = {
    TREG: dict(
        marker="FOXP3", t=0.96,
        pools={
            "requested: Memory CD4 T cell + Treg": ["Memory CD4 T cell", TREG],
            "Table S1: + B7H4 Cancer cell (+Prol)": ["Memory CD4 T cell", "B7H4 Cancer cell",
                                                      "B7H4 Cancer cell Prol", TREG],
        },
        compare=["Memory CD4 T cell", "B7H4 Cancer cell", "CD8 T cell"],
    ),
    BHLA: dict(
        marker="CD20", t=0.98,
        pools={
            "requested = Table S1: CD8 T cell + APC + B cell+HLA":
                ["CD8 T cell", "Antigen presenting cell", BHLA],
        },
        compare=["CD8 T cell", "Antigen presenting cell", "B cell"],
    ),
}
# Non-lymphoid reference: cells that should not express FOXP3 / CD20.
REFERENCE = ["Cancer cell", "Fibroblast", "Endothelial cell"]

lines: list[str] = []


def say(s: str = "") -> None:
    print(s)
    lines.append(s)


def md_table(df: pd.DataFrame, floatfmt: str = "{:.3g}") -> str:
    def f(v):
        if isinstance(v, (float, np.floating)):
            return floatfmt.format(v)
        return str(v)
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(f(r[c]) for c in cols) + " |")
    return "\n".join(out)


# --------------------------------------------------------------------------- load
df = pd.read_parquet(HERE / "data" / "cells.parquet")
df["fov"] = df["fov"].astype(str)
df["cell_meta_cluster"] = df["cell_meta_cluster"].astype(str)
df = df[df["fov"].apply(cohort.is_cohort_member)].copy()
df["LEAP_ID"] = df["fov"].str.split("_").str[0].str.upper().replace(LEAP_ID_ALIASES)
meta = pd.read_csv(META)
meta["LEAP_ID"] = meta["LEAP_ID"].str.upper()
meta = meta.rename(columns={"Sample_Type_(pre/post treatment)": "timepoint"})
df = df.merge(meta[["LEAP_ID", "Patient_ID", "Response", "timepoint", "Stain_Batch"]],
              on="LEAP_ID", how="left")
assert df["Patient_ID"].notna().all(), "unlabelled cells after alias"
say(f"Cohort: {df.fov.nunique()} ROIs, {df.Patient_ID.nunique()} patients, {len(df):,} cells "
    f"(all cells, no cell-level filter)")
say(f"Timepoints (ROIs): {df.drop_duplicates('fov').timepoint.value_counts().to_dict()}")

# ------------------------------------------------- 0. does Table S1 reproduce labels?
say("\n## 0. Label reproduction check (whole-cell intensities)")
for ct, spec in TESTS.items():
    m, t = spec["marker"], spec["t"]
    child = df.loc[df.cell_meta_cluster == ct, m]
    pool_all = spec["pools"][list(spec["pools"])[-1]]
    parents = [p for p in pool_all if p != ct]
    par = df.loc[df.cell_meta_cluster.isin(parents), m]
    say(f"- {ct}: min {m} in child = {child.min():.4f} (n={len(child):,}); "
        f"max {m} in parents {parents} = {par.max():.4f} (n={len(par):,}); "
        f"child cells < t: {(child < t).sum()}, parent cells > t: {(par > t).sum()}")

# ------------------------------------------------------------------- 1. counts
say("\n## 1. Cell counts")
roi = df.groupby(["fov", "cell_meta_cluster"]).size().unstack(fill_value=0)
roi_meta = df.drop_duplicates("fov").set_index("fov")[["Patient_ID", "Response", "timepoint",
                                                        "Stain_Batch"]]
roi = roi.join(roi_meta)
celltype_cols = [c for c in roi.columns if c not in roi_meta.columns]
roi["total"] = roi[celltype_cols].sum(axis=1)
roi.reset_index().to_csv(OUT / "step1_per_roi_counts.csv", index=False)

rows = []
for ct in (TREG, BHLA):
    for label, sub in [("all 808 ROIs", roi), ("pre-treatment ROIs", roi[roi.timepoint == "pre"]),
                       ("pre, Responder", roi[(roi.timepoint == "pre") & (roi.Response == "Responder")]),
                       ("pre, Non-Responder", roi[(roi.timepoint == "pre") & (roi.Response == "Non-Responder")]),
                       ("post-treatment ROIs", roi[roi.timepoint != "pre"])]:
        c = sub[ct]
        pat = sub.groupby("Patient_ID")[[ct, "total"]].sum()
        frac = c / sub["total"]
        rows.append({
            "cell type": ct, "ROI set": label, "ROIs": len(sub), "patients": len(pat),
            "cells": int(c.sum()), "% of all cells": 100 * c.sum() / sub["total"].sum(),
            "per-ROI median": c.median(), "per-ROI IQR": f"{c.quantile(.25):.0f}-{c.quantile(.75):.0f}",
            "per-ROI max": int(c.max()),
            "ROIs with 0": int((c == 0).sum()), "ROIs with <10": int((c < 10).sum()),
            "patients with 0": int((pat[ct] == 0).sum()),
            "per-ROI median % of cells": 100 * frac.median(),
        })
counts = pd.DataFrame(rows)
counts.to_csv(OUT / "step1_counts.csv", index=False)
say(md_table(counts))

# ------------------------------------- 2/3/4. distributions, mixtures, sensitivity
def q(x):
    return np.quantile(x, [0.05, 0.25, 0.5, 0.75, 0.95])


def fit_gmm(x: np.ndarray, k: int) -> GaussianMixture:
    return GaussianMixture(k, n_init=3, random_state=SEED, reg_covar=1e-6).fit(x.reshape(-1, 1))


def cv_gain(x: np.ndarray) -> float:
    """5-fold held-out mean log-likelihood per cell, 2-comp minus 1-comp."""
    gains = []
    for tr, te in KFold(5, shuffle=True, random_state=SEED).split(x):
        g1 = fit_gmm(x[tr], 1).score(x[te].reshape(-1, 1))
        g2 = fit_gmm(x[tr], 2).score(x[te].reshape(-1, 1))
        gains.append(g2 - g1)
    return float(np.mean(gains))


def n_modes(g: GaussianMixture, lo: float, hi: float) -> int:
    grid = np.linspace(lo, hi, 4001).reshape(-1, 1)
    d = np.exp(g.score_samples(grid))
    return int(np.sum((d[1:-1] > d[:-2]) & (d[1:-1] > d[2:])))


def gmm_report(x: np.ndarray, t: float, scale: str) -> dict:
    eps = 1e-4
    xt = logit(np.clip(x, eps, 1 - eps)) if scale == "logit" else x
    tt = float(logit(t)) if scale == "logit" else t
    g1, g2 = fit_gmm(xt, 1), fit_gmm(xt, 2)
    n = len(xt)
    bic1, bic2 = g1.bic(xt.reshape(-1, 1)), g2.bic(xt.reshape(-1, 1))
    hi = int(np.argmax(g2.means_.ravel()))
    post = g2.predict_proba(xt.reshape(-1, 1))[:, hi]
    grid = np.linspace(xt.min(), xt.max(), 20001)
    pg = g2.predict_proba(grid.reshape(-1, 1))[:, hi]
    cross = grid[np.argmax(pg >= 0.5)] if (pg >= 0.5).any() else np.nan
    above = xt > tt
    mu, sd, w = g2.means_.ravel(), np.sqrt(g2.covariances_.ravel()), g2.weights_
    lo_i = 1 - hi
    ashman_d = abs(mu[hi] - mu[lo_i]) * np.sqrt(2) / np.sqrt(sd[hi] ** 2 + sd[lo_i] ** 2)
    return {
        "scale": scale, "n": n,
        "BIC(1)": bic1, "BIC(2)": bic2, "dBIC = BIC1-BIC2": bic1 - bic2,
        "dBIC per 1000 cells": 1000 * (bic1 - bic2) / n,
        "CV held-out logL gain/cell": cv_gain(xt),
        "comp means (lo, hi)": f"{mu[lo_i]:.3f}, {mu[hi]:.3f}",
        "comp sd (lo, hi)": f"{sd[lo_i]:.3f}, {sd[hi]:.3f}",
        "high-comp weight": w[hi],
        "Ashman D": ashman_d,
        "modes in fitted density": n_modes(g2, xt.min(), xt.max()),
        "P(high | x = t)": float(g2.predict_proba(np.array([[tt]]))[0, hi]),
        "GMM 50% boundary (orig. scale)": (1 / (1 + np.exp(-cross)) if scale == "logit" else cross),
        "mean P(high) above t": float(post[above].mean()) if above.any() else np.nan,
        "mean P(high) below t": float(post[~above].mean()),
        "% above t with P(high)>0.5": 100 * float((post[above] > 0.5).mean()) if above.any() else np.nan,
        "observed % above t": 100 * above.mean(),
    }


dist_rows, gmm_rows, sens_rows, tail_rows = [], [], [], []
ref_mask = df.cell_meta_cluster.isin(REFERENCE)
for ct, spec in TESTS.items():
    m, t = spec["marker"], spec["t"]
    say(f"\n## {ct}: {m} (threshold {t})")
    for grp in [ct] + spec["compare"] + ["REFERENCE " + "/".join(REFERENCE)]:
        x = df.loc[ref_mask if grp.startswith("REFERENCE") else df.cell_meta_cluster == grp, m].to_numpy()
        qs = q(x)
        dist_rows.append({"marker": m, "group": grp, "n": len(x),
                          "p05": qs[0], "p25": qs[1], "median": qs[2], "p75": qs[3], "p95": qs[4],
                          f"% > t": 100 * (x > t).mean()})
    for pool_name, members in spec["pools"].items():
        x = df.loc[df.cell_meta_cluster.isin(members), m].to_numpy().astype(float)
        for scale in ("raw", "logit"):
            r = gmm_report(x, t, scale)
            r.update({"cell type": ct, "marker": m, "pool": pool_name})
            gmm_rows.append(r)
            say(f"  GMM [{pool_name}, {scale}]: dBIC={r['dBIC = BIC1-BIC2']:.0f}, "
                f"modes={r['modes in fitted density']}, P(high|t)={r['P(high | x = t)']:.3f}, "
                f"boundary={r['GMM 50% boundary (orig. scale)']:.3f}")
        # upper-tail histogram: is there an antimode below t?
        edges = np.round(np.arange(0.80, 1.0001, 0.01), 2)
        h, _ = np.histogram(x, bins=edges)
        for lo, c in zip(edges[:-1], h):
            tail_rows.append({"marker": m, "pool": pool_name, "bin_lo": lo, "cells": int(c),
                              "density_rel_to_0.80_bin": c / h[0]})
        # threshold sensitivity
        base = int((x > t).sum())
        sub = df.loc[df.cell_meta_cluster.isin(members), ["fov", m]]
        for d in (-0.05, -0.02, 0.0, 0.02, 0.05):
            tt = round(t + d, 2)
            sel = sub[m] > tt
            per_roi = sel.groupby(sub["fov"]).sum().reindex(roi.index, fill_value=0)
            sens_rows.append({"cell type": ct, "pool": pool_name, "threshold": tt, "delta": d,
                              "cells > t": int(sel.sum()),
                              "proportional change vs chosen t": (sel.sum() - base) / base,
                              "ROIs with 0": int((per_roi == 0).sum()),
                              "pre-ROIs with 0": int((per_roi[roi.timepoint == "pre"] == 0).sum())})

pd.DataFrame(dist_rows).to_csv(OUT / "step1_intensity_quantiles.csv", index=False)
gmm = pd.DataFrame(gmm_rows)
gmm.to_csv(OUT / "step1_gmm.csv", index=False)
pd.DataFrame(tail_rows).to_csv(OUT / "step1_upper_tail_histogram.csv", index=False)
sens = pd.DataFrame(sens_rows)
sens.to_csv(OUT / "step1_threshold_sensitivity.csv", index=False)
say("\n### Intensity quantiles\n" + md_table(pd.DataFrame(dist_rows)))
say("\n### Mixture fits\n" + md_table(gmm[["cell type", "pool", "scale", "n", "dBIC = BIC1-BIC2",
                                           "dBIC per 1000 cells", "CV held-out logL gain/cell",
                                           "comp means (lo, hi)", "comp sd (lo, hi)",
                                           "high-comp weight", "Ashman D", "modes in fitted density",
                                           "P(high | x = t)", "GMM 50% boundary (orig. scale)",
                                           "mean P(high) above t", "mean P(high) below t",
                                           "% above t with P(high)>0.5", "observed % above t"]]))
say("\n### Threshold sensitivity\n" + md_table(sens))

# ------------------------------------------------ per-ROI rank-like behaviour check
say("\n## Per-ROI share of cells above threshold, all cell types (rank-normalisation check)")
for ct, spec in TESTS.items():
    m, t = spec["marker"], spec["t"]
    r_all = (df[m] > t).groupby(df.fov).mean()
    r_ref = (df.loc[ref_mask, m] > t).groupby(df.loc[ref_mask, "fov"]).mean()
    say(f"- {m} > {t}: all cells median {100*r_all.median():.2f}% (IQR {100*r_all.quantile(.25):.2f}-"
        f"{100*r_all.quantile(.75):.2f}%), ROIs with 0: {(r_all == 0).sum()}; reference cells "
        f"median {100*r_ref.median():.2f}% (IQR {100*r_ref.quantile(.25):.2f}-{100*r_ref.quantile(.75):.2f}%)")

# ------------------------------------------------------------- 5. specificity
say("\n## 5. Specificity")
LYMPH_REF = ["Cancer cell", "Fibroblast"]           # should be negative for immune markers
EPI_REF = ["CD8 T cell", "Memory CD4 T cell"]       # should be negative for epithelial markers
spec_markers = {
    TREG: (["CD3", "CD4", "CD45", "CD45RO", "CD8a"], ["Pan-keratin", "E-Cadherin", "B7-H4"],
           [TREG, "Memory CD4 T cell", "CD8 T cell", "Cancer cell"]),
    BHLA: (["CD45", "CD20", "HLA-DR-DQ-DP", "CD3", "CD8a"], ["Pan-keratin", "E-Cadherin"],
           [BHLA, "CD8 T cell", "Antigen presenting cell", "Cancer cell"]),
}
spec_rows = []
for ct, (imm, epi, groups) in spec_markers.items():
    for mk in imm + epi:
        refset = LYMPH_REF if mk in imm else EPI_REF
        cut = df.loc[df.cell_meta_cluster.isin(refset), mk].quantile(0.90)
        for g in groups:
            x = df.loc[df.cell_meta_cluster == g, mk]
            spec_rows.append({"tested": ct, "marker": mk, "group": g, "median": x.median(),
                              "ref 90th pct": cut,
                              "ref set": "/".join(refset),
                              "% above ref 90th pct": 100 * (x > cut).mean()})
specdf = pd.DataFrame(spec_rows)
specdf.to_csv(OUT / "step1_specificity.csv", index=False)
say(md_table(specdf))
tr = df[df.cell_meta_cluster == TREG]
say(f"\nTregs with B7-H4 > 0.70 (candidate B7H4-cancer-parent origin): {(tr['B7-H4'] > 0.70).sum():,} "
    f"of {len(tr):,} ({100*(tr['B7-H4'] > 0.70).mean():.1f}%); "
    f"Memory CD4 T cells with B7-H4 > 0.70: {100*(df.loc[df.cell_meta_cluster=='Memory CD4 T cell','B7-H4'] > 0.70).mean():.1f}%")

(OUT / "step1_results.md").write_text("\n".join(lines) + "\n")

print("done (figure: step1_figure.py)")
