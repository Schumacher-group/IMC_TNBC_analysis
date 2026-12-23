#!/usr/bin/env python
"""Fig. 6B and Fig. S6-1 collagen statistics, all features, on the revision cohort (808 ROIs).

Inputs (read only)
  collagen_fibre_segmentation/collagen_global_properties_fractions.csv  the table Collagen_plots.ipynb
      reads: one row per ROI, 20 features including curvature, but no ROI name
  collagen_fibre_segmentation/collagen_global_properties.csv            same ROIs, 9 features, with `fov`
  CellTable_CleanCohort/CleanCohort_Metadata.csv
ROI names are taken from the second table by row, after checking that Leap_ID and all nine shared
features are identical in every row.

Two steps, because no single installed environment has both seaborn and PyMC:
  1. python fig6_collagen_2026-12-23.py --bayes     (environment with PyMC)
     writes fig6_collagen_bayes_2026-12-23.csv
     (run with PYTENSOR_FLAGS="cxx=" where PyTensor's C linker flag -ld64 fails on newer Xcode tools;
     the models are compiled with numba either way)
  2. python fig6_collagen_2026-12-23.py             (imc_analysis)
     frequentist tests and figures; appends the Bayesian rows if step 1 has been run
     writes fig6_collagen_stats_2026-12-23.csv, fig6B_2026-12-23.*, figS6-1_2026-12-23.*
Existing outputs are not overwritten unless --overwrite is given.

Comparisons: 6B = non-responders, post minus pre; S6-1 = pre-treatment, responders minus non-responders.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import revision_cohort as rc  # noqa: E402

DATE = "2026-12-23"
DIR = ROOT / "collagen_fibre_segmentation"
OUT = ROOT / "figures" / "manuscript" / "replots"
N_BOOT = 10000
TYPE = "Sample_Type_(pre/post treatment)"
CURV, ANISO, CVAR = "Curvature_40.0", "Anisotropy", "circular_variance"
KEY = [CURV, ANISO, CVAR]
# Intermediates (the two eigenvalues behind anisotropy) and image size are tested, but are not fibre
# descriptors, so they stay outside the main BH family (q). q_all20 covers all 20 columns.
NOT_DESCRIPTORS = ["inertia_eigs_1", "inertia_eigs_2", "TotalImageArea"]
PUBLISHED = {("6B", CURV): (-2.03, 0.049), ("6B", ANISO): (-2.82, 0.007),
             ("S6-1", CVAR): (0.938, 0.353), ("S6-1", CURV): (1.707, 0.097)}


def load():
    d = pd.read_csv(DIR / "collagen_global_properties_fractions.csv")
    named = pd.read_csv(DIR / "collagen_global_properties.csv")
    shared = [c for c in named.columns if c != "fov"]
    assert len(d) == len(named) and (d[shared] == named[shared]).all().all()
    feats = [c for c in d.columns if c != "Leap_ID"]
    assert np.allclose(d[ANISO], 1 - d.inertia_eigs_2 / d.inertia_eigs_1, atol=1e-8)
    d.insert(0, "fov", named.fov)
    return d, feats, pd.read_csv(rc.METADATA)


def add_labels(df, leap, meta):
    m = meta.set_index("LEAP_ID")
    df = df.copy()
    df["leap"] = np.asarray(leap)
    for col, src in [("sample_type", TYPE), ("response", "Response"), ("patient_id", "Patient_ID")]:
        df[col] = df.leap.map(m[src])
        assert df[col].notna().all()
    return df


def cohort(d, meta):
    r = d[d.fov.map(rc.in_revision_cohort)]
    r = add_labels(r, r.fov.map(rc.leap_id), meta)
    assert r.fov.nunique() == len(r) == 808 and r.patient_id.nunique() == 63
    pre = r[r.sample_type == "pre"]
    assert len(pre) == 593 and pre.patient_id.nunique() == 62
    return r


def subset(df, comp):
    """Rows of a comparison, with g = 1 for the group whose excess is reported."""
    if comp == "6B":
        s = df[(df.response == "Non-Responder") & df.sample_type.isin(["pre", "post"])].copy()
        s["g"] = (s.sample_type == "post").astype(int)
    else:
        s = df[df.sample_type == "pre"].copy()
        s["g"] = (s.response == "Responder").astype(int)
    return s


GROUPS = {"6B": ("NR post", "NR pre"), "S6-1": ("R pre", "NR pre")}


def welch(samples, comp, feat):
    s = subset(samples, comp)
    a, b = s.loc[s.g == 1, feat], s.loc[s.g == 0, feat]
    t, p = stats.ttest_ind(a, b, equal_var=False)
    ga, gb = GROUPS[comp]
    return dict(comparison=comp, feature=feat, test="Welch t (per-sample medians)", stat=t, p=p,
                group_a=ga, group_b=gb, n_a=len(a), n_b=len(b), median_a=a.median(), median_b=b.median(),
                direction="a > b" if t > 0 else "a < b")


def rank_biserial_paired(diff):
    diff = diff[diff != 0]
    r = stats.rankdata(np.abs(diff))
    return float((r[diff > 0].sum() - r[diff < 0].sum()) / r.sum())


def paired(r, feat):
    s = subset(r, "6B")
    w = s.groupby(["patient_id", "sample_type"])[feat].median().unstack().dropna()
    diff = (w.post - w.pre).to_numpy()
    res = stats.wilcoxon(w.post, w.pre)
    rng = np.random.default_rng(0)
    boot = [rank_biserial_paired(diff[rng.integers(0, len(diff), len(diff))]) for _ in range(N_BOOT)]
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    e = rank_biserial_paired(diff)
    return dict(comparison="6B", feature=feat, test="paired Wilcoxon (patient medians)", stat=res.statistic,
                p=res.pvalue, group_a="NR post", group_b="NR pre", n_a=len(w), n_b=len(w),
                median_a=w.post.median(), median_b=w.pre.median(), effect_name="rank-biserial r", effect=e,
                ci_low=lo, ci_high=hi, median_paired_diff=np.median(diff), direction="a > b" if e > 0 else "a < b")


def patient_mwu(r, feat):
    s = subset(r, "S6-1")
    pat = s.groupby("patient_id").agg(v=(feat, "median"), g=("g", "first"))
    a, b = pat.v[pat.g == 1].dropna().to_numpy(), pat.v[pat.g == 0].dropna().to_numpy()
    res = stats.mannwhitneyu(a, b, alternative="two-sided")
    rng = np.random.default_rng(0)
    boot = [rc.cliffs_delta(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(N_BOOT)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    e = rc.cliffs_delta(a, b)
    return dict(comparison="S6-1", feature=feat, test="Mann-Whitney U (patient medians)", stat=res.statistic,
                p=res.pvalue, group_a="R pre", group_b="NR pre", n_a=len(a), n_b=len(b), median_a=np.median(a),
                median_b=np.median(b), effect_name="Cliff's delta", effect=e, ci_low=lo, ci_high=hi,
                direction="a > b" if e > 0 else "a < b")


def frequentist(d, feats, meta):
    rows = []
    # published method: per-LEAP_ID medians over all 829 ROIs, LEAP084A dropped; the notebook joins the
    # metadata by row position, which is checked here against the join by LEAP_ID
    ids = [i for i in pd.unique(d.Leap_ID) if i != "LEAP084A"]
    med = d[d.Leap_ID != "LEAP084A"].groupby("Leap_ID")[feats].median().loc[ids]
    by_id = add_labels(med, med.index, meta)
    by_pos = by_id.copy()
    for col, src in [("sample_type", TYPE), ("response", "Response"), ("patient_id", "Patient_ID")]:
        by_pos[col] = meta[src].to_numpy()
    print("row-position join equals LEAP_ID join:", by_pos.equals(by_id))
    for name, tab in [("published method, 829 ROIs, LEAP_ID join", by_id),
                      ("published method, 829 ROIs, row-position join", by_pos)]:
        for comp in GROUPS:
            rows += [dict(analysis=name, **welch(tab, comp, f)) for f in feats]

    r = cohort(d, meta)
    samples = add_labels(r.groupby("leap")[feats].median().reset_index(drop=True),
                         sorted(r.leap.unique()), meta)
    print("cohort ROIs without a value:", {f: r.fov[r[f].isna()].tolist() for f in feats if r[f].isna().any()})
    for comp in GROUPS:
        s = subset(r, comp)
        print(comp, "ROIs", s.groupby("g").fov.size().to_dict(), "patients", s.groupby("g").patient_id.nunique().to_dict())
        rows += [dict(analysis="808 ROIs", **welch(samples, comp, f)) for f in feats]
    rows += [dict(analysis="808 ROIs", **paired(r, f)) for f in feats]
    rows += [dict(analysis="808 ROIs", **patient_mwu(r, f)) for f in feats]

    res = pd.DataFrame(rows)
    res["descriptor"] = ~res.feature.isin(NOT_DESCRIPTORS)
    for _, i in res.groupby(["analysis", "comparison", "test"]).groups.items():
        res.loc[i, "q_all20"] = rc.bh(res.loc[i, "p"])
        k = [j for j in i if res.loc[j, "descriptor"]]
        res.loc[k, "q"] = rc.bh(res.loc[k, "p"])
    for (comp, f), (t, p) in PUBLISHED.items():
        i = (res.comparison == comp) & (res.feature == f) & res.test.str.startswith("Welch")
        res.loc[i, ["published_t", "published_p"]] = t, p
    return res, samples


# ------------------------------------------------------------------ Bayesian
def bayes(d, meta):
    """y_z ~ a + b*g + patient + sample + noise, y standardised by the ROI SD of the rows analysed.

    a, b ~ Normal(0, 1); patient, sample and residual SDs ~ HalfNormal(1); non-centred intercepts.
    Main: Student-t noise, nu ~ Gamma(2, 0.1). Sensitivity: Gaussian noise; and Student-t noise with
    standardised log ROI image area as a covariate, coefficient ~ Normal(0, 1) (pre and post ROIs differ in size).
    """
    import arviz as az
    import pymc as pm

    r = cohort(d, meta)
    rows = []
    for comp in GROUPS:
        for feat in KEY:
            s = subset(r, comp).dropna(subset=[feat])
            sd = s[feat].std()
            y = ((s[feat] - s[feat].mean()) / sd).to_numpy()
            pi, pats = pd.factorize(s.patient_id)
            si, samps = pd.factorize(s.leap)
            area = np.log(s.TotalImageArea)
            area = ((area - area.mean()) / area.std()).to_numpy()
            for noise in ["Student-t", "Gaussian", "Student-t, adjusted for ROI area"]:
                with pm.Model():
                    a, b = pm.Normal("a", 0, 1), pm.Normal("b", 0, 1)
                    sp, ss, se = (pm.HalfNormal(n, 1) for n in ["sd_patient", "sd_sample", "sd_roi"])
                    zp, zs = pm.Normal("zp", 0, 1, shape=len(pats)), pm.Normal("zs", 0, 1, shape=len(samps))
                    mu = a + b * s.g.to_numpy() + sp * zp[pi] + ss * zs[si]
                    if "area" in noise:
                        mu = mu + pm.Normal("b_area", 0, 1) * area
                    if noise.startswith("Student-t"):
                        pm.StudentT("y", nu=pm.Gamma("nu", 2, 0.1), mu=mu, sigma=se, observed=y)
                    else:
                        pm.Normal("y", mu, se, observed=y)
                    idata = pm.sample(2000, tune=2000, chains=4, cores=4, target_accept=0.98, random_seed=1,
                                      compile_kwargs={"mode": "NUMBA"}, progressbar=False)
                post = idata.posterior["b"].to_numpy().ravel()
                summ = az.summary(idata, var_names=["a", "b", "sd_patient", "sd_sample", "sd_roi"])
                lo, hi = np.percentile(post, [2.5, 97.5])
                ga, gb = GROUPS[comp]
                rows.append(dict(
                    analysis="808 ROIs", comparison=comp, feature=feat, test=f"Bayesian hierarchical ({noise})",
                    group_a=ga, group_b=gb, n_a=s[s.g == 1].patient_id.nunique(), n_b=s[s.g == 0].patient_id.nunique(),
                    n_roi=len(s), effect_name="posterior mean difference (ROI SD)", effect=post.mean(), ci_low=lo,
                    ci_high=hi, effect_raw=post.mean() * sd, ci_low_raw=lo * sd, ci_high_raw=hi * sd,
                    prob_direction=max((post > 0).mean(), (post < 0).mean()), rhat_max=summ.r_hat.max(),
                    ess_bulk_min=summ.ess_bulk.min(), divergences=int(idata.sample_stats.diverging.sum()),
                    direction="a > b" if post.mean() > 0 else "a < b"))
                print(comp, feat, noise, {k: round(v, 3) for k, v in rows[-1].items() if isinstance(v, float)},
                      "div", rows[-1]["divergences"], flush=True)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------- figures
def figures(samples, res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    sns.set(font_scale=1.5)

    def panel(ax, comp, feat, ylabel):
        s = subset(samples, comp)
        if comp == "6B":
            x, order, pal, xlabel = "sample_type", ["pre", "post"], {"pre": "#c9a300", "post": "purple"}, "pre- / post- treatment"
        else:
            x, order, pal, xlabel = "response", ["Non-Responder", "Responder"], rc.PALETTE_RESPONSE, "Response"
        sns.swarmplot(data=s, x=x, y=feat, order=order, hue=x, palette=pal, size=10, legend=False, ax=ax)
        sns.boxplot(data=s, x=x, y=feat, order=order, showcaps=False, showfliers=False,
                    boxprops={"facecolor": "None"}, ax=ax)
        p = res[(res.analysis == "808 ROIs") & (res.comparison == comp) & (res.feature == feat)
                & res.test.str.startswith("Welch")].p.item()
        star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
        lo, hi = s[feat].min(), s[feat].max()
        h = hi - lo
        ax.plot([0, 0, 1, 1], [hi + .08 * h, hi + .10 * h, hi + .10 * h, hi + .08 * h], color="black", lw=1.5)
        ax.text(0.5, hi + .12 * h, f"{star}\np = {p:.3f}", ha="center", va="bottom", fontsize=16)
        ax.set_ylim(lo - .08 * h, hi + .34 * h)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_facecolor("white")
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("black")
            sp.set_linewidth(1.5)

    for stem, comp, panels in [
            ("fig6B", "6B", [(CURV, "Fibre curvature (degrees)"), (ANISO, "Anisotropy")]),
            ("figS6-1", "S6-1", [(CVAR, "Circular variance"), (CURV, "Fibre curvature (degrees)")])]:
        fig, axes = plt.subplots(1, 2, figsize=(12, 6))
        for ax, (f, lab) in zip(axes, panels):
            panel(ax, comp, f, lab)
        fig.tight_layout(w_pad=3)
        for ext in ("png", "pdf"):
            fig.savefig(path(f"{stem}_{DATE}.{ext}"), dpi=300, bbox_inches="tight")
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bayes", action="store_true")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    def path(name):
        p = OUT / name
        if p.exists() and not args.overwrite:
            raise FileExistsError(p)
        return p

    d, feats, meta = load()
    bayes_csv = OUT / f"fig6_collagen_bayes_{DATE}.csv"
    if args.bayes:
        path(bayes_csv.name)
        bayes(d, meta).to_csv(bayes_csv, index=False)
        return
    res, samples = frequentist(d, feats, meta)
    figures(samples, res, path)
    if bayes_csv.exists():
        res = pd.concat([res, pd.read_csv(bayes_csv)], ignore_index=True)
    else:
        print("no Bayesian results found; run with --bayes first")
    res.to_csv(path(f"fig6_collagen_stats_{DATE}.csv"), index=False)


if __name__ == "__main__":
    main()
