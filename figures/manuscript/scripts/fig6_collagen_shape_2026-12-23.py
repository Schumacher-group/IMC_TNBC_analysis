#!/usr/bin/env python
"""Fig. 6B / S6-1 follow-up: ROI-shape-corrected anisotropy and axial circular variance.

Why: in collagen_changes.ipynb (extract_features)
  - anisotropy is 1 - eig2/eig1 of the inertia tensor of the whole Otsu mask, so it depends on ROI shape;
  - circular variance averages exp(i*theta) with theta folded into [0, pi), without doubling the angles.
Here, from the masks in fibre_skeletons/ (Otsu on the CLAHE image, objects < 20 px removed):
  - aniso_rescaled: pixel positions divided by ROI height and width before the inertia tensor;
  - cv_original: the notebook formula, to validate against the published table;
  - cv_axial: 1 - |mean exp(2i*theta)|. Edge pixels with zero Sobel gradient are left out: arctan2(0, 0)
    gives them a spurious direction of 0, which also breaks rotation invariance.
    cv_axial_all keeps them, for comparison.
  - frame = 1 - (short side / long side)^2, the anisotropy of an evenly filled ROI; the shape covariate.

Steps (see fig6_collagen_2026-12-23.py for the environments)
  python fig6_collagen_shape_2026-12-23.py --masks   imc_analysis  -> fig6_collagen_shape_per_roi_*.csv
  python fig6_collagen_shape_2026-12-23.py --bayes   PyMC env, PYTENSOR_FLAGS="cxx="  -> ..._bayes_*.csv
  python fig6_collagen_shape_2026-12-23.py           imc_analysis  -> ..._stats_*.csv and figures
Outputs are not overwritten unless --overwrite is given.
"""
import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("fig6", HERE / "fig6_collagen_2026-12-23.py")
fig6 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fig6)
rc, OUT, DATE, CURV = fig6.rc, fig6.OUT, fig6.DATE, fig6.CURV

PER_ROI = OUT / f"fig6_collagen_shape_per_roi_{DATE}.csv"
BAYES = OUT / f"fig6_collagen_shape_bayes_{DATE}.csv"
STATS = OUT / f"fig6_collagen_shape_stats_{DATE}.csv"
MASKS = fig6.ROOT / "fibre_skeletons"
# the 13 features named in Methods, with the two corrected measures in place of the originals
METHODS13 = ["area_all", "lacunarity", "compactness", "perimeter", "solidity", "aniso_rescaled", "length", "cv_axial",
             "Branchpoints_fraction", "Endpoints_fraction", "Box-Counting Fractal Dimension", "Alignment", CURV]


# ------------------------------------------------------------------ per-ROI measures
def circular(mask):
    from scipy import ndimage
    from skimage.feature import canny
    edge = canny(mask, sigma=3)
    gy, gx = ndimage.sobel(mask.astype(float), 0), ndimage.sobel(mask.astype(float), 1)
    th = (np.arctan2(gx, gy) % np.pi)[edge]  # argument order as in the notebook
    ok = np.hypot(gx, gy)[edge] > 1e-9
    R = lambda z: 1 - np.abs(z.mean()) if len(z) else np.nan
    return dict(cv_original=R(np.exp(1j * th)), cv_axial=R(np.exp(2j * th[ok])), cv_axial_all=R(np.exp(2j * th)),
                zero_gradient_share=1 - ok.mean() if len(ok) else np.nan, n_edge=int(ok.sum()))


def moments(mask):
    H, W = mask.shape
    y, x = np.nonzero(mask)

    def an(y, x):
        e = np.linalg.eigvalsh(np.cov(np.vstack([y, x]), bias=True))
        return 1 - e[0] / e[1]
    return dict(H=H, W=W, aspect=max(H, W) / min(H, W), frame=1 - (min(H, W) / max(H, W)) ** 2,
                aniso_mask=an(y, x), aniso_rescaled=an(y / H, x / W))


def one(fov):
    import tifffile
    m = tifffile.imread(MASKS / f"{fov}_fibre_mask.tiff") > 0
    return dict(fov=fov, **moments(m), **circular(m))


def synthetic_checks(fovs):
    import tifffile
    yy, xx = np.mgrid[:600, :600]
    stripes = lambda a: np.sin((xx * np.cos(a) + yy * np.sin(a)) * 2 * np.pi / 40) > 0
    rings = np.zeros((600, 600), bool)
    for cy in range(75, 600, 150):
        for cx in range(75, 600, 150):
            rings |= np.hypot(yy - cy, xx - cx) < 50
    for name, m in [("parallel, 0 deg", stripes(0)), ("parallel, 90 deg", stripes(np.pi / 2)),
                    ("parallel, 30 deg", stripes(np.pi / 6)), ("all directions (discs)", rings)]:
        print("synthetic", name, {k: round(v, 3) for k, v in circular(m).items() if k != "n_edge"})
    for f in fovs:
        m = tifffile.imread(MASKS / f"{f}_fibre_mask.tiff") > 0
        a, b = circular(m), circular(np.rot90(m))
        print("rotate 90", f, {k: (round(a[k], 4), round(b[k], 4)) for k in ["cv_original", "cv_axial", "cv_axial_all"]})


def data():
    d, _, meta = fig6.load()
    d = d.merge(pd.read_csv(PER_ROI), on="fov", validate="1:1")
    assert len(d) == 829 and (d.H * d.W == d.TotalImageArea).all()
    return d, fig6.cohort(d, meta), meta


# ------------------------------------------------------------------ Bayesian
def bayes(r):
    """As fig6_collagen_2026-12-23.py (Student-t noise), plus standardised covariates with Normal(0, 1) slopes."""
    import arviz as az
    import pymc as pm
    r = r.assign(log_area=np.log(r.TotalImageArea))
    z = lambda v: ((v - v.mean()) / v.std()).to_numpy()
    F, A = ["frame"], ["log_area"]
    jobs = [("6B", f, c) for f in [CURV, "cv_axial"] for c in [[], F, A, F + A]]
    jobs += [("6B", "Anisotropy", c) for c in [[], F, F + A]] + [("6B", "aniso_rescaled", c) for c in [[], A]]
    jobs += [("S6-1", f, c) for f in [CURV, "cv_axial"] for c in [[], F]] + [("S6-1", "aniso_rescaled", [])]
    rows = []
    for comp, feat, cov in jobs:
        s = fig6.subset(r, comp).dropna(subset=[feat])
        sd = s[feat].std()
        pi, pats = pd.factorize(s.patient_id)
        si, samps = pd.factorize(s.leap)
        with pm.Model():
            a, b = pm.Normal("a", 0, 1), pm.Normal("b", 0, 1)
            sp, ss, se = (pm.HalfNormal(n, 1) for n in ["sd_patient", "sd_sample", "sd_roi"])
            zp, zs = pm.Normal("zp", 0, 1, shape=len(pats)), pm.Normal("zs", 0, 1, shape=len(samps))
            mu = a + b * s.g.to_numpy() + sp * zp[pi] + ss * zs[si]
            for c in cov:
                mu = mu + pm.Normal(f"b_{c}", 0, 1) * z(s[c])
            pm.StudentT("y", nu=pm.Gamma("nu", 2, 0.1), mu=mu, sigma=se, observed=z(s[feat]))
            i = pm.sample(2000, tune=2000, chains=4, cores=4, target_accept=0.98, random_seed=1,
                          compile_kwargs={"mode": "NUMBA"}, progressbar=False)
        q = i.posterior["b"].to_numpy().ravel()
        sm = az.summary(i, var_names=["a", "b", "sd_patient", "sd_sample", "sd_roi"] + [f"b_{c}" for c in cov])
        lo, hi = np.percentile(q, [2.5, 97.5])
        ga, gb = fig6.GROUPS[comp]
        rows.append(dict(
            analysis="808 ROIs", comparison=comp, feature=feat, test="Bayesian hierarchical (Student-t)",
            adjusted_for=" + ".join(cov) or "none", group_a=ga, group_b=gb, n_a=s[s.g == 1].patient_id.nunique(),
            n_b=s[s.g == 0].patient_id.nunique(), n_roi=len(s), effect_name="posterior mean difference (ROI SD)",
            effect=q.mean(), ci_low=lo, ci_high=hi, effect_raw=q.mean() * sd, prob_direction=max((q > 0).mean(), (q < 0).mean()),
            rhat_max=sm.r_hat.max(), ess_bulk_min=sm.ess_bulk.min(), divergences=int(i.sample_stats.diverging.sum())))
        print(comp, feat, cov, f"{q.mean():+.3f} ({lo:+.3f}, {hi:+.3f}) Pd {rows[-1]['prob_direction']:.3f} "
              f"rhat {sm.r_hat.max():.2f} ess {sm.ess_bulk.min():.0f} div {rows[-1]['divergences']}", flush=True)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ frequentist
def tests(r, meta, feats, label):
    samples = fig6.add_labels(r.groupby("leap")[feats].median().reset_index(drop=True), sorted(r.leap.unique()), meta)
    rows = [fig6.welch(samples, c, f) for c in fig6.GROUPS for f in feats]
    rows += [fig6.paired(r, f) for f in feats] + [fig6.patient_mwu(r, f) for f in feats]
    return pd.DataFrame(rows).assign(analysis=label, adjusted_for="none"), samples


# ------------------------------------------------------------------ figures
def figures(samples, res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    sns.set(font_scale=1.5)
    lab = {CURV: "Fibre curvature (degrees)", "aniso_rescaled": "Anisotropy\n(corrected for ROI shape)",
           "cv_axial": "Circular variance (axial)"}

    def panel(ax, comp, feat):
        s = fig6.subset(samples, comp)
        if comp == "6B":
            x, order, pal, xl = "sample_type", ["pre", "post"], {"pre": "#c9a300", "post": "purple"}, "pre- / post- treatment"
        else:
            x, order, pal, xl = "response", ["Non-Responder", "Responder"], rc.PALETTE_RESPONSE, "Response"
        sns.swarmplot(data=s, x=x, y=feat, order=order, hue=x, palette=pal, size=10, legend=False, ax=ax)
        sns.boxplot(data=s, x=x, y=feat, order=order, showcaps=False, showfliers=False, boxprops={"facecolor": "None"}, ax=ax)
        p = res[(res.analysis == "808 ROIs") & (res.comparison == comp) & (res.feature == feat)
                & res.test.str.startswith("Welch")].p.item()
        star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
        lo, hi = s[feat].min(), s[feat].max()
        h = hi - lo
        ax.plot([0, 0, 1, 1], [hi + .08 * h, hi + .10 * h, hi + .10 * h, hi + .08 * h], color="black", lw=1.5)
        ax.text(0.5, hi + .12 * h, f"{star}\np = {p:.3f}", ha="center", va="bottom", fontsize=16)
        ax.set_ylim(lo - .08 * h, hi + .34 * h)
        ax.set_xlabel(xl)
        ax.set_ylabel(lab[feat])
        ax.set_facecolor("white")
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("black")
            sp.set_linewidth(1.5)

    for stem, comp, panels in [("fig6B_shape-corrected", "6B", [CURV, "aniso_rescaled"]), ("fig6B_curvature-only", "6B", [CURV]),
                               ("figS6-1_axial", "S6-1", ["cv_axial", CURV]), ("figS6-2_anisotropy", "6B", ["aniso_rescaled"])]:
        fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 6), squeeze=False)
        for ax, f in zip(axes[0], panels):
            panel(ax, comp, f)
        fig.tight_layout(w_pad=3)
        for ext in ("png", "pdf"):
            fig.savefig(path(OUT / f"{stem}_{DATE}.{ext}"), dpi=300, bbox_inches="tight")
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    for a in ["--masks", "--bayes", "--overwrite"]:
        ap.add_argument(a, action="store_true")
    args = ap.parse_args()

    def path(p):
        if p.exists() and not args.overwrite:
            raise FileExistsError(p)
        return p

    if args.masks:
        from multiprocessing import Pool
        path(PER_ROI)
        fovs = fig6.load()[0].fov.tolist()
        synthetic_checks(["Leap001_8", "Leap001_10", "Leap104_2"])
        with Pool(5) as p:
            pd.DataFrame(p.map(one, fovs, chunksize=20)).to_csv(PER_ROI, index=False)
        return
    d, r, meta = data()
    if args.bayes:
        path(BAYES)
        bayes(r).to_csv(BAYES, index=False)
        return

    # validation against the published table, 829 ROIs
    val = []
    for ours, pub in [("cv_original", fig6.CVAR), ("aniso_mask", fig6.ANISO)]:
        val.append(dict(analysis="validation against table, 829 ROIs", feature=ours, test="Pearson r with table column",
                        stat=d[ours].corr(d[pub]), n_a=len(d), effect_name="median absolute difference",
                        effect=(d[ours] - d[pub]).abs().median()))
    print(pd.DataFrame(val).to_string())
    print("zero-gradient share of edge pixels", d.zero_gradient_share.describe().round(3).to_dict())
    cols = ["cv_original", "cv_axial", "cv_axial_all", "Alignment", "aniso_rescaled", "Anisotropy", "frame", CURV]
    print("Spearman, 808 ROIs\n", r[cols].corr(method="spearman").round(2).to_string())

    feats = METHODS13 + ["cv_axial_all", "cv_original", "circular_variance", "Anisotropy", "aspect", "frame"]
    res, samples = tests(r, meta, feats, "808 ROIs")
    for _, i in res.groupby(["comparison", "test"]).groups.items():
        k = [j for j in i if res.loc[j, "feature"] in METHODS13]
        res.loc[k, "q_methods13_corrected"] = rc.bh(res.loc[k, "p"])
    square, _ = tests(r[r.frame < 0.2], meta, [CURV, "cv_axial", "Anisotropy", "aniso_rescaled", "aspect"],
                      "near-square ROIs only (frame < 0.2)")
    figures(samples, res, path)
    parts = [res, square, pd.DataFrame(val)] + ([pd.read_csv(BAYES)] if BAYES.exists() else [])
    if not BAYES.exists():
        print("no Bayesian results yet; run --bayes, then this step again")
    pd.concat(parts, ignore_index=True).to_csv(path(STATS), index=False)


if __name__ == "__main__":
    main()
