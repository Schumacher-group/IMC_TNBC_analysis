#!/usr/bin/env python
"""Step 3a: CD8 T cell -> Cancer cell cross-PCF, responder vs non-responder,
patient level, pre-treatment, under every label scenario.

Estimator: the SpOOx crossPCF used for the published curves
(results_analysis/spatial_stats/spoox/src/spatialstats/utils_alt.py), re-coded
vectorised: annuli of dr = 10 um; each CD8 cell i contributes
count_i(annulus) / (density_B * area_i(annulus)), with area_i the part of the
annulus inside the ROI domain [0, W] x [0, H] (W, H = max coordinate rounded up
to 50 um, as SpOOx) and density_B = n_B / (W * H). SpOOx's per-condition curve
is the mean contribution over all CD8 cells of the condition; the patient-level
analogue used here is the mean over all CD8 cells of the patient.

Summary statistic per patient: mean g over the annuli 10-180 um (lower edges
10 ... 170 um, the published 10-175 um range). NR vs R: Mann-Whitney U and
Cliff's delta (NR minus R; positive = non-responders higher) with a patient
bootstrap 95% CI (cd8_mixing/statsutil.py, 10,000 resamples).

Targets: `Cancer cell` (the published pair) and all four cancer labels merged.
"""
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OBJC_DISABLE_INITIALIZE_FORK_SAFETY", "YES")

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
import statsutil  # noqa: E402

DR = 10.0
EDGES = np.arange(0, 200 + DR, DR)
BAND = (EDGES[:-1] >= 10) & (EDGES[:-1] <= 170)
NX = 256
TARGETS = {"Cancer cell": {"Cancer cell"}, "all tumour": set(c.CANCER)}


def disc_area_in_box(x0, y0, r, W, H):
    """Area of the disc (x0, y0, r) inside [0, W] x [0, H]; vectorised over points."""
    full = np.pi * r * r
    inside = (x0 - r >= 0) & (x0 + r <= W) & (y0 - r >= 0) & (y0 + r <= H)
    out = np.full(x0.shape, full, dtype=float)
    idx = np.where(~inside)[0]
    if len(idx) == 0 or r == 0:
        return out if r > 0 else np.zeros_like(out)
    xs, ys = x0[idx, None], y0[idx, None]
    lo = np.maximum(0.0, xs - r)
    hi = np.minimum(W, xs + r)
    t = (np.arange(NX) + 0.5) / NX
    xx = lo + (hi - lo) * t[None, :]
    s = np.sqrt(np.clip(r * r - (xx - xs) ** 2, 0, None))
    h = np.clip(np.minimum(H, ys + s) - np.maximum(0.0, ys - s), 0, None)
    out[idx] = h.mean(axis=1) * (hi - lo)[:, 0]
    return out


def roi_contrib(args):
    fov, g = args
    W = np.ceil(g.x.max() / 50.0) * 50
    H = np.ceil(g.y.max() / 50.0) * 50
    xy = g[["x", "y"]].to_numpy(float)
    res = []
    for scen in c.SCENARIOS:
        lab = g[f"lab_{scen}"].to_numpy()
        a = lab == "CD8 T cell"
        if not a.any():
            continue
        pa = xy[a]
        areas = np.stack([disc_area_in_box(pa[:, 0], pa[:, 1], r, W, H) for r in EDGES], axis=1)
        ann = np.diff(areas, axis=1)
        for tname, tset in TARGETS.items():
            b = np.isin(lab, list(tset))
            nb = int(b.sum())
            if nb == 0:
                continue
            tree = cKDTree(xy[b])
            cum = np.stack([tree.query_ball_point(pa, r, return_length=True) if r > 0 else np.zeros(len(pa))
                            for r in EDGES], axis=1).astype(float)
            cnt = np.diff(cum, axis=1)
            dens = nb / (W * H)
            contrib = cnt / (dens * ann)
            res.append(dict(fov=fov, scenario=scen, target=tname, n_a=int(a.sum()), n_b=nb,
                            sum_contrib=contrib.sum(axis=0)))
    return res


def main():
    pre = c.pre_cohort("primary")
    lab = c.build_scenario_labels()
    lab = lab[lab.fov.isin(pre.fov)]
    groups = list(lab.groupby("fov", sort=False))
    with mp.Pool(8) as pool:
        out = [r for rr in pool.imap_unordered(roi_contrib, groups, chunksize=4) for r in rr]
    rows = []
    for r in out:
        d = {k: r[k] for k in ("fov", "scenario", "target", "n_a", "n_b")}
        for k, v in enumerate(r["sum_contrib"]):
            d[f"s{k}"] = v
        rows.append(d)
    roi = pd.DataFrame(rows).merge(pre[["fov", "patient_id", "response", "is_leap084a"]], on="fov")
    roi.to_csv(c.OUT / "crosspcf_per_roi_sums.csv", index=False)

    scols = [f"s{k}" for k in range(len(EDGES) - 1)]
    stats, curves = [], []
    for cohort, rsub in (("593", roi), ("582", roi[~roi.is_leap084a])):
        pat = rsub.groupby(["scenario", "target", "patient_id", "response"])[scols + ["n_a"]].sum().reset_index()
        g = pat[scols].to_numpy() / pat[["n_a"]].to_numpy()
        pat["g_band"] = g[:, BAND].mean(axis=1)
        for k in range(len(scols)):
            pat[f"g{k}"] = g[:, k]
        if cohort == "593":
            pat.to_csv(c.OUT / "crosspcf_per_patient.csv", index=False)
            curves = pat
        for (scen, tname), p in pat.groupby(["scenario", "target"]):
            res = statsutil.compare_groups(p, "g_band")
            stats.append(dict(cohort=cohort, scenario=scen, target=tname,
                              n_nr=res["n_Non-Responder"], n_r=res["n_Responder"],
                              median_nr=res["median_Non-Responder"], median_r=res["median_Responder"],
                              p=res["p"], cliffs_delta=res["cliffs_delta"],
                              ci_low=res["ci_low"], ci_high=res["ci_high"]))
    st = pd.DataFrame(stats)
    st["scenario"] = pd.Categorical(st.scenario, c.SCENARIOS)
    st = st.sort_values(["cohort", "target", "scenario"])
    st.to_csv(c.OUT / "crosspcf_stats.csv", index=False)
    print(st.to_string(index=False))
    plot(curves)


def plot(pat):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    mids = (EDGES[:-1] + EDGES[1:]) / 2
    scen = ["orig", "rmS", "rlS", "rm40", "rl40"]
    fig, axes = plt.subplots(2, len(scen), figsize=(3.2 * len(scen), 6), sharey="row")
    col = {"Responder": "darkgreen", "Non-Responder": "maroon"}
    for i, t in enumerate(TARGETS):
        for j, s in enumerate(scen):
            ax = axes[i][j]
            p = pat[(pat.target == t) & (pat.scenario == s)]
            for grp, gp in p.groupby("response"):
                G = gp[[f"g{k}" for k in range(len(mids))]].to_numpy()
                med = np.nanmedian(G, axis=0)
                q1, q3 = np.nanpercentile(G, [25, 75], axis=0)
                ax.plot(mids, med, color=col[grp], label=f"{grp} (n={len(gp)})")
                ax.fill_between(mids, q1, q3, color=col[grp], alpha=0.15)
            ax.axhline(1, color="0.5", ls=":")
            ax.axvspan(10, 180, color="0.9", zorder=-1)
            ax.set_title(f"{s}: CD8 -> {t}", fontsize=9)
            if i == 1:
                ax.set_xlabel("r (um)")
            if j == 0:
                ax.set_ylabel("g(r), patient median (IQR)")
            ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(c.OUT / "crosspcf_curves.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
