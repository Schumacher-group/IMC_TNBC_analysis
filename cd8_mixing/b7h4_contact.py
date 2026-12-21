#!/usr/bin/env python
"""Do CD8 T cells associate differently with B7H4+ and B7H4- cancer cells?

Pre-treatment, primary cohort (593 ROIs / 62 patients, the cross-PCF cohort;
582 as a sensitivity arm). Design fixed before running:

Cell sets
    CD8      `CD8 T cell` (primary); `NK/CD8` as a control
    B7H4+    `B7H4 Cancer cell`, `B7H4 Cancer cell Prol`
    B7H4-    `Cancer cell`, `Cancer cell Prol`

(a) Label-permutation O/E at r = 20 um (primary).
    For each ROI, count CD8-cancer pairs within r, split by subtype. Under
    random relabelling of B7H4+/- among the ROI's cancer cells (positions
    fixed), the expected number of CD8-B7H4+ pairs is
    (all CD8-cancer pairs) x (n_B7H4+ / n_cancer); likewise for B7H4-. So
    O/E compares where CD8 cells sit relative to the two subtypes with
    composition and tissue layout cancelled. O/E > 1 for B7H4+ means CD8 cells
    are nearer B7H4+ cancer cells than the cancer-cell mix would predict.
    Per patient: ratio of summed observed to summed expected across ROIs.
    Statistic: log2(O/E B7H4+) - log2(O/E B7H4-).

(b) Cross-PCF against CSR. g(r) in 10 um annuli out to 100 um:
    pairs in annulus / (n_CD8 * n_subtype / hull_area * annulus_area).
    No edge correction; edge effects are shared by the two subtypes in the same
    ROI, so the paired difference is largely free of them. Per patient: pooled
    counts across ROIs. Statistic: log2 g+ - log2 g- over the 10-30 um band.

(c) Descriptive: fraction of CD8 cells with at least one cell of the subtype
    within 20 um. Composition-dependent, so not tested.

Inclusion (fixed): an ROI contributes if it has >= 20 CD8 cells and >= 10 cells
of each subtype; a patient is included if any ROI contributes.

Tests: Wilcoxon signed-rank on the per-patient statistic (pooled, R only,
NR only) with matched-pairs rank-biserial correlation and a patient-level
bootstrap 95% CI (2000 replicates, seed 0). Interaction: Mann-Whitney U of the
per-patient statistic, NR vs R, with Cliff's delta and bootstrap CI.

    python b7h4_contact.py            # writes output/b7h4_<date>/
"""

import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, cKDTree
from scipy.stats import mannwhitneyu, wilcoxon

import cohort_pre
import statsutil

HERE = Path(__file__).resolve().parent
R_PRIMARY = 20.0
BINS = np.arange(0, 101, 10.0)          # annuli for the PCF curve
G_BAND = (15.0, 25.0)                   # annuli with midpoints here: 10-30 um
MIN_EFF = 20
MIN_SUB = 10
N_BOOT = 2000
SEED = 0

B7H4_POS = {"B7H4 Cancer cell", "B7H4 Cancer cell Prol"}
B7H4_NEG = {"Cancer cell", "Cancer cell Prol"}
EFFECTORS = {"CD8": {"CD8 T cell"}, "NK/CD8": {"NK/CD8"}}


def hull_area(pts):
    try:
        return float(ConvexHull(pts).volume)
    except Exception:  # noqa: BLE001
        return np.nan


def roi_counts(cells, eff_set):
    """Per-ROI counts for one effector set."""
    rows = []
    for fov, g in cells.groupby("fov", sort=False):
        ct = g["celltype"].to_numpy()
        xy = g[["x", "y"]].to_numpy()
        eff = np.isin(ct, list(eff_set))
        pos = np.isin(ct, list(B7H4_POS))
        neg = np.isin(ct, list(B7H4_NEG))
        n_e, n_p, n_n = int(eff.sum()), int(pos.sum()), int(neg.sum())
        row = dict(fov=fov, n_eff=n_e, n_pos=n_p, n_neg=n_n,
                   area=hull_area(xy), n_cells=len(g))
        if n_e and (n_p + n_n):
            te = cKDTree(xy[eff])
            for name, m in (("pos", pos), ("neg", neg)):
                if not m.any():
                    for k in range(len(BINS) - 1):
                        row[f"pairs_{name}_{k}"] = 0
                    row[f"frac_eff_near_{name}"] = 0.0
                    continue
                tm = cKDTree(xy[m])
                # cumulative pair counts at each bin edge (edge 0 -> 0)
                cum = [0] + [int(te.count_neighbors(tm, r)) for r in BINS[1:]]
                for k in range(len(BINS) - 1):
                    row[f"pairs_{name}_{k}"] = cum[k + 1] - cum[k]
                d, _ = tm.query(xy[eff], k=1, distance_upper_bound=R_PRIMARY)
                row[f"frac_eff_near_{name}"] = float(np.isfinite(d).mean())
            row["obs_pos"] = int(te.count_neighbors(cKDTree(xy[pos]), R_PRIMARY)) if n_p else 0
            row["obs_neg"] = int(te.count_neighbors(cKDTree(xy[neg]), R_PRIMARY)) if n_n else 0
        rows.append(row)
    return pd.DataFrame(rows)


def per_patient(roi, meta):
    roi = roi.merge(meta[["fov", "patient_id", "response"]], on="fov")
    ok = (roi.n_eff >= MIN_EFF) & (roi.n_pos >= MIN_SUB) & (roi.n_neg >= MIN_SUB)
    roi = roi[ok].copy()
    tot = roi.obs_pos + roi.obs_neg
    ncan = roi.n_pos + roi.n_neg
    roi["exp_pos"] = tot * roi.n_pos / ncan
    roi["exp_neg"] = tot * roi.n_neg / ncan
    band = [k for k in range(len(BINS) - 1)
            if BINS[k] >= G_BAND[0] - 5 and BINS[k + 1] <= G_BAND[1] + 5
            and (BINS[k] + BINS[k + 1]) / 2 >= G_BAND[0]
            and (BINS[k] + BINS[k + 1]) / 2 <= G_BAND[1]]
    ann = np.pi * (BINS[1:] ** 2 - BINS[:-1] ** 2)
    for name, n in (("pos", "n_pos"), ("neg", "n_neg")):
        dens = roi.n_eff * roi[n] / roi.area
        roi[f"gexp_{name}_band"] = dens * ann[band].sum()
        roi[f"gobs_{name}_band"] = roi[[f"pairs_{name}_{k}" for k in band]].sum(axis=1)
        for k in range(len(BINS) - 1):
            roi[f"gexp_{name}_{k}"] = dens * ann[k]

    agg = {c: "sum" for c in roi.columns if c.startswith(("obs_", "exp_", "gobs_", "gexp_", "pairs_"))}
    agg.update({"n_eff": "sum", "n_pos": "sum", "n_neg": "sum", "fov": "count",
                "frac_eff_near_pos": "mean", "frac_eff_near_neg": "mean"})
    pat = roi.groupby(["patient_id", "response"]).agg(agg).rename(columns={"fov": "n_roi"}).reset_index()
    pat["oe_pos"] = pat.obs_pos / pat.exp_pos
    pat["oe_neg"] = pat.obs_neg / pat.exp_neg
    pat["d_oe"] = np.log2(pat.oe_pos) - np.log2(pat.oe_neg)
    pat["g_pos"] = pat.gobs_pos_band / pat.gexp_pos_band
    pat["g_neg"] = pat.gobs_neg_band / pat.gexp_neg_band
    pat["d_g"] = np.log2(pat.g_pos) - np.log2(pat.g_neg)
    for name in ("pos", "neg"):
        for k in range(len(BINS) - 1):
            pat[f"g_{name}_{k}"] = pat[f"pairs_{name}_{k}"] / pat[f"gexp_{name}_{k}"]
    return roi, pat


def rank_biserial(x):
    x = np.asarray(x)
    x = x[x != 0]
    if len(x) == 0:
        return np.nan
    r = pd.Series(np.abs(x)).rank().to_numpy()
    return float((r[x > 0].sum() - r[x < 0].sum()) / r.sum())


def paired_test(x, rng):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return dict(n=len(x), median=np.nan, p=np.nan, rbc=np.nan, lo=np.nan, hi=np.nan)
    p = wilcoxon(x).pvalue
    boots = [rank_biserial(rng.choice(x, len(x))) for _ in range(N_BOOT)]
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return dict(n=len(x), median=float(np.median(x)), p=float(p), rbc=rank_biserial(x),
                lo=float(lo), hi=float(hi))


def interaction(pat, col):
    a = pat.loc[pat.response.str.lower().str.startswith("non"), col].dropna().to_numpy()
    b = pat.loc[~pat.response.str.lower().str.startswith("non"), col].dropna().to_numpy()
    p = mannwhitneyu(a, b).pvalue
    d = statsutil.cliffs_delta(a, b)
    lo, hi = statsutil.cliffs_delta_ci(a, b)
    return dict(n_nr=len(a), n_r=len(b), p=float(p), delta=float(d), lo=float(lo), hi=float(hi))


def fmt(res):
    return (f"n={res['n']:>2}  median log2 ratio {res['median']:+.3f}  "
            f"(ratio {2 ** res['median']:.2f})  Wilcoxon p={res['p']:.3g}  "
            f"rank-biserial {res['rbc']:+.2f} [{res['lo']:+.2f}, {res['hi']:+.2f}]")


def plot(results, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    col = {"Responder": "darkgreen", "Non-Responder": "maroon"}
    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    mids = (BINS[:-1] + BINS[1:]) / 2
    for row, (eff, pat) in enumerate(results.items()):
        resp = pat.response.map(lambda s: "Non-Responder" if str(s).lower().startswith("non") else "Responder")
        for c, stat, lab in ((0, "d_oe", "log2 O/E B7H4+ / B7H4-\n(label permutation, 20 um)"),
                             (1, "d_g", "log2 g B7H4+ / g B7H4-\n(cross-PCF, 10-30 um)")):
            ax = axes[row][c]
            for i, grp in enumerate(["Responder", "Non-Responder"]):
                v = pat.loc[resp == grp, stat].dropna()
                ax.scatter(i + np.random.default_rng(1).uniform(-0.12, 0.12, len(v)), v,
                           s=14, color=col[grp], alpha=0.7)
                ax.hlines(v.median(), i - 0.25, i + 0.25, color="k", lw=2)
            ax.axhline(0, color="0.5", ls="--", lw=1)
            ax.set_xticks([0, 1]); ax.set_xticklabels(["R", "NR"])
            ax.set_ylabel(lab, fontsize=9)
            ax.set_title(f"{eff}", fontsize=10, fontweight="bold")
        ax = axes[row][2]
        for grp in ["Responder", "Non-Responder"]:
            m = resp == grp
            for name, ls in (("pos", "-"), ("neg", "--")):
                g = pat.loc[m, [f"g_{name}_{k}" for k in range(len(BINS) - 1)]].median()
                ax.plot(mids, g.to_numpy(), ls, color=col[grp],
                        label=f"{'R' if grp == 'Responder' else 'NR'} B7H4{'+' if name == 'pos' else '-'}")
        ax.axhline(1, color="0.5", ls=":", lw=1)
        ax.set_xlabel("r (um)"); ax.set_ylabel("cross-PCF g(r), patient median", fontsize=9)
        ax.set_title(f"{eff} to cancer subtypes", fontsize=10, fontweight="bold")
        ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def main():
    out = HERE / "output" / f"b7h4_{date.today().isoformat()}"
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    cells = pd.read_parquet(cohort_pre.CACHE)
    lines = [f"# CD8 association with B7H4+ vs B7H4- cancer cells, pre-treatment ({date.today()})\n"]
    results = {}
    for which in ("primary", "sensitivity"):
        meta = cohort_pre.select(which).rename(columns={"roi_id": "fov"})
        sub = cells[cells.fov.isin(meta.fov)]
        summary = cohort_pre.summarise(meta.rename(columns={"fov": "roi_id"}), which)
        lines.append(f"\n## Cohort {which}: {summary}\n")
        for eff, eff_set in EFFECTORS.items():
            roi = roi_counts(sub, eff_set)
            roi_ok, pat = per_patient(roi, meta)
            if which == "primary":
                roi.to_csv(out / f"per_roi_{eff.replace('/', '_')}.csv", index=False)
                pat.to_csv(out / f"per_patient_{eff.replace('/', '_')}.csv", index=False)
                results[eff] = pat
            lines.append(f"\n### {eff}  ({len(roi_ok)} ROIs, {len(pat)} patients pass inclusion)\n")
            lines.append(f"- median O/E B7H4+ {pat.oe_pos.median():.3f}, B7H4- {pat.oe_neg.median():.3f}; "
                         f"median g(10-30um) B7H4+ {pat.g_pos.median():.2f}, B7H4- {pat.g_neg.median():.2f}")
            lines.append(f"- descriptive: median fraction of {eff} cells with a B7H4+ cell within 20 um "
                         f"{pat.frac_eff_near_pos.median():.2f}, with a B7H4- cell {pat.frac_eff_near_neg.median():.2f}")
            for stat, label in (("d_oe", "O/E (primary)"), ("d_g", "cross-PCF")):
                lines.append(f"\n{label}:")
                for grp, m in (("pooled", slice(None)),
                               ("R", ~pat.response.str.lower().str.startswith("non")),
                               ("NR", pat.response.str.lower().str.startswith("non"))):
                    lines.append(f"  {grp:<6} {fmt(paired_test(pat.loc[m, stat], rng))}")
                it = interaction(pat, stat)
                lines.append(f"  NR vs R (interaction): n={it['n_nr']}/{it['n_r']}  MWU p={it['p']:.3g}  "
                             f"Cliff's delta {it['delta']:+.2f} [{it['lo']:+.2f}, {it['hi']:+.2f}]")
    (out / "report.md").write_text("\n".join(lines) + "\n")
    plot(results, out / "b7h4_contact.png")
    print("\n".join(lines))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
