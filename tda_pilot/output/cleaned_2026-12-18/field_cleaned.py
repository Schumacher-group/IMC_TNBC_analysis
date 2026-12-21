#!/usr/bin/env python
"""B7H4 field effect (Fig. 4B), published vs cleaned labels, from the finished 17 Dec run
tda_pilot/output/label_sensitivity_2026-12-17 (results/*.parquet, read only).

Exclusion score, B7H4+ fraction and per-patient medians via that folder's analyse.py
(itself following day2_b7h4_roi_level.py). Adds: patient-bootstrap CI for the per-patient
Spearman rho, partial Spearman controlling for CD8:tumour ratio at patient level, CD8 removal
by B7H4+ level, and the 20 random-removal controls. Renders the Fig. 4B field panel with
fig_b7h4_main.field_panel (unchanged) for published and cleaned labels.
Writes only to tda_pilot/output/cleaned_2026-12-18/.
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
TDA = HERE.parents[1]
LS = TDA / "output" / "label_sensitivity_2026-12-17"
sys.path.insert(0, str(TDA))
sys.path.insert(0, str(LS))
import analyse as A  # noqa: E402
import day2_b7h4_roi_level as roi  # noqa: E402
import fig_b7h4_main as fbm  # noqa: E402

NBOOT = 10000
TAGS = {"published (B=99)": "orig_B99", "cleaned rmS (B=99)": "rmS_B99",
        "published (B=19)": "orig_B19", "cleaned rmS (B=19)": "rmS_B19"}


def patient(d):
    return d.groupby(["pid", "resp"], as_index=False)[["b7h4_frac", "exclusion", "cd8_ratio"]].median()


def boot_ci(pat, seed=0):
    rng = np.random.default_rng(seed)
    x, y, n = pat.b7h4_frac.to_numpy(), pat.exclusion.to_numpy(), len(pat)
    r = np.empty(NBOOT)
    for i in range(NBOOT):
        k = rng.integers(0, n, n)
        r[i] = spearmanr(x[k], y[k])[0]
    return np.nanpercentile(r, [2.5, 97.5])


def main():
    base = A.base_table()
    rows, data = [], {}
    for label, tag in TAGS.items():
        d = A.scores(tag, base)
        data[tag] = d
        pat = patient(d)
        rho, p = spearmanr(pat.b7h4_frac, pat.exclusion)
        lo, hi = boot_ci(pat)
        prho, pp = roi.partial_spearman(pat.b7h4_frac, pat.exclusion, [pat.cd8_ratio])
        s = A.stats(d)
        rows.append({"labels": label, "tag": tag, "n_patient": len(pat), "n_roi": len(d),
                     "cd8_removed_frac": 1 - d.n_cd8.sum() / d.n_cd8_orig.sum(),
                     "pat_rho": rho, "pat_ci_lo": lo, "pat_ci_hi": hi, "pat_p": p,
                     "pat_partial_ratio_rho": prho, "pat_partial_ratio_p": pp,
                     "roi_partial_rho": s["roi_partial_rho"], "roi_partial_p": s["roi_partial_p"],
                     "roi_partial_ratio_rho": s["roi_partial_ratio_rho"],
                     "roi_partial_ratio_p": s["roi_partial_ratio_p"]})
    main_tab = pd.DataFrame(rows)
    main_tab.to_csv(HERE / "field_effect_stats.csv", index=False)

    # CD8 removal by B7H4+ level (rmS), ROIs split at the median and by tertile of B7H4+ fraction
    d = data["rmS_B99"].copy()
    d["removed"] = d.n_cd8_orig - d.n_cd8
    rem = []
    for name, grp in (("median split", pd.qcut(d.b7h4_frac, 2, labels=["low", "high"])),
                      ("tertiles", pd.qcut(d.b7h4_frac, 3, labels=["low", "mid", "high"]))):
        for g, q in d.groupby(grp, observed=True):
            rem.append({"split": name, "b7h4_group": g, "n_roi": len(q),
                        "b7h4_frac_range": f"{q.b7h4_frac.min():.2f}-{q.b7h4_frac.max():.2f}",
                        "cd8_removed_pooled": q.removed.sum() / q.n_cd8_orig.sum(),
                        "cd8_removed_roi_median": (q.removed / q.n_cd8_orig.clip(lower=1)).median()})
    rem = pd.DataFrame(rem)
    rr, rp = spearmanr(d.b7h4_frac, d.removed / d.n_cd8_orig.clip(lower=1))
    rem.to_csv(HERE / "cd8_removed_by_b7h4.csv", index=False)

    # random-removal control: same number of CD8 removed per ROI at random, B=19
    rnd = []
    for k in range(A.N_RAND):
        t = f"rand{k:02d}_B19"
        pat = patient(A.scores(t, base))
        r_, p_ = spearmanr(pat.b7h4_frac, pat.exclusion)
        pr_, _ = roi.partial_spearman(pat.b7h4_frac, pat.exclusion, [pat.cd8_ratio])
        rnd.append({"tag": t, "pat_rho": r_, "pat_p": p_, "pat_partial_ratio_rho": pr_})
    rnd = pd.DataFrame(rnd)
    rnd.to_csv(HERE / "random_removal_control.csv", index=False)

    # Fig. 4B field panel, unchanged function, new outputs
    fbm.OUT = HERE
    for tag, stem in (("orig_B99", "published"), ("rmS_B99", "cleaned_rmS")):
        roi.load = lambda tag=tag: data[tag]
        fbm.field_panel()
        shutil.move(HERE / "fig_b7h4_field.png", HERE / f"fig_b7h4_field_{stem}_2026-12-18.png")

    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(main_tab.round(4).to_string(index=False))
    print(rem.round(4).to_string(index=False))
    print(f"spearman(B7H4+ frac, CD8 removed frac) per ROI: rho={rr:+.3f} p={rp:.2g}")
    print(rnd.round(4).to_string(index=False))
    print("random rho: median", round(rnd.pat_rho.median(), 4), "range",
          round(rnd.pat_rho.min(), 4), round(rnd.pat_rho.max(), 4),
          "| partial median", round(rnd.pat_partial_ratio_rho.median(), 4),
          "range", round(rnd.pat_partial_ratio_rho.min(), 4), round(rnd.pat_partial_ratio_rho.max(), 4))


if __name__ == "__main__":
    main()
