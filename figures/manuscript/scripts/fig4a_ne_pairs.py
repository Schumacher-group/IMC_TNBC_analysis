#!/usr/bin/env python
"""Fig. 4A (revision): neighbourhood enrichment, responders vs non-responders.

Pairs are fixed in advance from the cited literature rather than picked from
our own p-values, and the BH correction runs within this set only. The full
all-pairs picture is the Fig. S4-2 heatmap.

    CORE (agreed 18 Dec 2026)
      CD8 T cell      - Cancer cell     stromal vs intratumoural CD8 (Loi 2019; X. Q. Wang 2023)
      NK/CD8          - Cancer cell     cytotoxic (granzyme B) contact with tumour (X. Q. Wang 2023)
      Macrophage M2   - CD8 T cell      TAMs restrict CD8 function (Tharp 2024)
      Macrophage M1   - CD8 T cell      same hypothesis, for the bulk macrophage label
                                        (CD163 and HLA below the Table S1 cut-offs; the
                                        CD163-high M2 cluster is only 0.2% of cells)
      Fibroblast      - Macrophage M2   fibroblast-driven M2 polarisation (Z. Liu 2024)
      Fibroblast      - CD8 T cell      fibrotic, CD8-exhausted poor-prognosis TME (Mukund 2025)
    SMART candidates (Wall 2025), left out of the figure (18 Dec 2026): not
    significant, and the B cell + HLA label was judged not resolvable
      B cell + HLA    - Cancer cell     TIME2 B-cell niches beside tumour epithelium
      B cell + HLA    - Memory CD4 T cell   B-cell / CD4 T-cell niches (TIME2, TIME4)

Data: the stored per-ROI squidpy z-score matrices
(CellTable_CleanCohort/neighbours_matrix_pretreatment.pkl, the source of the
published Fig. 4A), restricted to the 593 pre-treatment ROIs of the 808-ROI
revision cohort. Per patient (Patient_ID), the mean z over the ROIs in which
both cell types occur. A patient with no such ROI is left out of that pair
(the published notebook set it to 0). Two-sided Mann-Whitney U, Cliff's delta
(non-responder minus responder), BH within the plotted set.

Usage:
    python fig4a_ne_pairs.py                    # core pairs (the figure)
    python fig4a_ne_pairs.py --smart both       # sensitivity: add the SMART pairs
"""
import argparse
import pickle

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu

import revision_cohort as rc

CORE = {
    "cd8_cancer": ("CD8 T cell", "Cancer cell"),
    "nkcd8_cancer": ("NK/CD8", "Cancer cell"),
    "m2_cd8": ("Macrophage M2", "CD8 T cell"),
    "m1_cd8": ("Macrophage M1", "CD8 T cell"),
    "fibro_m2": ("Fibroblast", "Macrophage M2"),
    "fibro_cd8": ("Fibroblast", "CD8 T cell"),
}
SMART = {
    "bcell_cancer": ("B cell + HLA", "Cancer cell"),
    "bcell_cd4": ("B cell + HLA", "Memory CD4 T cell"),
}
DISPLAY = {"B cell + HLA": "B cell", "Macrophage M2": "M2 macrophage", "Macrophage M1": "M1 macrophage",
           "Memory CD4 T cell": "Memory CD4 T", "CD8 T cell": "CD8 T"}


def per_patient(ne: dict, rois: pd.DataFrame, a: str, b: str) -> pd.DataFrame:
    rows = []
    for fov in rois.fov:
        m = ne[fov]
        if a in m.index and b in m.columns:
            z = m.loc[a, b]
            rows.append((fov, 0.0 if pd.isna(z) else float(z)))
    z = pd.DataFrame(rows, columns=["fov", "z"]).merge(rois, on="fov")
    return z.groupby(["patient_id", "response"], as_index=False).z.mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smart", default="none", choices=["both", "none", *SMART])
    args = ap.parse_args()

    pairs = dict(CORE)
    if args.smart == "both":
        pairs.update(SMART)
    elif args.smart != "none":
        pairs[args.smart] = SMART[args.smart]

    with open(rc.NE_PRE, "rb") as fh:
        ne = pickle.load(fh)
    rois = rc.roi_table(ne.keys())
    rois = rois[rois.sample_type == "pre"].reset_index(drop=True)
    rc.check(rois, "pre")

    data, stats = [], []
    for key, (a, b) in pairs.items():
        pp = per_patient(ne, rois, a, b)
        nr = pp.loc[pp.response == "Non-Responder", "z"].to_numpy()
        r = pp.loc[pp.response == "Responder", "z"].to_numpy()
        u, p = mannwhitneyu(nr, r, alternative="two-sided")
        stats.append({"key": key, "a": a, "b": b, "set": "SMART" if key in SMART else "core",
                      "n_NR": len(nr), "n_R": len(r),
                      "median_NR": np.median(nr), "median_R": np.median(r),
                      "U": u, "p": p, "cliffs_delta_NR_minus_R": rc.cliffs_delta(nr, r)})
        pp["pair"] = f"{DISPLAY.get(a, a)}\n{DISPLAY.get(b, b)}"
        data.append(pp)
    stats = pd.DataFrame(stats)
    stats["q_BH"] = rc.bh(stats.p)
    data = pd.concat(data, ignore_index=True)

    tag = f"fig4a_ne_pairs_smart-{args.smart}"
    rc.OUT.mkdir(parents=True, exist_ok=True)
    stats.to_csv(rc.OUT / f"{tag}_stats.csv", index=False)
    data.to_csv(rc.OUT / f"{tag}_per_patient.csv", index=False)

    order = list(dict.fromkeys(data.pair))
    hue_order = ["Responder", "Non-Responder"]
    fig, ax = plt.subplots(figsize=(1.6 * len(order) + 1, 4))
    sns.violinplot(data=data, x="pair", y="z", hue="response", order=order,
                   hue_order=hue_order, palette=rc.PALETTE_RESPONSE, inner=None,
                   cut=0, saturation=1, linewidth=0.8, ax=ax)
    for c in ax.collections:
        c.set_alpha(0.35)
    sns.stripplot(data=data, x="pair", y="z", hue="response", order=order,
                  hue_order=hue_order, palette=rc.PALETTE_RESPONSE, dodge=True,
                  size=3, jitter=0.15, ax=ax, legend=False)
    ax.axhline(0, color="grey", lw=0.6, ls="--")
    ymax = data.z.max()
    for i, row in stats.iterrows():
        ax.text(i, ymax * 1.05 + 0.5, f"q = {row.q_BH:.2g}", ha="center", va="bottom", fontsize=8)
    ax.set_xlabel("")
    ax.set_ylabel("Neighbourhood enrichment (z-score)\nmean over each patient's ROIs")
    ax.legend(title="", frameon=False, loc="lower left")
    sns.despine(ax=ax)
    rc.save(fig, tag)

    n = rois.groupby("response").patient_id.nunique()
    print(f"cohort: {len(rois)} pre-treatment ROIs, {rois.patient_id.nunique()} patients "
          f"({n.get('Non-Responder', 0)} NR, {n.get('Responder', 0)} R)")
    with pd.option_context("display.width", 200, "display.precision", 3):
        print(stats.drop(columns=["key"]).to_string(index=False))
    print(f"written to {rc.OUT}/{tag}.png/.pdf and _stats.csv")


if __name__ == "__main__":
    main()
