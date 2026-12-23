#!/usr/bin/env python
"""Fig. S4-4: NK/CD8 cells sit less often next to B7-H4+ than B7-H4- cancer cells.

Pre-treatment primary cohort (593 ROIs, 62 patients). Per patient, contact
observed / expected within 20 um of an effector cell and a cancer cell of each
subtype, with the expectation from randomly relabelling B7-H4+/- among that
ROI's cancer cells (positions fixed); ROI counts are summed per patient before
the ratio (b7h4_contact.py, unchanged).

  A  NK/CD8, original labels  (values from output/b7h4_2026-12-17/per_patient_NK_CD8.csv)
  B  NK/CD8, cleaned labels (lab_rmS, flagged cells removed; as in nkcd8_b7h4_review.py)
  C  CD8 T cell, original labels: the same comparison as a control
     (values from output/b7h4_2026-12-17/per_patient_CD8.csv)

Tests per panel: Wilcoxon signed-rank over patients of log2(O/E B7-H4+) - log2(O/E B7-H4-),
matched-pairs rank-biserial r with patient bootstrap 95% CI (b7h4_contact.paired_test, seed 0
per panel); NR vs R interaction: Mann-Whitney U with Cliff's delta (b7h4_contact.interaction).
Writes ../celltype_confidence/output/fig_s4-4_2026-12-23.{png,pdf} and _stats.csv.
Changes no existing file.
As fig_s4_4.py (21 Dec 2026) with "published labels" worded "original labels"; values unchanged."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import b7h4_contact as bc
import cohort_pre

OUT = bc.HERE.parent / "celltype_confidence" / "output"
STEM = "fig_s4-4_2026-12-23"
COL = {"Responder": "darkgreen", "Non-Responder": "maroon"}
SRC = bc.HERE / "output" / "b7h4_2026-12-17"


def cleaned_nkcd8(meta):
    cells = pd.read_parquet(cohort_pre.CACHE)
    cells = cells[cells.fov.isin(meta.fov)].copy()
    xy64 = cells[["x", "y"]].copy()
    cells[["x", "y"]] = cells[["x", "y"]].astype("float32")  # scenario_labels stores float32
    sl = pd.read_parquet(bc.HERE.parent / "celltype_confidence" / "data" / "scenario_labels.parquet",
                         columns=["fov", "x", "y", "lab_orig", "lab_rmS"])
    sl = sl[sl.fov.isin(meta.fov)]
    m = cells.merge(sl, on=["fov", "x", "y"], how="left", validate="one_to_one")
    assert m.lab_orig.notna().all() and (m.lab_orig == m.celltype).all()
    m[["x", "y"]] = xy64.to_numpy()
    cl = m[m.lab_rmS.notna()][["fov", "x", "y", "lab_rmS"]].rename(columns={"lab_rmS": "celltype"})
    return bc.per_patient(bc.roi_counts(cl, bc.EFFECTORS["NK/CD8"]), meta)


def main():
    meta = cohort_pre.select("primary").rename(columns={"roi_id": "fov"})
    roi_cl, cln = cleaned_nkcd8(meta)
    panels = [
        ("A", "NK/CD8, original labels", "NK/CD8", pub := pd.read_csv(SRC / "per_patient_NK_CD8.csv"),
         int(pub.n_roi.sum())),
        ("B", "NK/CD8, cleaned labels", "NK/CD8", cln, len(roi_cl)),
        ("C", "CD8 T cell, original labels", "CD8 T cell",
         cd8 := pd.read_csv(SRC / "per_patient_CD8.csv"), int(cd8.n_roi.sum())),
    ]
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
                         "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.0), sharey=True)
    rows = []
    for ax, (letter, title, eff, pat, n_roi) in zip(axes, panels):
        rng = np.random.default_rng(bc.SEED)
        for grp in ("pooled", "Responder", "Non-Responder"):
            q = pat if grp == "pooled" else pat[pat.response == grp]
            t = bc.paired_test(q.d_oe, rng)
            rows.append({"panel": letter, "effector": eff, "labels": title.split(", ")[1], "group": grp,
                         "n_patients": t["n"], "n_rois": int(q.n_roi.sum()),
                         "median_oe_pos": q.oe_pos.median(), "median_oe_neg": q.oe_neg.median(),
                         "median_ratio": 2 ** t["median"], "wilcoxon_p": t["p"],
                         "rank_biserial": t["rbc"], "rb_ci_lo": t["lo"], "rb_ci_hi": t["hi"]})
        it = bc.interaction(pat, "d_oe")
        rows.append({"panel": letter, "effector": eff, "labels": title.split(", ")[1],
                     "group": "NR vs R (Mann-Whitney)", "n_patients": it["n_nr"] + it["n_r"],
                     "n_rois": n_roi, "mwu_p": it["p"], "cliffs_delta": it["delta"],
                     "delta_ci_lo": it["lo"], "delta_ci_hi": it["hi"]})
        pooled = rows[-4]
        for _, r in pat.iterrows():
            ax.plot([0, 1], [r.oe_neg, r.oe_pos], color=COL[r.response], alpha=0.4, lw=0.7)
            ax.scatter([0, 1], [r.oe_neg, r.oe_pos], color=COL[r.response], s=7, alpha=0.7,
                       zorder=3, linewidths=0)
        ax.plot([0, 1], [pat.oe_neg.median(), pat.oe_pos.median()], color="black", lw=2.2, zorder=4)
        ax.axhline(1, color="grey", ls="--", lw=0.6)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["B7-H4\u2212\ncancer cells", "B7-H4+\ncancer cells"])
        ax.set_xlim(-0.3, 1.3)
        p = pooled["wilcoxon_p"]
        ax.set_title(f"{title}\n{pooled['n_patients']} patients, {n_roi} ROIs\n"
                     f"ratio {pooled['median_ratio']:.2f}, p = {(f'{p:.1e}' if p < 0.001 else f'{p:.2f}')}, r = {pooled['rank_biserial']:+.2f}")
        ax.text(-0.2, 1.30, letter, transform=ax.transAxes, fontsize=11, fontweight="bold",
                va="top", ha="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("Contact with cancer cells within 20 \u00b5m\n(observed / expected)")
    axes[2].legend(handles=[plt.Line2D([], [], color=c, label=k) for k, c in COL.items()] +
                   [plt.Line2D([], [], color="black", lw=2.2, label="Median")],
                   frameon=False, fontsize=7, loc="upper right")
    fig.tight_layout(w_pad=1.2)
    fig.savefig(OUT / f"{STEM}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / f"{STEM}.pdf", bbox_inches="tight")
    st = pd.DataFrame(rows)
    st.to_csv(OUT / f"{STEM}_stats.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.precision", 4):
        print(st.to_string(index=False))


if __name__ == "__main__":
    main()
