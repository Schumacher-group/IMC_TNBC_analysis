#!/usr/bin/env python
"""Review figure: NK/CD8 contact O/E (20 um) with B7H4+ vs B7H4- cancer cells, per patient,
pre-treatment primary cohort (593 ROIs). Published labels: values read from
output/b7h4_2026-12-17/per_patient_NK_CD8.csv (b7h4_contact.py, unchanged). Cleaned labels:
the same roi_counts/per_patient/paired_test functions, imported, on lab_rmS
(celltype_confidence/data/scenario_labels.parquet, joined on fov, x, y). Also counts of
Macrophage (manuscript M1) and Macrophage M2 cells per ROI and per patient.
Writes ../celltype_confidence/output/nkcd8_b7h4_contact_2026-12-20.{png,pdf} and _stats.csv,
_macrophage_counts.csv. Changes no existing file."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import b7h4_contact as bc
import cohort_pre

OUT = bc.HERE.parent / "celltype_confidence" / "output"
STEM = "nkcd8_b7h4_contact_2026-12-20"
COL = {"Responder": "darkgreen", "Non-Responder": "maroon"}


def main():
    meta = cohort_pre.select("primary").rename(columns={"roi_id": "fov"})
    cells = pd.read_parquet(cohort_pre.CACHE)
    cells = cells[cells.fov.isin(meta.fov)].copy()
    xy64 = cells[["x", "y"]].copy()
    cells[["x", "y"]] = cells[["x", "y"]].astype("float32")  # scenario_labels stores float32
    sl = pd.read_parquet(bc.HERE.parent / "celltype_confidence" / "data" / "scenario_labels.parquet",
                         columns=["fov", "x", "y", "lab_orig", "lab_rmS"])
    sl = sl[sl.fov.isin(meta.fov)]
    m = cells.merge(sl, on=["fov", "x", "y"], how="left", validate="one_to_one")
    assert m.lab_orig.notna().all() and (m.lab_orig == m.celltype).all()
    m[["x", "y"]] = xy64.to_numpy()  # back to the cache's float64 coordinates

    pub = pd.read_csv(bc.HERE / "output" / "b7h4_2026-12-17" / "per_patient_NK_CD8.csv")
    cl_cells = m[m.lab_rmS.notna()][["fov", "x", "y", "lab_rmS"]].rename(columns={"lab_rmS": "celltype"})
    roi_ok, cln = bc.per_patient(bc.roi_counts(cl_cells, bc.EFFECTORS["NK/CD8"]), meta)

    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.6), sharey=True)
    for ax, (name, pat) in zip(axes, (("Published labels", pub), ("Cleaned labels (rmS)", cln))):
        rng = np.random.default_rng(bc.SEED)
        for grp in ("pooled", "Responder", "Non-Responder"):
            q = pat if grp == "pooled" else pat[pat.response == grp]
            t = bc.paired_test(q.d_oe, rng)
            rows.append({"labels": name, "group": grp, "n_patients": t["n"],
                         "median_oe_pos": q.oe_pos.median(), "median_oe_neg": q.oe_neg.median(),
                         "median_ratio": 2 ** t["median"], "wilcoxon_p": t["p"],
                         "rank_biserial": t["rbc"], "rb_ci_lo": t["lo"], "rb_ci_hi": t["hi"]})
        pooled = rows[-3]
        for _, r in pat.iterrows():
            ax.plot([0, 1], [r.oe_neg, r.oe_pos], color=COL[r.response], alpha=0.45, lw=0.9)
            ax.scatter([0, 1], [r.oe_neg, r.oe_pos], color=COL[r.response], s=12, alpha=0.7, zorder=3)
        ax.plot([0, 1], [pat.oe_neg.median(), pat.oe_pos.median()], color="black", lw=2.5, zorder=4)
        ax.axhline(1, color="grey", ls="--", lw=0.7)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["B7-H4− cancer", "B7-H4+ cancer"])
        ax.set_xlim(-0.3, 1.3)
        ax.set_title(f"{name}\n{len(pat)} patients, Wilcoxon p = {pooled['wilcoxon_p']:.1e}, "
                     f"r = {pooled['rank_biserial']:+.2f}", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("NK/CD8 contact with cancer subtype\nobserved / expected within 20 µm")
    axes[1].legend(handles=[plt.Line2D([], [], color=c, label=k) for k, c in COL.items()] +
                   [plt.Line2D([], [], color="black", lw=2.5, label="median")],
                   frameon=False, fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / f"{STEM}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / f"{STEM}.pdf", bbox_inches="tight")
    st = pd.DataFrame(rows)
    st.to_csv(OUT / f"{STEM}_stats.csv", index=False)

    # macrophage counts, published labels, 593 pre-treatment ROIs
    mac = []
    roi = m.groupby("fov").celltype.value_counts().unstack(fill_value=0)
    roi = roi.reindex(meta.fov, fill_value=0)
    pid = meta.set_index("fov").patient_id
    for ct, lab in (("Macrophage", "Macrophage M1 (cell table 'Macrophage')"), ("Macrophage M2", "Macrophage M2")):
        v = roi[ct]
        pp = v.groupby(pid).sum()
        mac.append({"cell type": lab, "total cells": int(v.sum()),
                    "share of all cells": v.sum() / roi.values.sum(),
                    "median per ROI": v.median(), "IQR per ROI": f"{v.quantile(.25):.0f}-{v.quantile(.75):.0f}",
                    "ROIs with 0": int((v == 0).sum()), "ROIs with <10": int((v < 10).sum()),
                    "n ROIs": len(v), "median per patient": pp.median(),
                    "patients with 0": int((pp == 0).sum()), "patients with <50": int((pp < 50).sum())})
    mac = pd.DataFrame(mac)
    mac.to_csv(OUT / f"{STEM}_macrophage_counts.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.precision", 4):
        print(st.to_string(index=False)); print(f"cleaned ROIs passing inclusion: {len(roi_ok)}")
        print(mac.to_string(index=False))


if __name__ == "__main__":
    main()
