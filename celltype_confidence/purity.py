#!/usr/bin/env python
"""Step 2: per-cell flags -> purity tables (aggregates only) and per-ROI CSV.

Writes output/purity_by_label.csv, output/purity_by_response.csv,
output/purity_by_batch.csv, output/per_roi_flagged.csv, output/purity.md,
output/purity_by_label.png, output/flag_vs_roi_size.png.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull
from scipy.stats import kruskal, spearmanr

import common as c

KEY = ["CD8 T cell", "Memory CD8 T cell", "NK/CD8", "Antigen presenting cell",
       "Memory CD4 T cell", "Monocyte", "Macrophage", "Regulatory T cell"]
FLAGS = ["flag_a30", "flag_a40", "flag_aS", "flag_b", "flag_c"]


def hull_area(g):
    try:
        return float(ConvexHull(g[["x", "y"]].to_numpy()).volume)
    except Exception:  # noqa: BLE001
        return np.nan


def main():
    df = c.load_cells()
    cuts = c.add_flags(df)
    rt = c.roi_table()
    df = df.merge(rt[["fov", "patient_id", "response", "sample_type", "stain_batch"]], on="fov")
    lines = ["# Purity of cell type labels\n",
             f"Cells: {len(df):,} in {df.fov.nunique()} ROIs (revision cohort, all timepoints).",
             f"Positivity cut-offs (p90 of non-immune reference): CD3 > {cuts['CD3']:.3f}, CD4 > {cuts['CD4']:.3f}.",
             f"Specificity-calibrated (a-spec) cut-offs (p95 in fibroblasts + endothelium): "
             f"Pan-keratin > {cuts['spec_Pan-keratin']:.3f}, E-Cadherin > {cuts['spec_E-Cadherin']:.3f}.\n"]

    # how selective are the thresholds? fraction of cancer and stromal cells above them
    ref = []
    for name, labs in (("cancer (4 labels)", c.CANCER), ("fibroblast + endothelium", c.STROMA)):
        s = df[df.label.isin(labs)]
        epi = np.maximum(s["Pan-keratin"], s["E-Cadherin"])
        ref.append(dict(group=name, n=len(s), above_030=(epi > 0.30).mean(), above_040=(epi > 0.40).mean(),
                        above_spec=((s["Pan-keratin"] > cuts["spec_Pan-keratin"])
                                    | (s["E-Cadherin"] > cuts["spec_E-Cadherin"])).mean()))
    ref = pd.DataFrame(ref)
    ref.to_csv(c.OUT / "threshold_reference.csv", index=False)

    # per label, all timepoints and pre only
    rows = []
    for scope, sub in (("all", df), ("pre", df[df.fov.isin(c.pre_cohort().fov)])):
        g = sub.groupby("label")
        t = g[FLAGS + ["flag_a40_keratin_only", "flag_b_notcd3cd4", "flag_b_b7h4"]].mean()
        t.insert(0, "n_cells", g.size())
        t.insert(0, "scope", scope)
        rows.append(t.reset_index())
    lab = pd.concat(rows, ignore_index=True)
    lab.to_csv(c.OUT / "purity_by_label.csv", index=False)

    pre = df[df.fov.isin(c.pre_cohort().fov)]
    by_resp = (pre[pre.label.isin(KEY)].groupby(["label", "response"])[FLAGS].mean()
               .reset_index())
    by_resp.to_csv(c.OUT / "purity_by_response.csv", index=False)
    by_batch = (df[df.label.isin(KEY)].groupby(["label", "stain_batch"])[FLAGS].mean()
                .reset_index())
    by_batch.to_csv(c.OUT / "purity_by_batch.csv", index=False)

    # per ROI
    nc = ~df.label.isin(c.CANCER + [c.UNASSIGNED])
    df["nc"] = nc
    df["is_cd8"] = df.label == "CD8 T cell"
    df["is_tum"] = df.label.isin(c.CANCER)
    agg = []
    for fov, g in df.groupby("fov", sort=False):
        ncg = g[g.nc]
        cd8 = g[g.is_cd8]
        agg.append(dict(
            fov=fov, n_cells=len(g), hull_area_um2=hull_area(g),
            n_noncancer=len(ncg),
            frac_noncancer_flag_a30=ncg.flag_a30.mean(), frac_noncancer_flag_a40=ncg.flag_a40.mean(),
            frac_noncancer_flag_aS=ncg.flag_aS.mean(),
            frac_allcells_flag_any40=g.flag_any40.mean(), frac_allcells_flag_anyS=g.flag_anyS.mean(),
            n_cd8=len(cd8), frac_cd8_flag_a40=cd8.flag_a40.mean() if len(cd8) else np.nan,
            frac_cd8_flag_aS=cd8.flag_aS.mean() if len(cd8) else np.nan,
            frac_cd8_of_cells=g.is_cd8.mean(), frac_tumour_of_cells=g.is_tum.mean(),
            median_keratin_allcells=g["Pan-keratin"].median(),
            median_keratin_cancer=g.loc[g.is_tum, "Pan-keratin"].median(),
        ))
    roi = pd.DataFrame(agg).merge(rt, on="fov")
    roi["density_per_mm2"] = roi.n_cells / roi.hull_area_um2 * 1e6
    roi = roi.sort_values("frac_noncancer_flag_a40", ascending=False)
    roi.to_csv(c.OUT / "per_roi_flagged.csv", index=False)

    def pct(col, v):
        return 100 * (roi[col] < v).mean()

    lines.append("## Threshold selectivity\n")
    lines.append(ref.to_markdown(index=False, floatfmt=".3f"))
    lines.append("\n## Per label (all 808 ROIs)\n")
    show = lab[lab.scope == "all"].drop(columns="scope").sort_values("flag_a40", ascending=False)
    lines.append(show.to_markdown(index=False, floatfmt=".3f"))

    lines.append("\n## Example ROIs against the cohort (808 ROIs)\n")
    ex = roi[roi.fov.str.startswith("Leap034") | (roi.fov == "Leap032_9")].copy()
    ex["n_cells_pctile"] = ex.n_cells.map(lambda v: pct("n_cells", v))
    ex["area_pctile"] = ex.hull_area_um2.map(lambda v: pct("hull_area_um2", v))
    ex["flag_a40_pctile"] = ex.frac_noncancer_flag_a40.map(lambda v: pct("frac_noncancer_flag_a40", v))
    ex["flag_aS_pctile"] = ex.frac_noncancer_flag_aS.map(lambda v: pct("frac_noncancer_flag_aS", v))
    cols = ["fov", "sample_type", "response", "stain_batch", "n_cells", "n_cells_pctile", "hull_area_um2",
            "area_pctile", "frac_cd8_of_cells", "frac_tumour_of_cells", "frac_cd8_flag_a40", "frac_cd8_flag_aS",
            "frac_noncancer_flag_a40", "flag_a40_pctile", "frac_noncancer_flag_aS", "flag_aS_pctile",
            "median_keratin_allcells", "median_keratin_cancer"]
    ex[cols].to_csv(c.OUT / "example_rois.csv", index=False)
    lines.append(ex[cols].to_markdown(index=False, floatfmt=".3g"))
    lines.append(f"\nCohort medians: n_cells {roi.n_cells.median():.0f} (IQR {roi.n_cells.quantile(.25):.0f}-"
                 f"{roi.n_cells.quantile(.75):.0f}); hull area {roi.hull_area_um2.median():.3g} um2; "
                 f"non-cancer flag a40 {roi.frac_noncancer_flag_a40.median():.3f}, aS {roi.frac_noncancer_flag_aS.median():.3f}; "
                 f"CD8 fraction of cells {roi.frac_cd8_of_cells.median():.3f}.")

    lines.append("\n## Do flags concentrate in batches or small ROIs?\n")
    for col in ("frac_noncancer_flag_a40", "frac_noncancer_flag_aS"):
        r1 = spearmanr(roi.n_cells, roi[col])
        r2 = spearmanr(roi.hull_area_um2, roi[col], nan_policy="omit")
        groups = [g[col].dropna() for _, g in roi.groupby("stain_batch")]
        kw = kruskal(*groups)
        lines.append(f"- {col}: Spearman vs n_cells rho={r1.statistic:+.2f} (p={r1.pvalue:.2g}); "
                     f"vs hull area rho={r2.statistic:+.2f} (p={r2.pvalue:.2g}); "
                     f"Kruskal-Wallis across batches p={kw.pvalue:.2g}")
    bt = roi.groupby("stain_batch").agg(
        n_roi=("fov", "size"), n_patients=("patient_id", "nunique"),
        median_n_cells=("n_cells", "median"),
        median_flag_a40=("frac_noncancer_flag_a40", "median"),
        median_flag_aS=("frac_noncancer_flag_aS", "median"),
        median_cd8_flag_aS=("frac_cd8_flag_aS", "median"))
    bt.to_csv(c.OUT / "per_batch_roi_summary.csv")
    lines.append("\nPer staining batch (ROI medians):\n")
    lines.append(bt.to_markdown(floatfmt=".3f"))
    cell_bt = (df[df.nc].groupby("stain_batch")[["flag_a30", "flag_a40", "flag_aS"]].mean())
    lines.append("\nPer staining batch, pooled over non-cancer cells:\n")
    lines.append(cell_bt.to_markdown(floatfmt=".3f"))
    small = roi.n_cells < roi.n_cells.quantile(0.10)
    lines.append(f"\nSmallest 10% of ROIs (< {roi.n_cells.quantile(.10):.0f} cells): median non-cancer flag a40 "
                 f"{roi.loc[small, 'frac_noncancer_flag_a40'].median():.3f}, aS {roi.loc[small, 'frac_noncancer_flag_aS'].median():.3f} "
                 f"vs other ROIs {roi.loc[~small, 'frac_noncancer_flag_a40'].median():.3f}, "
                 f"{roi.loc[~small, 'frac_noncancer_flag_aS'].median():.3f}.")
    (c.OUT / "purity.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    # figures
    fig, ax = plt.subplots(figsize=(9, 5))
    s = show.set_index("label")[["flag_aS", "flag_a40", "flag_a30"]].drop(c.CANCER)
    s = s.sort_values("flag_aS")
    s.plot.barh(ax=ax, color=["#4c72b0", "#dd8452", "#c44e52"], width=0.8)
    ax.set_xlabel("fraction of cells flagged (epithelial signal, criterion a)")
    ax.legend(["stroma-calibrated cut-offs", "> 0.40", "> 0.30"], frameon=False, fontsize=8)
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(c.OUT / "purity_by_label.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, col, lab_ in zip(axes, ("frac_noncancer_flag_a40", "frac_noncancer_flag_aS"),
                             ("> 0.40", "stroma-calibrated")):
        sc = ax.scatter(roi.n_cells, roi[col], c=roi.stain_batch.astype(int), cmap="tab10", s=8, alpha=0.7)
        e = roi[roi.fov.str.startswith("Leap034") | (roi.fov == "Leap032_9")]
        ax.scatter(e.n_cells, e[col], facecolors="none", edgecolors="k", s=40, label="Leap034, Leap032_9")
        ax.set_xscale("log")
        ax.set_xlabel("cells per ROI")
        ax.set_ylabel(f"fraction of non-cancer cells flagged ({lab_})")
        ax.legend(frameon=False, fontsize=8)
    fig.colorbar(sc, ax=axes, label="staining batch")
    fig.savefig(c.OUT / "flag_vs_roi_size.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
