"""Step 0: reuse the existing squidpy neighbourhood enrichment.

Extracts, for pre-treatment revision-cohort ROIs only:
  * z-score for (CD8 T cell, Cancer cell)
  * z-score for (CD8 T cell, CD8 T cell) self-enrichment

and reports, per ROI, the correlation between each z-score and total cell count
-- i.e. whether z-score magnitude is being driven by ROI size, which is the main
reason to prefer the fixed-radius ratio score in steps 1-4.

No merged-tumour z-score is produced. The pickle stores per-ROI matrices over
the raw 4-way cancer split, and permutation z-scores are not linearly
combinable, so a weighted mean over the four cancer labels would be a number
with no defined meaning. The contrast of interest -- CD8-cancer against CD8-CD8
self-enrichment -- does not require merging. If a merged z-score turns out to be
necessary, NE must be re-run properly.

What the source graph actually is
---------------------------------
The pickle was built with sq.gr.spatial_neighbors(coord_type='grid'), which is
NOT a lattice construction and NOT a plain 6-NN graph. squidpy's _build_grid
calls _build_connectivity(..., neigh_correct=True): a 6-nearest-neighbour graph,
then every edge at >= 1.3 x the ROI-wide median kNN distance is pruned. The
effective radius therefore floats with local cell density (measured 13.8-20.4 um
across five pre-treatment ROIs, retaining 65-85% of edges). Methods text must
describe it that way. This is verified empirically by --verify-graph.
"""

import argparse
import pickle
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import cohort_pre
import statsutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NE_PICKLE = ROOT / "CellTable_CleanCohort" / "neighbours_matrix_pretreatment.pkl"
OUTDIR = HERE / "output" / "2026-08-05"

CD8 = "CD8 T cell"
CANCER = "Cancer cell"

PAIRS = {
    "z_cd8_cancer": (CD8, CANCER),
    "z_cd8_cd8": (CD8, CD8),
}


def reconcile(ne_keys: set[str], cohort_rois: set[str]) -> str:
    """Account for every key in the pickle. Nothing may be left unexplained."""
    extra = ne_keys - cohort_rois
    missing = cohort_rois - ne_keys
    leap149 = {r for r in extra if cohort_pre.leap_id(r) == "LEAP149"}
    excluded = extra & cohort_pre.EXCLUDED_ROIS
    unexplained = extra - leap149 - excluded

    lines = [
        "NE pickle reconciliation",
        f"  {len(ne_keys):>4}  keys in neighbours_matrix_pretreatment.pkl",
        f"  {-len(leap149):>4}  LEAP149 pre-treatment ROIs (patient exclusion; "
        f"LEAP150 is 'mid-early', contributes 0)",
        f"  {-len(excluded):>4}  revision-excluded ROIs that are pre-treatment "
        f"{sorted(excluded)}",
        f"        (Leap094_7 is the 5th exclusion but is post-treatment)",
        f"  {len(ne_keys) - len(leap149) - len(excluded):>4}  = cohort ROIs with NE available",
        f"  {len(cohort_rois):>4}  ROIs in the primary cohort",
        f"  {len(missing):>4}  cohort ROIs MISSING from the pickle",
        f"  {len(unexplained):>4}  pickle keys UNEXPLAINED",
    ]
    if unexplained:
        lines.append(f"  UNEXPLAINED KEYS: {sorted(unexplained)}")
    if missing:
        lines.append(f"  MISSING ROIS: {sorted(missing)}")
    return "\n".join(lines)


def extract_z(ne: dict, rois: list[str]) -> pd.DataFrame:
    """Per-ROI z-scores for the pairs of interest.

    Absent labels and +-inf become NaN and are counted. The source notebook
    zero-filled both, which conflates 'this cell type was absent' with 'present
    but not enriched' -- a zero is a real, interpretable z-score and must not be
    invented.
    """
    rows = []
    for roi in rois:
        mat = ne.get(roi)
        row = {"roi_id": roi, "ne_available": mat is not None}
        for name, (a, b) in PAIRS.items():
            val = np.nan
            if mat is not None and a in mat.index and b in mat.columns:
                val = mat.loc[a, b]
            row[name] = np.nan if not np.isfinite(val) else float(val)
        row["has_cd8_label"] = bool(mat is not None and CD8 in mat.index)
        row["has_cancer_label"] = bool(mat is not None and CANCER in mat.index)
        rows.append(row)
    return pd.DataFrame(rows)


def verify_graph(cells: pd.DataFrame, rois: list[str], n: int = 5) -> str:
    """Empirically characterise what coord_type='grid' builds on this data."""
    from sklearn.neighbors import NearestNeighbors
    import anndata as ad
    import squidpy as sq

    lines = [
        f"coord_type='grid' verification (squidpy {sq.__version__})",
        f"  {'ROI':<16}{'n':>7}{'medKNN':>9}{'cutoff':>9}{'kept':>8}"
        f"{'mean_deg':>10}{'isolated':>10}",
    ]
    for roi in rois[:n]:
        g = cells[cells.fov == roi]
        coords = g[["y", "x"]].to_numpy(float)
        tree = NearestNeighbors(n_neighbors=6, metric="euclidean").fit(coords)
        d, _ = tree.kneighbors()
        dd = d.reshape(-1)
        cutoff = np.median(dd) * 1.3
        a = ad.AnnData(np.zeros((len(coords), 1)), obsm={"spatial": coords})
        sq.gr.spatial_neighbors(a, coord_type="grid")
        deg = np.asarray((a.obsp["spatial_connectivities"] > 0).sum(1)).ravel()
        lines.append(
            f"  {roi:<16}{len(coords):>7}{np.median(dd):>9.2f}{cutoff:>9.2f}"
            f"{(dd < cutoff).mean() * 100:>7.1f}%{deg.mean():>10.2f}"
            f"{(deg == 0).mean() * 100:>9.1f}%"
        )
    lines.append(
        "  => 6-NN graph pruned at 1.3 x ROI-median kNN distance: a per-ROI\n"
        "     density-adaptive radius, not a lattice and not a plain 6-NN graph."
    )
    return "\n".join(lines)


def dotplot(per_patient: pd.DataFrame, path: Path) -> None:
    """Two-panel per-patient dot plot, Fig S5-2 style.

    One point per patient. Fig S5-2 points are ROI means; these are ROI medians,
    matching the aggregation the spec mandates for the statistics.
    """
    order = ["Responder", "Non-Responder"]
    panels = [
        ("z_cd8_cancer", "CD8 T cell x Cancer cell"),
        ("z_cd8_cd8", "CD8 T cell x CD8 T cell (self)"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.5), sharex=True)
    rng = np.random.default_rng(statsutil.SEED)
    for ax, (col, title) in zip(axes, panels):
        for i, grp in enumerate(order):
            v = per_patient.loc[per_patient.response == grp, col].dropna()
            ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=26,
                       color=statsutil.PALETTE_PRE[grp], alpha=0.75,
                       edgecolor="none", zorder=3)
            if len(v):
                ax.hlines(np.median(v), i - 0.28, i + 0.28,
                          color="black", lw=2, zorder=4)
        ax.axhline(0, color="grey", lw=0.8, ls="--", zorder=1)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order)
        ax.set_title(title, fontsize=10)
        ax.set_ylabel("NE z-score (patient median across ROIs)")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Step 0: existing squidpy neighbourhood enrichment, "
                 "pre-treatment", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=600, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", default="primary",
                    choices=["primary", "sensitivity"])
    ap.add_argument("--verify-graph", action="store_true",
                    help="empirically characterise the coord_type='grid' graph")
    args = ap.parse_args()

    OUTDIR.mkdir(parents=True, exist_ok=True)
    report = []

    def emit(s):
        print(s)
        report.append(s)

    cohort_pre.build_cache()
    sel = cohort_pre.select(args.cohort)
    emit(cohort_pre.summarise(sel, args.cohort))
    emit("")

    with open(NE_PICKLE, "rb") as fh:
        ne = pickle.load(fh)
    emit(reconcile(set(ne), set(sel.roi_id)))
    emit("")

    cells = pd.read_parquet(cohort_pre.CACHE)
    import celltypes
    celltypes.validate(cells.celltype.unique())
    emit(celltypes.describe())
    emit("")

    if args.verify_graph:
        emit(verify_graph(cells, list(sel.roi_id)))
        emit("")

    per_roi = extract_z(ne, list(sel.roi_id))
    counts = (cells[cells.fov.isin(sel.roi_id)]
              .groupby("fov").size().rename("n_cells_total"))
    per_roi = (per_roi.merge(counts, left_on="roi_id", right_index=True, how="left")
                      .merge(sel, on="roi_id", how="left"))

    n_missing_cd8 = int((~per_roi.has_cd8_label).sum())
    emit(f"ROIs lacking a {CD8!r} label in the NE matrix: {n_missing_cd8}")
    emit(f"ROIs lacking a {CANCER!r} label: {int((~per_roi.has_cancer_label).sum())}")
    for col in PAIRS:
        emit(f"  {col}: {int(per_roi[col].notna().sum())} of {len(per_roi)} ROIs usable "
             f"({int(per_roi[col].isna().sum())} NaN)")
    emit("")

    # Size dependence: does z-score magnitude track ROI size?
    emit("Per-ROI correlation of z-score with total cell count (Spearman)")
    for col in PAIRS:
        rho, p, n = statsutil.spearman(per_roi[col], per_roi.n_cells_total)
        emit(f"  {col:<16} rho = {rho:+.3f}, p = {p:.3g}, n = {n}")
        rho_a, p_a, n_a = statsutil.spearman(per_roi[col].abs(), per_roi.n_cells_total)
        emit(f"  {col + ' |z|':<16} rho = {rho_a:+.3f}, p = {p_a:.3g}, n = {n_a}")
    emit("")

    per_patient = (per_roi.groupby(["patient_id", "response"])[list(PAIRS)]
                   .median().reset_index())
    n_roi = per_roi.groupby("patient_id").size().rename("n_roi")
    per_patient = per_patient.merge(n_roi, left_on="patient_id", right_index=True)

    emit(f"Patient-level comparison (median across ROIs), n = {len(per_patient)} patients")
    emit(f"Directional prediction: {statsutil.PREDICTED_HIGHER} higher "
         f"(from the cross-PCF)")
    for col, label in [("z_cd8_cancer", "CD8 T cell x Cancer cell"),
                       ("z_cd8_cd8", "CD8 T cell x CD8 T cell (self-enrichment)")]:
        res = statsutil.compare_groups(per_patient, col)
        emit("  " + statsutil.fmt_comparison(res, label).replace("\n", "\n  "))
    emit("")

    per_roi.to_csv(OUTDIR / "ne_reuse_summary.csv", index=False)
    per_patient.to_csv(OUTDIR / "ne_reuse_per_patient.csv", index=False)
    dotplot(per_patient, OUTDIR / "step0_dotplot.png")
    emit(f"wrote ne_reuse_summary.csv ({len(per_roi)} ROIs), "
         f"ne_reuse_per_patient.csv ({len(per_patient)} patients), step0_dotplot.png")

    (OUTDIR / "step0_report.txt").write_text("\n".join(report) + "\n")


if __name__ == "__main__":
    main()
