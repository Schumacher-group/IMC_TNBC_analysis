"""Is ROI size actually confounded with response group?

Step 0 established that NE z-score magnitude tracks ROI cell count (Spearman
rho +0.28 to +0.34, n = 593). That is only a *confound* for the group contrast
if ROI size also differs between responders and non-responders. If the size
distributions overlap, the dependence inflates variance without biasing the
contrast, and the case for a ratio-based score is weaker. If they differ, it is
a genuine confound and the mixing score matters considerably more.

Reports total cell count per ROI and cells per patient, split by response group,
at both ROI and patient level.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull

import cohort_pre
import statsutil

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "output" / "2026-08-05"


def hull_area(pts: np.ndarray) -> float:
    """Convex hull area in um^2. Matches tda_pilot/roi_geometry.py."""
    try:
        return float(ConvexHull(pts).volume)  # .volume is area in 2D
    except Exception:  # noqa: BLE001 - degenerate/collinear ROI
        return np.nan


def build(cohort: str = "primary") -> tuple[pd.DataFrame, pd.DataFrame]:
    sel = cohort_pre.select(cohort)
    cells = pd.read_parquet(cohort_pre.CACHE)
    cells = cells[cells.fov.isin(set(sel.roi_id))]

    rows = []
    for roi, g in cells.groupby("fov", sort=True):
        pts = g[["x", "y"]].to_numpy(float)
        rows.append({"roi_id": roi, "n_cells_total": len(g),
                     "hull_area_um2": hull_area(pts)})
    per_roi = pd.DataFrame(rows).merge(sel, on="roi_id", how="left")
    per_roi["density_per_um2"] = per_roi.n_cells_total / per_roi.hull_area_um2

    per_patient = (per_roi.groupby(["patient_id", "response"])
                   .agg(n_roi=("roi_id", "size"),
                        cells_per_patient=("n_cells_total", "sum"),
                        median_roi_cells=("n_cells_total", "median"),
                        median_hull_area=("hull_area_um2", "median"),
                        median_density=("density_per_um2", "median"))
                   .reset_index())
    return per_roi, per_patient


def describe(s: pd.Series) -> str:
    q = s.quantile([0.25, 0.5, 0.75])
    # Densities are ~1e-3, counts ~1e4: a fixed integer format renders density
    # rows as "median=0 IQR=[0, 0]", so pick the format from the magnitude.
    f = ",.0f" if abs(q[0.5]) >= 10 else ".4g"
    return (f"n={len(s)} median={q[0.5]:{f}} IQR=[{q[0.25]:{f}}, {q[0.75]:{f}}] "
            f"min={s.min():{f}} max={s.max():{f}}")


def overlap_coefficient(a: pd.Series, b: pd.Series) -> float:
    """Fraction of the union range where both IQRs overlap.

    A blunt but readable summary of 'do these distributions sit on top of each
    other'. 1.0 = IQRs coincide, 0.0 = IQRs are disjoint.
    """
    a1, a3 = a.quantile([0.25, 0.75])
    b1, b3 = b.quantile([0.25, 0.75])
    inter = max(0.0, min(a3, b3) - max(a1, b1))
    union = max(a3, b3) - min(a1, b1)
    return float(inter / union) if union > 0 else np.nan


def report(per_roi: pd.DataFrame, per_patient: pd.DataFrame) -> str:
    out = ["Size-by-group check: is ROI size confounded with response?", ""]

    out.append("ROI level (unit = ROI; not the inferential unit, shown for shape)")
    for col in ("n_cells_total", "hull_area_um2", "density_per_um2"):
        nr = per_roi.loc[per_roi.response == "Non-Responder", col].dropna()
        r = per_roi.loc[per_roi.response == "Responder", col].dropna()
        out.append(f"  {col}")
        out.append(f"    Non-Responder  {describe(nr)}")
        out.append(f"    Responder      {describe(r)}")
        out.append(f"    IQR overlap    {overlap_coefficient(nr, r):.2f}")
        res = statsutil.compare_groups(per_roi, col)
        out.append("    " + statsutil.fmt_comparison(res, "ROI-level test")
                   .replace("\n", "\n    "))
    out.append("")

    out.append("Patient level (the inferential unit)")
    for col in ("cells_per_patient", "median_roi_cells", "median_hull_area",
                "median_density", "n_roi"):
        nr = per_patient.loc[per_patient.response == "Non-Responder", col].dropna()
        r = per_patient.loc[per_patient.response == "Responder", col].dropna()
        out.append(f"  {col}")
        out.append(f"    Non-Responder  {describe(nr)}")
        out.append(f"    Responder      {describe(r)}")
        out.append(f"    IQR overlap    {overlap_coefficient(nr, r):.2f}")
        res = statsutil.compare_groups(per_patient, col)
        out.append("    " + statsutil.fmt_comparison(res, "patient-level test")
                   .replace("\n", "\n    "))
    return "\n".join(out)


def plot(per_roi: pd.DataFrame, per_patient: pd.DataFrame, path: Path) -> None:
    order = ["Responder", "Non-Responder"]
    panels = [
        (per_roi, "n_cells_total", "Cells per ROI", True),
        (per_roi, "hull_area_um2", "ROI hull area (um$^2$)", True),
        (per_patient, "cells_per_patient", "Cells per patient", True),
        (per_patient, "median_roi_cells", "Patient median cells/ROI", True),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(15, 4))
    rng = np.random.default_rng(statsutil.SEED)
    for ax, (df, col, title, logy) in zip(axes, panels):
        for i, grp in enumerate(order):
            v = df.loc[df.response == grp, col].dropna()
            ax.scatter(i + rng.uniform(-0.14, 0.14, len(v)), v, s=14,
                       color=statsutil.PALETTE_PRE[grp], alpha=0.6,
                       edgecolor="none", zorder=3)
            if len(v):
                ax.hlines(np.median(v), i - 0.3, i + 0.3, color="black", lw=2,
                          zorder=4)
        if logy:
            ax.set_yscale("log")
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Size by response group, pre-treatment (593 ROIs / 62 patients)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=600, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    per_roi, per_patient = build()
    text = report(per_roi, per_patient)
    print(text)
    (OUTDIR / "size_by_group.txt").write_text(text + "\n")
    per_roi.to_csv(OUTDIR / "roi_geometry.csv", index=False)
    plot(per_roi, per_patient, OUTDIR / "size_by_group.png")
    print(f"\nwrote size_by_group.txt, roi_geometry.csv, size_by_group.png")


if __name__ == "__main__":
    main()
