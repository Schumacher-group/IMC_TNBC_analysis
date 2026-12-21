"""Steps 1-2: contact graph, mixing score, and per-ROI covariates.

Contacts are unordered centroid pairs within radius r, built with a KD-tree on
coordinates in micrometres (Hyperion, 1 px = 1 um; verified range 0-1727).
Each pair is counted once; self-pairs are excluded.

  n_cd8_tumour  CD8-set cell x tumour-set cell
  n_cd8_cd8     CD8-set cell x CD8-set cell
  n_cd8_immune  CD8-set cell x any immune cell (including other CD8-set cells)

  mix_cd8        = n_cd8_tumour / n_cd8_cd8      (primary)
  mix_cd8_immune = n_cd8_tumour / n_cd8_immune   (secondary, closer to Keren et al.)

Higher = more intermixed with tumour; lower = CD8 cells preferentially neighbour
each other (compartmentalised).

Radius is swept 10-50 um in 5 um steps; the primary reported value is 20 um.
Keren et al.'s 100 px is not inherited -- their pixel size differs from ours.
Neither the radius nor the minimum cell count is tuned to improve separation.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, cKDTree

import celltypes
import cohort_pre

HERE = Path(__file__).resolve().parent

RADII = tuple(range(10, 51, 5))
PRIMARY_RADIUS = 20
MIN_CD8_CELLS = 20


def _hull_area(pts: np.ndarray) -> float:
    try:
        return float(ConvexHull(pts).volume)  # 2D: .volume is the area
    except Exception:  # noqa: BLE001 - degenerate/collinear ROI
        return np.nan


def _count_cross(i: np.ndarray, j: np.ndarray, mask_a: np.ndarray,
                 mask_b: np.ndarray) -> int:
    """Unordered pairs with one endpoint in set A and the other in set B.

    Each unordered pair (i<j) appears once in the input, so the OR counts it once
    whichever side each cell falls on. Where B is a superset of A (immune vs
    CD8-set), A-A pairs satisfy the first clause and are therefore included --
    which is what the spec asks for in n_cd8_immune.
    """
    return int(np.count_nonzero((mask_a[i] & mask_b[j]) |
                                (mask_b[i] & mask_a[j])))


def _count_within(i: np.ndarray, j: np.ndarray, mask: np.ndarray) -> int:
    """Unordered pairs with both endpoints in the same set, counted once each."""
    return int(np.count_nonzero(mask[i] & mask[j]))


def per_roi_rows(roi_id: str, df: pd.DataFrame) -> list[dict]:
    """One row per (ROI, CD8 set, radius) with counts, scores and covariates."""
    pts = df[["x", "y"]].to_numpy(float)
    labels = df["celltype"].to_numpy()
    tree = cKDTree(pts)

    is_tumour = np.isin(labels, list(celltypes.TUMOUR))
    is_immune = np.isin(labels, list(celltypes.IMMUNE))
    cd8_masks = {name: np.isin(labels, list(lab))
                 for name, lab in celltypes.CD8_SETS.items()}

    n_cells_total = len(df)
    n_tumour = int(is_tumour.sum())
    hull = _hull_area(pts)

    rows = []
    for r in RADII:
        # One KD-tree pair query per radius, shared across all four CD8 sets.
        pairs = tree.query_pairs(r, output_type="ndarray")
        if len(pairs):
            pi, pj = pairs[:, 0], pairs[:, 1]
        else:
            pi = pj = np.zeros(0, dtype=int)
        for set_name, is_cd8 in cd8_masks.items():
            n_cd8 = int(is_cd8.sum())
            n_ct = _count_cross(pi, pj, is_cd8, is_tumour)
            n_cc = _count_within(pi, pj, is_cd8)
            n_ci_total = _count_cross(pi, pj, is_cd8, is_immune)

            too_few = n_cd8 < MIN_CD8_CELLS
            rows.append({
                "roi_id": roi_id,
                "cd8_set": set_name,
                "is_primary_set": set_name == celltypes.PRIMARY_CD8_SET,
                "radius_um": r,
                "is_primary_radius": r == PRIMARY_RADIUS,
                "n_cd8_tumour": n_ct,
                "n_cd8_cd8": n_cc,
                "n_cd8_immune": n_ci_total,
                "mix_cd8": n_ct / n_cc if n_cc > 0 else np.nan,
                "mix_cd8_immune": n_ct / n_ci_total if n_ci_total > 0 else np.nan,
                # covariates (step 2): confound checks only, not adjustment
                "n_cells_total": n_cells_total,
                "hull_area_um2": hull,
                "n_tumour": n_tumour,
                "n_cd8": n_cd8,
                "tumour_cd8_ratio": n_tumour / n_cd8 if n_cd8 > 0 else np.nan,
                "excl_too_few_cd8": too_few,
                "excl_zero_denom_mix": n_cc == 0,
                "excl_zero_denom_immune": n_ci_total == 0,
            })
    return rows


def build(cohort: str = "primary", cells: pd.DataFrame | None = None,
          sel: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per-(ROI, CD8 set, radius) table for one cohort."""
    if sel is None:
        sel = cohort_pre.select(cohort)
    if cells is None:
        cells = pd.read_parquet(cohort_pre.CACHE)
    cells = cells[cells.fov.isin(set(sel.roi_id))]
    celltypes.validate(cells.celltype.unique())

    rows = []
    for roi_id, g in cells.groupby("fov", sort=True):
        rows.extend(per_roi_rows(roi_id, g))
    out = pd.DataFrame(rows).merge(sel, on="roi_id", how="left")

    # An ROI is usable for a given score if the CD8 set is large enough and that
    # score's denominator is non-zero. Applied per score, not globally, so a
    # zero immune denominator does not silently drop the primary score.
    out["usable_mix_cd8"] = ~out.excl_too_few_cd8 & ~out.excl_zero_denom_mix
    out["usable_mix_cd8_immune"] = (~out.excl_too_few_cd8
                                    & ~out.excl_zero_denom_immune)
    return out


def exclusion_report(per_roi: pd.DataFrame) -> str:
    """Exclusions per CD8 set at the primary radius, with a group-balance check.

    An imbalance between response groups is itself a result and is reported as
    such, not quietly absorbed.
    """
    lines = [
        f"Exclusions at r = {PRIMARY_RADIUS} um "
        f"(min {MIN_CD8_CELLS} CD8-set cells; zero denominator)",
    ]
    at_r = per_roi[per_roi.radius_um == PRIMARY_RADIUS]
    for set_name in celltypes.CD8_SETS:
        d = at_r[at_r.cd8_set == set_name]
        tag = ("PRIMARY" if set_name == celltypes.PRIMARY_CD8_SET
               else "exploratory")
        excl = d[~d.usable_mix_cd8]
        lines.append(f"  {set_name} ({tag}): {len(excl)} of {len(d)} ROIs excluded "
                     f"for mix_cd8")
        lines.append(f"    too few CD8-set cells: {int(d.excl_too_few_cd8.sum())}"
                     f" | zero n_cd8_cd8: {int(d.excl_zero_denom_mix.sum())}"
                     f" | zero n_cd8_immune: {int(d.excl_zero_denom_immune.sum())}")
        if len(excl):
            by_grp = excl.response.value_counts().to_dict()
            tot = d.response.value_counts().to_dict()
            rates = {k: f"{by_grp.get(k, 0)}/{v} ({100*by_grp.get(k,0)/v:.1f}%)"
                     for k, v in tot.items()}
            lines.append(f"    by response group: {rates}")
            # Fisher test on the exclusion-rate imbalance.
            from scipy.stats import fisher_exact
            nr_e, r_e = by_grp.get("Non-Responder", 0), by_grp.get("Responder", 0)
            nr_t, r_t = tot.get("Non-Responder", 0), tot.get("Responder", 0)
            if nr_t and r_t:
                _, p = fisher_exact([[nr_e, nr_t - nr_e], [r_e, r_t - r_e]])
                verdict = ("IMBALANCED -- this is itself a result"
                           if p < 0.05 else "balanced")
                lines.append(f"    Fisher exact p = {p:.4g} -> {verdict}")
            ids = sorted(excl.roi_id)
            lines.append(f"    excluded ROIs: {ids if len(ids) <= 25 else ids[:25] + ['...']}")
        lines.append("")
    return "\n".join(lines)


def to_patient(per_roi: pd.DataFrame, score: str) -> pd.DataFrame:
    """Patient-level medians across that patient's ROIs, per CD8 set and radius.

    Also carries the within-patient IQR (step 4.4), so we can tell whether the
    median is a meaningful summary or is hiding regional heterogeneity.
    """
    usable = per_roi[per_roi[f"usable_{score}"]]
    g = usable.groupby(["patient_id", "response", "cd8_set", "radius_um"])[score]
    out = g.agg(
        **{score: "median",
           f"{score}_q25": lambda s: s.quantile(0.25),
           f"{score}_q75": lambda s: s.quantile(0.75),
           "n_roi": "size"}
    ).reset_index()
    out[f"{score}_iqr"] = out[f"{score}_q75"] - out[f"{score}_q25"]
    return out
