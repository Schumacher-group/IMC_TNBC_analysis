"""Shared statistics and plot conventions.

Kept deliberately simple, for consistency with the rest of the revision:
Mann-Whitney U, Cliff's delta with a bootstrap CI, and group medians.
"""

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

BOOTSTRAP_N = 10_000
SEED = 0

# Manuscript convention: green = responders pre-treatment,
# red = non-responders pre-treatment, purple = non-responders post-treatment.
PALETTE_PRE = {"Responder": "green", "Non-Responder": "red"}
PALETTE_POST = {"Non-Responder": "purple", "Responder": "green"}

# The cross-PCF predicts non-responders have the HIGHER mixing score
# (more CD8-tumour co-localisation). A reversed direction is flagged, not hidden.
PREDICTED_HIGHER = "Non-Responder"


def cliffs_delta(a, b) -> float:
    """Cliff's delta for a vs b. Positive => values in `a` tend to exceed `b`.

    Computed by rank rather than the O(n*m) pairwise sweep; identical result.
    """
    a = np.asarray(a, float)
    a = a[~np.isnan(a)]
    b = np.asarray(b, float)
    b = b[~np.isnan(b)]
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return np.nan
    from scipy.stats import rankdata
    ranks = rankdata(np.concatenate([a, b]))
    rank_sum_a = ranks[:n].sum()
    # U for `a`, then map to delta on [-1, 1].
    u_a = rank_sum_a - n * (n + 1) / 2
    return float(2 * u_a / (n * m) - 1)


def cliffs_delta_ci(a, b, n_boot: int = BOOTSTRAP_N, seed: int = SEED):
    """Percentile bootstrap CI for Cliff's delta, resampling each group."""
    a = np.asarray(a, float)
    a = a[~np.isnan(a)]
    b = np.asarray(b, float)
    b = b[~np.isnan(b)]
    if len(a) == 0 or len(b) == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    boots = [
        cliffs_delta(rng.choice(a, len(a), replace=True),
                     rng.choice(b, len(b), replace=True))
        for _ in range(n_boot)
    ]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(lo), float(hi)


def compare_groups(df: pd.DataFrame, value: str, group: str = "response",
                   a: str = "Non-Responder", b: str = "Responder") -> dict:
    """Mann-Whitney U + Cliff's delta + medians for one value column.

    `a` is the group predicted to be higher, so a positive delta means the
    prediction holds.
    """
    va = df.loc[df[group] == a, value].dropna().to_numpy()
    vb = df.loc[df[group] == b, value].dropna().to_numpy()
    out = {
        "value": value,
        f"n_{a}": len(va),
        f"n_{b}": len(vb),
        f"median_{a}": float(np.median(va)) if len(va) else np.nan,
        f"median_{b}": float(np.median(vb)) if len(vb) else np.nan,
    }
    if len(va) < 2 or len(vb) < 2:
        out.update(U=np.nan, p=np.nan, cliffs_delta=np.nan,
                   ci_low=np.nan, ci_high=np.nan, direction="insufficient n")
        return out
    u, p = mannwhitneyu(va, vb, alternative="two-sided")
    d = cliffs_delta(va, vb)
    lo, hi = cliffs_delta_ci(va, vb)
    # A sign claim is only meaningful once the CI excludes zero. Calling a null
    # result "as predicted" because delta happens to be +0.02 would be reading a
    # direction into noise.
    if lo <= 0 <= hi:
        direction = "indeterminate (CI spans 0)"
    elif d > 0:
        direction = "as predicted"
    else:
        direction = "REVERSED vs cross-PCF"
    out.update(U=float(u), p=float(p), cliffs_delta=d, ci_low=lo, ci_high=hi,
               direction=direction)
    return out


def spearman(x, y) -> tuple[float, float, int]:
    """Spearman rho over pairwise-complete observations."""
    s = pd.DataFrame({"x": x, "y": y}).dropna()
    if len(s) < 3:
        return np.nan, np.nan, len(s)
    rho, p = spearmanr(s.x, s.y)
    return float(rho), float(p), len(s)


def fmt_comparison(res: dict, label: str) -> str:
    """One-line rendering of a compare_groups result for stats_summary.txt."""
    if np.isnan(res.get("p", np.nan)):
        return f"{label}: insufficient n"
    return (
        f"{label}\n"
        f"    median NR = {res['median_Non-Responder']:.4g} (n={res['n_Non-Responder']}), "
        f"R = {res['median_Responder']:.4g} (n={res['n_Responder']})\n"
        f"    Mann-Whitney U = {res['U']:.1f}, p = {res['p']:.4g}\n"
        f"    Cliff's delta = {res['cliffs_delta']:+.3f} "
        f"[{res['ci_low']:+.3f}, {res['ci_high']:+.3f}] 95% bootstrap CI\n"
        f"    direction: {res['direction']} "
        f"(prediction: {PREDICTED_HIGHER} higher)"
    )
