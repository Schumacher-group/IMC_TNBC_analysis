"""Steps 3-4: statistics, confound checks, and plots.

Aggregation is to patient level by median across that patient's ROIs; all group
comparisons are at patient level. Mann-Whitney U, Cliff's delta with a bootstrap
CI, and group medians -- matching the convention used elsewhere in the revision.

No multiple-comparison correction is applied to the primary comparison
(CD8_primary, mix_cd8, r = 20 um). Every other combination is labelled a
sensitivity/exploratory analysis.

Reporting stance, pre-specified before this ran: this analysis is a corroboration
check for the cross-PCF and is reported as supporting or not supporting it. No
p-value here enters the paper as a finding in its own right.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import celltypes
import mixing
import statsutil

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "output" / "2026-08-05"
SCORES = ("mix_cd8", "mix_cd8_immune")


def primary_test(per_roi: pd.DataFrame) -> tuple[str, dict]:
    """The single pre-specified primary comparison."""
    pp = mixing.to_patient(per_roi, "mix_cd8")
    sel = pp[(pp.cd8_set == celltypes.PRIMARY_CD8_SET)
             & (pp.radius_um == mixing.PRIMARY_RADIUS)]
    res = statsutil.compare_groups(sel, "mix_cd8")
    txt = [
        "=" * 72,
        "PRIMARY COMPARISON (pre-specified, no correction applied)",
        f"  CD8 set: {celltypes.PRIMARY_CD8_SET} "
        f"({sorted(celltypes.CD8_SETS[celltypes.PRIMARY_CD8_SET])})",
        f"  score:   mix_cd8 = n_cd8_tumour / n_cd8_cd8",
        f"  radius:  r = {mixing.PRIMARY_RADIUS} um "
        f"(pre-specified; NOT chosen for separation)",
        "=" * 72,
        statsutil.fmt_comparison(res, "  result"),
        "",
    ]
    return "\n".join(txt), res


def sensitivity_table(per_roi: pd.DataFrame) -> tuple[str, pd.DataFrame]:
    """Every other (CD8 set x score x radius) combination, labelled exploratory."""
    rows = []
    for score in SCORES:
        pp = mixing.to_patient(per_roi, score)
        for set_name in celltypes.CD8_SETS:
            for r in mixing.RADII:
                sel = pp[(pp.cd8_set == set_name) & (pp.radius_um == r)]
                res = statsutil.compare_groups(sel, score)
                is_primary = (set_name == celltypes.PRIMARY_CD8_SET
                              and score == "mix_cd8"
                              and r == mixing.PRIMARY_RADIUS)
                rows.append({
                    "cd8_set": set_name, "score": score, "radius_um": r,
                    "role": "PRIMARY" if is_primary else "exploratory",
                    "n_NR": res["n_Non-Responder"], "n_R": res["n_Responder"],
                    "median_NR": res["median_Non-Responder"],
                    "median_R": res["median_Responder"],
                    "p": res["p"], "cliffs_delta": res["cliffs_delta"],
                    "ci_low": res["ci_low"], "ci_high": res["ci_high"],
                    "direction": res["direction"],
                })
    df = pd.DataFrame(rows)

    lines = ["Sensitivity / exploratory analyses (all combinations)",
             "  These are NOT findings. They exist to show whether the primary",
             "  comparison is an artefact of one arbitrary choice.", ""]
    at_r = df[df.radius_um == mixing.PRIMARY_RADIUS]
    lines.append(f"  At the primary radius r = {mixing.PRIMARY_RADIUS} um:")
    lines.append(f"    {'cd8_set':<18}{'score':<16}{'role':<12}{'med NR':>10}"
                 f"{'med R':>10}{'p':>10}{'delta':>9}  CI")
    for _, r in at_r.iterrows():
        lines.append(
            f"    {r.cd8_set:<18}{r.score:<16}{r.role:<12}"
            f"{r.median_NR:>10.4g}{r.median_R:>10.4g}{r.p:>10.4g}"
            f"{r.cliffs_delta:>+9.3f}  [{r.ci_low:+.3f}, {r.ci_high:+.3f}]"
        )
    lines.append("")
    return "\n".join(lines), df


def radius_sweep_text(df: pd.DataFrame) -> str:
    """Score vs radius for the primary set, so the r choice is auditable."""
    lines = [f"Radius sweep, {celltypes.PRIMARY_CD8_SET}, mix_cd8",
             "  Reported to show the r = 20 um choice was not made for separation.",
             f"    {'r (um)':>7}{'med NR':>11}{'med R':>11}{'p':>11}{'delta':>9}"]
    sub = df[(df.cd8_set == celltypes.PRIMARY_CD8_SET) & (df.score == "mix_cd8")]
    for _, r in sub.sort_values("radius_um").iterrows():
        star = "  <- primary" if r.radius_um == mixing.PRIMARY_RADIUS else ""
        lines.append(f"    {r.radius_um:>7}{r.median_NR:>11.4g}{r.median_R:>11.4g}"
                     f"{r.p:>11.4g}{r.cliffs_delta:>+9.3f}{star}")
    lines.append("")
    return "\n".join(lines)


def confound_checks(per_roi: pd.DataFrame) -> str:
    """Step 4.1, 4.2, 4.4: composition, size, and within-patient variability."""
    at = per_roi[(per_roi.cd8_set == celltypes.PRIMARY_CD8_SET)
                 & (per_roi.radius_um == mixing.PRIMARY_RADIUS)
                 & per_roi.usable_mix_cd8]
    lines = [
        f"Confound checks ({celltypes.PRIMARY_CD8_SET}, "
        f"r = {mixing.PRIMARY_RADIUS} um, n = {len(at)} usable ROIs)",
        "",
        "  4.1 Composition dependence (per-ROI, Spearman)",
        "      The score has no internal null model, so some composition signal",
        "      is expected. A strong rho must be read alongside the patient-level",
        "      abundance null (p = 0.97).",
    ]
    for score in SCORES:
        rho, p, n = statsutil.spearman(at[score], at.tumour_cd8_ratio)
        strength = ("STRONG -- interpret with the abundance null"
                    if abs(rho) >= 0.5 else
                    "moderate" if abs(rho) >= 0.3 else "weak")
        lines.append(f"      {score} vs tumour:CD8 ratio  rho = {rho:+.3f}, "
                     f"p = {p:.3g}, n = {n}  [{strength}]")
    lines.append("")
    lines.append("  4.2 Size dependence (per-ROI, Spearman)")
    for score in SCORES:
        for cov in ("n_cells_total", "hull_area_um2"):
            rho, p, n = statsutil.spearman(at[score], at[cov])
            lines.append(f"      {score} vs {cov:<16} rho = {rho:+.3f}, "
                         f"p = {p:.3g}, n = {n}")
    lines.append("")
    lines.append("  4.4 Within-patient variability of mix_cd8")
    lines.append("      Is the patient median a meaningful summary, or is it")
    lines.append("      hiding regional heterogeneity?")
    pp = mixing.to_patient(per_roi, "mix_cd8")
    pp = pp[(pp.cd8_set == celltypes.PRIMARY_CD8_SET)
            & (pp.radius_um == mixing.PRIMARY_RADIUS)]
    for grp in ("Non-Responder", "Responder"):
        g = pp[pp.response == grp]
        rel = (g.mix_cd8_iqr / g.mix_cd8).replace([np.inf, -np.inf], np.nan)
        lines.append(
            f"      {grp:<15} median IQR = {g.mix_cd8_iqr.median():.4g} "
            f"| median score = {g.mix_cd8.median():.4g} "
            f"| IQR/median = {rel.median():.2f} "
            f"| median n_roi = {g.n_roi.median():.0f}"
        )
    lines.append("      Note: responders contribute more ROIs per patient "
                 "(median 10 vs 6), so")
    lines.append("      non-responder patient medians rest on fewer ROIs and are "
                 "less precise.")
    lines.append("      Precision is asymmetric between groups.")
    lines.append("")
    return "\n".join(lines)


def negative_control(cells: pd.DataFrame) -> str:
    """Step 4.3: post-treatment and pooled pre+post. Internal check only."""
    import cohort_pre
    lines = [
        "  4.3 Post-treatment negative control (INTERNAL ONLY -- not for the paper)",
        "      Expectation: pooling pre+post produces an apparent group",
        "      difference driven by tumour depletion, reproducing the pre/post",
        "      artefact mechanism already identified.",
    ]
    for which in ("post", "pooled"):
        sel = cohort_pre.select(which)
        pr = mixing.build(which, cells=cells, sel=sel)
        pp = mixing.to_patient(pr, "mix_cd8")
        pp = pp[(pp.cd8_set == celltypes.PRIMARY_CD8_SET)
                & (pp.radius_um == mixing.PRIMARY_RADIUS)]
        res = statsutil.compare_groups(pp, "mix_cd8")
        lines.append(f"      cohort {which!r}: {len(sel)} ROIs, "
                     f"{sel.patient_id.nunique()} patients")
        if which == "post":
            lines.append("        (only 1 responder patient post-treatment, so this"
                         " comparison is not")
            lines.append("         informative on its own -- responders have "
                         "essentially no residual tissue)")
        lines.append("      " + statsutil.fmt_comparison(res, "        result")
                     .replace("\n", "\n      "))
        pr.to_csv(OUTDIR / f"mixing_per_roi_{which}.csv", index=False)
    lines.append("")
    return "\n".join(lines)


def plot_radius_sweep(per_roi: pd.DataFrame, path: Path) -> None:
    """Score vs radius, split by response group, one panel per CD8 set."""
    sets = list(celltypes.CD8_SETS)
    fig, axes = plt.subplots(1, len(sets), figsize=(4 * len(sets), 4), sharey=False)
    for ax, set_name in zip(np.atleast_1d(axes), sets):
        pp = mixing.to_patient(per_roi, "mix_cd8")
        pp = pp[pp.cd8_set == set_name]
        for grp, colour in statsutil.PALETTE_PRE.items():
            g = pp[pp.response == grp].groupby("radius_um").mix_cd8
            med, q1, q3 = g.median(), g.quantile(0.25), g.quantile(0.75)
            ax.plot(med.index, med.values, "-o", color=colour, ms=4, label=grp)
            ax.fill_between(med.index, q1.values, q3.values, color=colour,
                            alpha=0.15, linewidth=0)
        ax.axvline(mixing.PRIMARY_RADIUS, color="black", ls=":", lw=1)
        tag = ("PRIMARY" if set_name == celltypes.PRIMARY_CD8_SET
               else "exploratory")
        ax.set_title(f"{set_name}\n({tag})", fontsize=10)
        ax.set_xlabel("contact radius r (um)")
        ax.set_ylabel("mix_cd8 (patient median, IQR band)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("mix_cd8 vs contact radius, pre-treatment "
                 "(dotted line = pre-specified r = 20 um)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=600, bbox_inches="tight")
    plt.close(fig)


def plot_per_patient(per_roi: pd.DataFrame, path: Path) -> None:
    """Per-patient dot plot at the primary radius, Fig S5-2 style.

    One point per patient. Fig S5-2 uses ROI means; these are ROI medians, the
    aggregation this analysis specifies for its statistics.
    """
    order = ["Responder", "Non-Responder"]
    sets = list(celltypes.CD8_SETS)
    fig, axes = plt.subplots(1, len(sets), figsize=(3.4 * len(sets), 4.4))
    rng = np.random.default_rng(statsutil.SEED)
    for ax, set_name in zip(np.atleast_1d(axes), sets):
        pp = mixing.to_patient(per_roi, "mix_cd8")
        pp = pp[(pp.cd8_set == set_name)
                & (pp.radius_um == mixing.PRIMARY_RADIUS)]
        for i, grp in enumerate(order):
            v = pp.loc[pp.response == grp, "mix_cd8"].dropna()
            ax.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=26,
                       color=statsutil.PALETTE_PRE[grp], alpha=0.75,
                       edgecolor="none", zorder=3)
            if len(v):
                ax.hlines(np.median(v), i - 0.28, i + 0.28, color="black", lw=2,
                          zorder=4)
        res = statsutil.compare_groups(pp, "mix_cd8")
        tag = ("PRIMARY" if set_name == celltypes.PRIMARY_CD8_SET
               else "exploratory")
        ax.set_title(f"{set_name} ({tag})\np = {res['p']:.3g}, "
                     f"d = {res['cliffs_delta']:+.2f}", fontsize=9)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, fontsize=9)
        ax.set_ylabel(f"mix_cd8 at r = {mixing.PRIMARY_RADIUS} um\n"
                      "(patient median across ROIs)")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("CD8-tumour mixing score by response group, pre-treatment "
                 "(one point per patient)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=600, bbox_inches="tight")
    plt.close(fig)
