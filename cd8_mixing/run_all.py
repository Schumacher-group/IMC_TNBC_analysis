"""Run steps 1-4 and write every output to the dated results directory."""

import platform
import sys
from pathlib import Path

import pandas as pd

import celltypes
import cohort_pre
import mixing
import stats_mixing
import statsutil

OUTDIR = stats_mixing.OUTDIR


def versions() -> str:
    import matplotlib, numpy, scipy
    mods = {"python": platform.python_version(), "numpy": numpy.__version__,
            "pandas": pd.__version__, "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__}
    try:
        import squidpy
        mods["squidpy"] = squidpy.__version__
    except ImportError:
        mods["squidpy"] = "not installed"
    return " | ".join(f"{k} {v}" for k, v in mods.items())


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    report: list[str] = []

    def emit(s: str = "") -> None:
        print(s)
        report.append(s)

    emit("CD8-tumour intermixing score -- steps 1-4")
    emit(f"generated 2026-08-05 | {versions()}")
    emit()
    emit("Reporting stance (pre-specified BEFORE this ran):")
    emit("  This is a corroboration check for the cross-PCF, reported as")
    emit("  supporting or not supporting it. No p-value here enters the paper")
    emit("  as a finding in its own right.")
    emit()
    emit("Directional prediction from the cross-PCF: "
         f"{statsutil.PREDICTED_HIGHER} has the HIGHER mixing score.")
    emit()

    cohort_pre.build_cache()
    cells = pd.read_parquet(cohort_pre.CACHE)
    celltypes.validate(cells.celltype.unique())
    emit(celltypes.describe())
    emit()

    sel = cohort_pre.select("primary")
    emit(cohort_pre.summarise(sel, "primary"))
    emit(f"coordinates: micrometres (Hyperion 1 px = 1 um), "
         f"x range {cells.x.min():.1f}-{cells.x.max():.1f}, "
         f"y range {cells.y.min():.1f}-{cells.y.max():.1f}")
    emit(f"radii swept: {list(mixing.RADII)} um | primary r = "
         f"{mixing.PRIMARY_RADIUS} um | min CD8-set cells = "
         f"{mixing.MIN_CD8_CELLS}")
    emit()

    print("building per-ROI contact counts ...")
    per_roi = mixing.build("primary", cells=cells, sel=sel)
    per_roi.to_csv(OUTDIR / "mixing_per_roi.csv", index=False)
    emit(f"mixing_per_roi.csv: {len(per_roi)} rows "
         f"({sel.shape[0]} ROIs x {len(celltypes.CD8_SETS)} CD8 sets x "
         f"{len(mixing.RADII)} radii)")
    emit()

    emit(mixing.exclusion_report(per_roi))

    txt, _ = stats_mixing.primary_test(per_roi)
    emit(txt)

    sens_txt, sens_df = stats_mixing.sensitivity_table(per_roi)
    emit(sens_txt)
    sens_df.to_csv(OUTDIR / "stats_all_combinations.csv", index=False)
    emit(stats_mixing.radius_sweep_text(sens_df))

    emit(stats_mixing.confound_checks(per_roi))

    print("running post-treatment negative control ...")
    emit(stats_mixing.negative_control(cells))

    # Sensitivity cohort: the spec's 582 ROIs, dropping Leap084a.
    emit("Cohort sensitivity: 582-ROI arm (drops the 11 Leap084a ROIs)")
    sel582 = cohort_pre.select("sensitivity")
    pr582 = mixing.build("sensitivity", cells=cells, sel=sel582)
    pp582 = mixing.to_patient(pr582, "mix_cd8")
    pp582 = pp582[(pp582.cd8_set == celltypes.PRIMARY_CD8_SET)
                  & (pp582.radius_um == mixing.PRIMARY_RADIUS)]
    res582 = statsutil.compare_groups(pp582, "mix_cd8")
    emit("  " + statsutil.fmt_comparison(res582, "primary test on 582 ROIs")
         .replace("\n", "\n  "))
    pr582.to_csv(OUTDIR / "mixing_per_roi_582.csv", index=False)
    emit()

    # Patient-level table for every set/radius, both scores.
    frames = []
    for score in stats_mixing.SCORES:
        f = mixing.to_patient(per_roi, score)
        f["score_name"] = score
        f = f.rename(columns={score: "value",
                              f"{score}_q25": "q25", f"{score}_q75": "q75",
                              f"{score}_iqr": "iqr"})
        frames.append(f)
    per_patient = pd.concat(frames, ignore_index=True)
    per_patient.to_csv(OUTDIR / "mixing_per_patient.csv", index=False)
    emit(f"mixing_per_patient.csv: {len(per_patient)} rows, "
         f"{per_patient.patient_id.nunique()} patients")

    stats_mixing.plot_radius_sweep(per_roi, OUTDIR / "radius_sweep.png")
    stats_mixing.plot_per_patient(per_roi, OUTDIR / "per_patient_dotplot.png")
    emit("wrote radius_sweep.png, per_patient_dotplot.png")

    (OUTDIR / "stats_summary.txt").write_text("\n".join(report) + "\n")
    print(f"\nwrote {OUTDIR / 'stats_summary.txt'}")


if __name__ == "__main__":
    sys.exit(main())
