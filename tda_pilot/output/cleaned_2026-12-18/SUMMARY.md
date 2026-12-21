# B7H4 field effect (Fig. 4B) on cleaned labels, 18 December 2026

## Source

I did not rerun the TDA. A finished run already existed on the workstation (mvm-lin-0034), in `tda_pilot/output/label_sensitivity_2026-12-17/`:

- **Script:** `run_variants.py`, which calls `perm_null.py` unchanged (CD8_primary, other_only).
- **Labels:** `inputs/scenario_labels.parquet`, the same file as `celltype_confidence/data/scenario_labels.parquet` (same md5). The cleaned variant is `lab_rmS`: cells flagged at the stroma 95th percentile threshold (plus the Treg and B7-H4 flags) are removed. Cancer cells are never removed, which the script asserts.
- **Cohort:** the 593 pre-treatment ROIs from 62 patients.
- **Run:** finished on 18 Dec at 13:48, taking 1,096 minutes.
- **Results:**
  - Published labels, 99 permutations: the existing published run.
  - Cleaned labels, 99 permutations: recomputed for the 591 ROIs whose CD8 set changes; the other 2 ROIs keep their published values.
  - Published and cleaned labels, 19 permutations: all 593 ROIs.
  - 20 random-removal controls, 19 permutations each: all 593 ROIs.

The `tables/` in that folder were written at 09:29, before the run finished, so they are out of date. I left them as they are. `field_cleaned.py` in this folder recomputes everything from `results/*.parquet`, writes only here, and reuses that folder's `analyse.py` and `day2_b7h4_roi_level.partial_spearman`. Nothing tracked was changed and nothing was committed.

## Field effect, per patient (patient medians, n = 62 patients, 593 ROIs)

Spearman rho is between the B7H4+ fraction of cancer cells and the exclusion score. The CI is a 95% patient bootstrap (10,000 resamples). The partial rho controls for the patient-median CD8:tumour ratio.

| Labels | Permutations | CD8 removed | rho (95% CI) | p | partial rho, CD8:tumour | p |
|---|---|---|---|---|---|---|
| Published | 99 | 0% | +0.39 (+0.16, +0.59) | 0.0016 | +0.38 | 0.0021 |
| Cleaned (rmS) | 99 | 20% | +0.44 (+0.21, +0.64) | 0.0003 | +0.45 | 0.0003 |
| Published | 19 | 0% | +0.37 (+0.14, +0.57) | 0.0029 | +0.37 | 0.0031 |
| Cleaned (rmS) | 19 | 20% | +0.42 (+0.18, +0.62) | 0.0007 | +0.42 | 0.0008 |

ROI level (593 ROIs), partial Spearman controlling for CD8 count, B7H4- count, density and hull area:

- **Published:** +0.21, and +0.24 when the CD8:tumour ratio is added to the controls.
- **Cleaned:** +0.28, and +0.31 with the ratio added.
- All p < 1e-6.

## Does cleaning bias this? CD8 removal by B7H4+ level

Removal is shown per ROI, with ROIs grouped by their B7H4+ fraction.

| B7H4+ fraction | ROIs | CD8 removed, pooled | CD8 removed, ROI median |
|---|---|---|---|
| Low tertile (0.00 to 0.25) | 198 | 23% | 18% |
| Mid tertile (0.25 to 0.37) | 197 | 20% | 13% |
| High tertile (0.37 to 0.88) | 198 | 15% | 10% |

Per-ROI Spearman of B7H4+ fraction against the fraction of CD8 removed: rho = -0.19, p = 2e-6.

The quoted 34% vs 25% is a cell-level figure: CD8 cells next to B7H4+ tumour are flagged more often than those next to B7H4- tumour. At ROI level the opposite holds: ROIs with more B7H4+ tumour lose fewer of their CD8 cells. So cleaning does not remove disproportionately many CD8 cells from high-B7H4+ ROIs, which would be the direction that could inflate the field effect.

## Random-removal control (19 permutations)

In each ROI, the same number of CD8 cells as rmS removes was instead removed uniformly at random, 20 times.

- **Per-patient rho:** median +0.34, range +0.25 to +0.41.
- **Partial rho (CD8:tumour):** median +0.35, range +0.26 to +0.43.
- **Comparison:** cleaned labels give +0.42 (partial +0.42) and published labels +0.37.

Removing CD8 cells at random weakens the association slightly, as extra noise would. Removing the flagged cells strengthens it, and the cleaned rho is above all 20 random draws.

## Fig. 4B panel

`fig_b7h4_main.py --what field` can make the panel from the cleaned outputs.

- **What it expects:** its `field_panel()` takes one table per ROI from `day2_b7h4_roi_level.load()`, with columns pid, resp, b7h4_frac and exclusion. That table normally comes from `output/perm_null_CD8_primary_other_only.parquet`.
- **How I ran it:** I called `field_panel()` unchanged, with `load()` replaced by the per-ROI scores for each label set and its output folder set to this one.
- **Outputs:**
  - `fig_b7h4_field_published_2026-12-18.png`: rho = +0.393, p = 0.0016, n = 62. This reproduces the published panel's statistics.
  - `fig_b7h4_field_cleaned_rmS_2026-12-18.png`: rho = +0.443, p = 0.0003, n = 62.
- **Format:** PNG at 150 dpi, as the script saves it. It writes no PDF.

## Files

- `field_effect_stats.csv`: the main table, with ROI-level partials.
- `cd8_removed_by_b7h4.csv`: CD8 removal by B7H4+ level, as a median split and in tertiles.
- `random_removal_control.csv`: the 20 random draws.
- `field_cleaned.py`: the analysis script, which runs on the workstation in the label_sensitivity environment.
