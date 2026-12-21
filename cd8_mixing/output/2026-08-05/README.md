# CD8–tumour intermixing score — run of 2026-08-05

Corroboration check for the cross-PCF result on CD8 infiltration, pre-treatment
biopsies. Design: `docs/superpowers/specs/2026-08-05-cd8-tumour-mixing-design.md`.

## Headline

**The mixing score does not provide independent corroboration of the cross-PCF,
because it is not independent of composition.** The primary comparison is null
(p = 0.482, Cliff's δ = +0.107 [−0.191, +0.405]), and the score is rank-correlated
with the tumour:CD8 ratio at **rho = +0.890** per ROI and **+0.920** per patient.
That ratio does not differ between groups (p = 0.875, δ = +0.025), which is
consistent with the patient-level abundance null (p = 0.97) and accounts for the
null result.

The direction is consistent with the cross-PCF prediction (non-responders higher)
in **all 8** set × score combinations and at **all 9** radii, δ = +0.08 to +0.21,
but every confidence interval spans zero. Consistency of sign, no detectable
effect.

This does not contradict the cross-PCF. It means this construction cannot test
it: the cross-PCF normalises against a spatial null, and this score does not.

## Why rho = 0.89 is structural, not a bug

At fixed radius r, for a spatially random arrangement,
`n_cd8_tumour ∝ n_cd8 · n_tumour · density` and `n_cd8_cd8 ∝ n_cd8² · density`,
so `mix_cd8 → n_tumour / n_cd8` — the tumour:CD8 ratio. The score's expected
value under complete spatial randomness *is* the composition ratio, up to a
geometric factor. The spec anticipated that the score "has no internal null
model"; rho = 0.89 quantifies how much of it is composition rather than spatial
arrangement.

A supplementary check (rank-residualising `mix_cd8` on the tumour:CD8 ratio at
patient level) leaves p = 0.288, δ = +0.161 [−0.144, +0.446]. Labelled
supplementary; it is not part of the pre-specified analysis and is not adjustment
of the primary test.

## Reporting stance (fixed before the score was run)

- Corroboration check only; reported as supporting or not supporting the
  cross-PCF.
- **No p-value from this analysis enters the paper as a finding in its own
  right.** A p = 0.05 here would not have been a result either.
- Step 0's CD8×Cancer NE trend (p = 0.068, δ = +0.276 [−0.016, +0.555]) is
  consistency of direction, not evidence. No panel.

## Cohort

**Primary: 593 pre-treatment ROIs / 62 patients** (37 R, 25 NR; 433 / 160 ROIs).
Asserted at load; the run stops on mismatch.

This deviates from the spec's asserted **582**, deliberately. The 11 `Leap084a_*`
ROIs have no metadata row under `fov.split('_')[0]` → `LEAP084A`; the repo's
canonical loader truncates to 7 characters → `LEAP084` → pre-treatment, and keeps
them. Decisive evidence: **the cross-PCF itself used 593**, verified from its
exported inputs (`results_analysis/spatial_stats/data/pre_{responder,nonresponder}.tsv`
= 433 + 160 ROIs, all 11 `Leap084a_*` present, no LEAP149, none of the
revision-excluded ROIs). Matching the comparator means any difference is the
method, not the cohort.

**582 sensitivity arm:** p = 0.500, δ = +0.103 [−0.196, +0.401]. The 11 ROIs
change nothing.

NE pickle reconciliation (601 keys, zero unexplained, zero missing):

```
601  keys in neighbours_matrix_pretreatment.pkl
 -4  LEAP149 pre ROIs (LEAP150 is 'mid-early', contributes 0)
 -4  Leap005_2_1, Leap005_2_2, Leap010_7, Leap095_13
     (4 of 5 revision exclusions; Leap094_7 is post-treatment)
593
```

## Cell type labels matched

Read from `cell_meta_cluster` in `CellTable_CleanCohort/updated_cell_table_Ki67.csv`
— the only table carrying the `Prol` labels. All sets validated against labels
present; an unmatched name is a hard error.

**Tumour (4, merged across proliferation status):** `B7H4 Cancer cell`,
`B7H4 Cancer cell Prol`, `Cancer cell`, `Cancer cell Prol`

**CD8 sets:**

| Set | Labels | Role |
|---|---|---|
| `CD8_primary` | `CD8 T cell` | **pre-specified primary** |
| `CD8_broad` | `CD8 T cell`, `NK/CD8` | exploratory |
| `NK_CD8` | `NK/CD8` | exploratory |
| `CD8_with_memory` | `CD8 T cell`, `Memory CD8 T cell` | exploratory |

**Immune (14):** `Antigen presenting cell`, `B cell + HLA`, `CD8 T cell`,
`Cl Monocyte`, `Int Monocyte`, `Macrophage`, `Macrophage + HLA`, `Macrophage M2`,
`Memory CD4 T cell`, `Memory CD8 T cell`, `Monocyte`, `NK/CD8`, `Neutrophil`,
`Regulatory T cell`

`B cell` is **excluded**, matching the manuscript composition figures, which
relabel `'B cell' → 'Unassigned'` and drop it. There is no literal `Unassigned`
label in the cell table. Note this differs from the cross-PCF export, which kept
all 21 labels; `B cell` is 7.85% of immune cells and affects only the
`mix_cd8_immune` denominator.

`Endothelial cell` and `Fibroblast` excluded as stromal.

**No `qc_pass` filter**, matching the cross-PCF (its TSVs hold 3,227,482 cells
against 1,418,496 `qc_pass=True`).

## Parameters — neither tuned after seeing results

- **Radius:** swept 10–50 µm in 5 µm steps; primary **r = 20 µm**, pre-specified.
  Keren et al.'s 100 px not inherited (different pixel size). The sweep is flat:
  δ = +0.088 to +0.135, p = 0.37 to 0.57 across all 9 radii. No radius separates
  the groups, so no choice of r could have been cherry-picked.
- **Minimum CD8-set cells:** 20. Not changed after the fact.

Neither was altered after seeing results. No post-hoc changes to record.

## Exclusions

At r = 20 µm, `CD8_primary`, `CD8_broad`, `CD8_with_memory`: **0 of 593 ROIs
excluded**. `NK_CD8`: 44 of 593 (42 too few cells, 15 zero denominator),
**balanced between groups** — 14/160 NR (8.8%) vs 30/433 R (6.9%), Fisher
p = 0.481. No imbalance to report.

## Coordinates

`centroid-1 → x`, `centroid-0 → y`, micrometres (Hyperion 1 px = 1 µm). Observed
range x 0.0–1470.2, y 0.0–1726.5. No conversion applied.

## Results

Primary (`CD8_primary`, `mix_cd8`, r = 20 µm), patient medians, n = 62:

| | NR (n=25) | R (n=37) | MWU p | Cliff's δ [95% CI] |
|---|---|---|---|---|
| `mix_cd8` | 1.664 | 1.184 | 0.482 | +0.107 [−0.191, +0.405] |

All combinations at r = 20 µm (7 exploratory): δ = +0.081 to +0.211,
p = 0.164 to 0.596, every CI spanning zero. See `stats_all_combinations.csv`.

## Confound checks

1. **Composition — the decisive one.** `mix_cd8` vs tumour:CD8 ratio,
   rho = **+0.890** (p = 1.4e−203, n = 593 ROIs); `mix_cd8_immune`, rho = +0.630.
   Patient level: rho = +0.920. Structural, per the derivation above.
2. **Size — the ratio construction works.** `mix_cd8` vs total cell count
   rho = +0.098; vs hull area rho = +0.022 (p = 0.591). The NE z-scores it
   replaces ran at rho +0.28 to +0.34, so the ratio did remove the size
   dependence. A methodological win that the null result does not undo.
3. **Post-treatment negative control — did NOT reproduce the expected artefact,
   and the check is uninformative as specified.** Post-only: 22 patients, 21 NR
   and 1 R, so no test is possible. Pooled pre+post: p = 0.481, δ = +0.106 —
   essentially identical to pre-only, because pooling adds **one** patient
   (63 vs 62); nearly every post patient already contributes pre ROIs. Patient-level
   median aggregation therefore absorbs the pre/post difference. The tumour-depletion
   artefact operates at ROI level and in the pre-vs-post contrast, not in this
   patient-level responder contrast. Not reassurance — the control simply does
   not bite here. Internal only either way.
4. **Within-patient variability — the patient median is a reasonable summary.**
   IQR/median = 0.47 (NR) and 0.65 (R). Real regional heterogeneity but not
   enough to make the median meaningless. **Precision is asymmetric:** responders
   contribute a median of 10 ROIs per patient vs 6 for non-responders
   (p = 6.7e−4, δ = −0.512), so non-responder medians are noisier.

## Size-by-group check

Run before steps 1–4 to establish whether the NE size dependence biases the group
contrast. **Cells per ROI does not differ** (NR 5,196 vs R 5,225, p = 0.30,
δ = −0.055, IQR overlap 0.77), so the NE size dependence inflates variance
without biasing the contrast. ROI hull area does differ (p = 3.6e−5, δ = −0.221,
responder ROIs larger), making non-responder ROIs denser at ROI level though not
at patient level (δ = +0.027). Full detail in `size_by_group.txt`.

## `coord_type='grid'` — methods-text correction

The existing NE used `sq.gr.spatial_neighbors(coord_type='grid')`. `_build_grid`
calls `_build_connectivity(..., neigh_correct=True)`: a 6-nearest-neighbour graph,
then **every edge at ≥ 1.3 × the ROI-wide median kNN distance is pruned**.
Measured on cohort ROIs (squidpy 1.6.5): effective cutoff 14.6–16.0 µm, 80–86% of
edges retained, 0.1–0.7% of cells isolated.

So it is a **6-NN graph with a per-ROI density-adaptive distance cutoff** — not a
lattice construction, and not a plain 6-NN graph. The methods text must not
describe it as either. Because z-scores are permutation-normalised within each
ROI this is not fatal to the published NE results, but the neighbourhood
definition does vary with tissue density, unlike the fixed r = 20 µm used here.

Caveat: measured with squidpy 1.6.5, which may not be the version that built the
pickle.

## Interpreting z-scores

Self-pair and cross-pair NE z-scores are **not on a common scale**: same-type
cells cluster, and the permutation null has different variance properties for
self- than for cross-pairs. Each is interpretable only against its own null.
"CD8 cells contact cancer cells slightly less than label permutation predicts,
and contact each other more than it predicts" is fair; the ratio or difference
between the two numbers is not.

## Files

| File | Contents |
|---|---|
| `mixing_per_roi.csv` | 21,348 rows = 593 ROIs × 4 CD8 sets × 9 radii; counts, scores, covariates, exclusion flags |
| `mixing_per_patient.csv` | 4,464 rows; patient medians + within-patient IQR, both scores, all sets/radii |
| `stats_all_combinations.csv` | every set × score × radius test |
| `ne_reuse_summary.csv` | step 0, per ROI |
| `ne_reuse_per_patient.csv` | step 0, per patient |
| `roi_geometry.csv` | per-ROI cell count, hull area, density |
| `radius_sweep.png` | score vs radius by group, one panel per CD8 set |
| `per_patient_dotplot.png` | patient-level scores by group, Fig S5-2 style |
| `step0_dotplot.png` | NE z-scores by group, two panels |
| `stats_summary.txt` | full step 1–4 log |
| `step0_report.txt` | full step 0 log |
| `size_by_group.txt` | size-by-group check |
| `mixing_per_roi_{post,pooled,582}.csv` | negative control and cohort sensitivity arms |

Plot colours follow the manuscript: green = responders pre-treatment, red =
non-responders pre-treatment, purple = non-responders post-treatment. Per-patient
points are ROI **medians** (the aggregation specified here); Fig S5-2 uses ROI
means.

## Software

`python 3.11.13 | numpy 1.26.4 | pandas 2.3.0 | scipy 1.16.0 |
matplotlib 3.10.3 | squidpy 1.6.5` (conda env `imc_analysis`)

Reproduce: `python step0_ne_reuse.py --verify-graph`, `python size_by_group.py`,
`python run_all.py`. Unit tests for the contact counting: `python test_mixing.py`.
