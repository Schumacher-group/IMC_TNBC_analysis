# Fig. 5C: annotation sensitivity of the pre- vs post-treatment NE pairs (non-responders)

*18 December 2026. Script: `fig5c.py`. Outputs: `output/fig5c_stats.csv` (all statistics) and `output/fig5c_ne_per_roi.csv` (per-ROI z). New files only; nothing else changed.*

## What was run

- **Cohort.** Non-responders in the revision cohort (patient 57 excluded): 160 pre-treatment ROIs from 25 patients and 170 post-treatment ROIs from 21 patients. 20 patients have both time points.
- **Pairs.** As plotted in Fig. 5C and coded in `figures/manuscript/scripts/ne_figures.py` (`FIG5C_PAIRS`). "Macrophage M1" is the cell table label `Macrophage`.
  - Macrophage M1 : Memory CD4 T cell
  - Antigen presenting cell : Regulatory T cell
  - Cancer cell Prol : CD8 T cell
  - Macrophage M1 : Fibroblast
- **Test, as implemented for Fig. 5C.** For each patient and time point, z is averaged over that patient's ROIs that contain both cell types.
  - Main test: two-sided Mann-Whitney U, pre vs post, unpaired, as published.
  - Also: Wilcoxon signed-rank on the 20 matched patients.
  - BH across the four pairs, applied separately to each test.
- **Effect sizes**, both post minus pre:
  - Cliff's δ, with a 95% CI from bootstrapping patients within each time point;
  - matched-pairs rank-biserial, with a 95% CI from bootstrapping matched patients.
  - 10,000 resamples each.
- **NE.** Recomputed per ROI exactly as in `ne.py`: squidpy grid graph, 1,000 permutations, seed 0. Three label sets:
  - published labels;
  - flagged cells removed at the stroma 95th percentile threshold (`flag_anyS`, i.e. `lab_rmS`);
  - for the Treg pair, Treg restricted to CD3+ CD4+ B7-H4-low cells (`tregStrict`, as in Fig. S3-X).

## Results

| Pair (published direction) | Labels | n pre / post (paired) | MWU U, p, BH q | Cliff's δ post − pre (95% CI) | Signed-rank W, p, BH q | Rank-biserial post − pre (95% CI) |
|---|---|---|---|---|---|---|
| Macrophage M1 : Memory CD4 T cell (more post) | Published | 25 / 21 (20) | 105, 0.0005, 0.001 | +0.60 (+0.31, +0.85) | 22, 0.001, 0.002 | +0.79 (+0.46, +1.00) |
| | Flagged removed | 25 / 21 (20) | 106, 0.0006, 0.002 | +0.60 (+0.31, +0.84) | 24, 0.001, 0.006 | +0.77 (+0.42, +0.97) |
| Antigen presenting cell : Regulatory T cell (more post) | Published | 25 / 21 (20) | 67, 0.00002, 0.0001 | +0.74 (+0.51, +0.93) | 19, 0.0006, 0.002 | +0.82 (+0.52, +1.00) |
| | Flagged removed | 19 / 17 (12) | 105, 0.076, 0.15 | +0.35 (−0.03, +0.69) | 13, 0.043, 0.057 | +0.67 (+0.10, +1.00) |
| | Treg CD3+ CD4+ B7-H4-low | 20 / 17 (13) | 122, 0.15 | +0.28 (−0.09, +0.63) | 30, 0.31 | +0.34 (−0.25, +0.85) |
| Cancer cell Prol : CD8 T cell (less post) | Published | 25 / 21 (20) | 347, 0.064, 0.085 | −0.32 (−0.62, +0.01) | 43, 0.019, 0.026 | −0.59 (−0.90, −0.14) |
| | Flagged removed | 25 / 21 (20) | 327, 0.16, 0.16 | −0.25 (−0.57, +0.09) | 44, 0.022, 0.043 | −0.58 (−0.94, −0.11) |
| Macrophage M1 : Fibroblast (more post) | Published | 25 / 21 (20) | 187, 0.098, 0.098 | +0.29 (−0.05, +0.60) | 59, 0.090, 0.090 | +0.44 (−0.04, +0.81) |
| | Flagged removed | 25 / 21 (20) | 190, 0.11, 0.15 | +0.28 (−0.06, +0.59) | 63, 0.12, 0.12 | +0.40 (−0.09, +0.82) |

The tregStrict row has no BH q, because it is a single extra comparison, not one of the four plotted pairs.

## Verdicts

- **Macrophage M1 : Memory CD4 T cell, more co-localised post. Holds.** The result is unchanged by removing flagged cells, under both tests.
- **Antigen presenting cell : Regulatory T cell, more co-localised post. Does not hold as strongly as published.**
  - It is the strongest result with the published labels.
  - With flagged cells removed it falls to δ +0.35 with a CI touching 0 (MWU q 0.15; signed-rank q 0.057).
  - With Treg restricted to CD3+ CD4+ cells, the effect is +0.28 (−0.09, +0.63), p 0.15.
  - The Treg label in these ROIs is largely made of flagged cells, so 6 pre-treatment and 4 post-treatment patients have no ROI left containing both types.
  - The direction is preserved; the significance is not.
- **Cancer cell Prol : CD8 T cell, less co-localised post. Holds in the paired test only.**
  - In my recomputation the published-label MWU is already not significant (p 0.064, q 0.085). The signed-rank test on matched patients is significant (q 0.026).
  - With flagged cells removed, the paired result is unchanged (rank-biserial −0.58, q 0.043); the MWU is not significant.
- **Macrophage M1 : Fibroblast, more co-localised post. Not significant** with either label set or either test, as in the current replot (q 0.11). The direction is consistent.

## Caveat: recomputed NE differs from the stored matrices

- **The recomputed published-label z-scores are not the values plotted in Fig. 5C.** Those values come from the stored `neighbours_matrix_nonresponders.pkl` (via `ne_figures.py`). Per ROI, my recomputed published-label z correlates with the stored matrices at r 0.97 to 0.99, but differs by a median of 0.37 to 0.45 for three of the pairs (0.09 for APC : Treg).
- **The two stored matrices agree with each other.** The pre-treatment and non-responder pickles share their pre-treatment ROIs, and on Cancer cell Prol : CD8 those differ by a median of only 0.07. So the gap is between the stored runs and my recomputation from the current cell table, not permutation noise.
- **Likely cause, not verified.** The stored matrices were probably built from an earlier label table (before the Ki-67 update to `updated_cell_table_Ki67.csv`) or from different coordinates.
- **What this changes.**
  - The published-vs-flagged comparisons here are like for like, because both use the same code.
  - The published-label p-values differ somewhat from the replot (`figures/manuscript/replots/fig5C_ne_prepost_stats.csv`). The replot has Cancer cell Prol : CD8 at MWU p 0.022, q 0.029, and signed-rank p 0.0056; here those are 0.064, 0.085 and 0.019.
  - The same caveat probably applies to the Fig. 4A recomputation in `ne.py`. It was checked on three ROIs only.
