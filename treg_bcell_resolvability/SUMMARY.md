# Can the Pixie annotation resolve regulatory T cells and B cells?

*2026-12-15. Step 1 (gate) only. Step 2 was not run, because the gate failed for both cell types.*

## Verdict

| Cell type (final label) | Verdict | Step 2 |
|---|---|---|
| `Regulatory T cell` | **Not resolvable** | not run |
| `B cell + HLA` | **Not resolvable** | not run |

**Regulatory T cells: not resolvable.**
- **Threshold on a tail.** The FOXP3 > 0.96 split falls on a declining tail, not between two modes. A mixture model never puts a component at the threshold.
- **Membership depends on the threshold.** Moving it by ±0.02 changes cluster size by −46% to +56%.
- **The cluster isn't specific.** 71% of its cells carry the B7H4-cancer parent's signal (B7-H4 > 0.70; 4% of Memory CD4 T cells do). Their CD8a is at CD8 T cell level, and their Pan-keratin and E-cadherin sit at tumour level.
- **It looks like an artefact.** It is the brightest of all 21 labels across 13 markers, which points to signal bleeding in from neighbouring cells or oversized masks.
- **Counts are adequate:** median 17 per pre-treatment ROI, and no patient has zero. But what is being counted is mostly not Tregs.

**B cells (`B cell + HLA`): not resolvable.**
- **Very rare.** 0.08% of cells; median 2 per pre-treatment ROI; 169 of 593 pre-treatment ROIs have none, and 507 have fewer than 10.
- **The threshold sits at the intensity ceiling.** CD20 > 0.98 is 0.02 below the maximum. Lowering it by 0.02 triples the cluster (+221%); raising it by 0.02 empties it.
- **No enrichment.** CD20 > 0.98 is no more common in the CD8 T cell / APC parent pool (0.32%) than in cancer cells, fibroblasts and endothelium (0.33%).
- **Most CD20-high cells are elsewhere.** Only 12% of all CD20 > 0.98 cells are in `B cell + HLA`; the largest share is in the Unassigned `B cell` cluster.

As requested, no proxy marker or substitute definition replaces either cell type.

## What was tested

**Cohort.** Revision cohort, 808 ROIs and 4,183,318 cells. Patient 57 (LEAP149/LEAP150) and the five duplicate, broken or palette ROIs are excluded (`tda_pilot/cohort.py`). LEAP084A is aliased to LEAP084. All cells are included, with no cell-level filter. The retired `qc_pass` flag is not used anywhere in this analysis.
- 63 patients have any ROI. 62 have pre-treatment ROIs (593 ROIs).
- The 63rd, patient 26 (LEAP045), contributes only 9 post-treatment ROIs.
- Every count below is split by ROI set, so you can see which ROIs went in.

**Which cells are which.**
- Cell types come from `cell_meta_cluster` in `CellTable_CleanCohort/updated_cell_table_Ki67.csv`.
- The manuscript's B cell population is `B cell + HLA`. The plain `B cell` Pixie cluster has a median CD20 of 0.17 and is relabelled Unassigned in the manuscript, so it is not tested.

**Table S1 reproduces exactly on whole-cell intensities.** Every Treg has FOXP3 ≥ 0.96, and no Memory CD4 or B7H4 cancer cell is above 0.96. Every `B cell + HLA` cell has CD20 ≥ 0.98, and no CD8 T cell or APC is above 0.98. So the whole-cell columns are the scale the thresholds were set on.

**Parents had to be reconstructed.** Table S1 splits Tregs off **two** parents (Memory CD4 T cell and B7-H4 cancer cell), and B cells off CD8 T cell and APC. No per-cell pre-refinement label exists on disk, so each parent pool is rebuilt as (final parent cells) + (final child cells). Two FOXP3 pools are reported:
- the requested pool: Memory CD4 + Treg;
- the full Table S1 pool: Memory CD4 + B7H4 Cancer cell (+Prol) + Treg.

## Step 1 results

### 1. Cell counts (`output/step1_counts.csv`, per ROI in `output/step1_per_roi_counts.csv`)

| Cell type | ROI set | ROIs | Patients | Cells | % of cells | Per-ROI median (IQR) | ROIs with 0 | ROIs with <10 | Patients with 0 |
|---|---|---|---|---|---|---|---|---|---|
| Treg | all | 808 | 63 | 17,143 | 0.41 | 16.5 (6–31) | 43 | 280 | 0 |
| Treg | pre | 593 | 62 | 13,088 | 0.41 | 17 (6–32) | 32 | 197 | 0 |
| Treg | pre, R | 433 | 37 | 10,177 | 0.42 | 19 (9–32) | 12 | 121 | 0 |
| Treg | pre, NR | 160 | 25 | 2,911 | 0.35 | 10 (3–29) | 20 | 76 | 0 |
| Treg | post/mid | 215 | 25 | 4,055 | 0.42 | 14 (4–30) | 11 | 83 | 0 |
| B cell + HLA | all | 808 | 63 | 3,337 | 0.08 | 2 (0–5) | 242 | 700 | 1 |
| B cell + HLA | pre | 593 | 62 | 2,560 | 0.08 | 2 (0–6) | 169 | 507 | 2 |
| B cell + HLA | pre, R | 433 | 37 | 1,961 | 0.08 | 3 (0–6) | 115 | 366 | 1 |
| B cell + HLA | pre, NR | 160 | 25 | 599 | 0.07 | 1 (0–5) | 54 | 141 | 1 |
| B cell + HLA | post/mid | 215 | 25 | 777 | 0.08 | 2 (0–4) | 73 | 193 | 0 |

### 2. Intensity distributions (`output/step1_intensity_quantiles.csv`, `output/step1_intensity.png`)

| Marker | Group | n | Median | p95 | % above threshold |
|---|---|---|---|---|---|
| FOXP3 | Regulatory T cell | 17,143 | 0.982 | 0.999 | 100 (by construction) |
| FOXP3 | Memory CD4 T cell | 301,313 | 0.50 | 0.88 | 0 |
| FOXP3 | B7H4 Cancer cell | 209,469 | 0.69 | 0.91 | 0 |
| FOXP3 | Reference: cancer, fibroblast, endothelial | 1,425,650 | 0.51 | 0.83 | 0.37 |
| CD20 | B cell + HLA | 3,337 | 0.995 | 1.00 | 100 (by construction) |
| CD20 | CD8 T cell | 790,436 | 0.54 | 0.88 | 0 |
| CD20 | Antigen presenting cell | 251,190 | 0.36 | 0.86 | 0 |
| CD20 | Reference: cancer, fibroblast, endothelial | 1,425,650 | 0.33 | 0.80 | 0.33 |

How often cells exceed the threshold, parent pool versus the non-lymphoid reference:

| Marker | Parent pool | % above threshold | Reference % | Enrichment |
|---|---|---|---|---|
| FOXP3 | full Table S1 pool | 2.7 | 0.37 | about 7× |
| CD20 | CD8 T cell / APC pool | 0.32 | 0.33 | none |

The 7× FOXP3 enrichment is mostly B7H4-cancer-like cells (see section 5).

### 3. Bimodal or a tail? (`output/step1_gmm.csv`, `output/step1_upper_tail_histogram.csv`)

One- and two-component Gaussian mixtures were fitted to each parent pool, on the raw [0,1] scale and on the logit scale.

| Pool | Scale | ΔBIC (1 vs 2) | Held-out gain (nats/cell) | High-comp. weight | Modes in fitted density | P(high \| x = t) | GMM 50% boundary | Observed % above t |
|---|---|---|---|---|---|---|---|---|
| FOXP3: Memory CD4 + Treg | raw | 21,879 | 0.034 | 0.45 | 2 | 0.999 | 0.56 | 5.4 |
| FOXP3: Memory CD4 + Treg | logit | 63,611 | 0.100 | 0.22 | 1 | 0.962 | 0.002 | 5.4 |
| FOXP3: full Table S1 pool | raw | 58,637 | 0.047 | 0.59 | 1 | 0.996 | 0.57 | 2.7 |
| FOXP3: full Table S1 pool | logit | 44,643 | 0.035 | 0.39 | 1 | 0.935 | 0.002 | 2.7 |
| CD20: CD8 T cell + APC + B cell+HLA | raw | 108,798 | 0.052 | 0.57 | 2 | 1.000 | 0.43 | 0.32 |
| CD20: CD8 T cell + APC + B cell+HLA | logit | 60,710 | 0.029 | 0.69 | 1 | 0.299 | 0.18 | 0.32 |

**What the fits show.**
- **BIC favours two components in every fit, but that says nothing here.** With 3×10⁵ to 10⁶ cells, any non-Gaussian unimodal shape will do the same. The question is whether a component sits at the threshold, and none does:
  - the "high" component holds 22–69% of each pool, against 0.3–5.4% of cells above the threshold;
  - the fitted density has two modes in only 2 of 6 fits, and in those the 50% boundary is at 0.56 (FOXP3) and 0.43 (CD20), far below the thresholds.
- **The posterior at the threshold doesn't support the split.**
  - For FOXP3, P(high | x = t) is 0.94–1.00 only because the threshold sits at the far right of a broad component that covers 22–59% of the pool.
  - For CD20 on the logit scale it is 0.30: the cells above the threshold belong to the *low* component.
- **No antimode in the histogram.** In the full FOXP3 pool, cells per 0.01 bin fall steadily from 10,497 at 0.80 to 4,477, 4,156, 3,808 and 3,658 across 0.95–0.99. The only upturn is the last bin, 0.99–1.00 (5,521), at the intensity ceiling. The CD20 pool falls from 10,341 at 0.80 to 3,582 at 0.97–0.98.
- **The step in the requested FOXP3 pool is compositional.** The step up above 0.96 in the Memory CD4 + Treg pool (see the figure) comes from Tregs that originated in the B7H4 cancer parent.

**Conclusion:** both thresholds cut a unimodal tail.

### 4. Threshold sensitivity (`output/step1_threshold_sensitivity.csv`)

Change in cluster size relative to the Table S1 threshold:

| Cell type, pool | t − 0.05 | t − 0.02 | t (cells) | t + 0.02 | t + 0.05 |
|---|---|---|---|---|---|
| Treg, Memory CD4 pool | +53% | +19% | 17,143 | −46% | −100%* |
| Treg, full Table S1 pool | +160% | +56% | 17,143 | −46% | −100%* |
| B cell + HLA | +622% | +221% | 3,337 | −100%* | −100%* |

\* The threshold is above the maximum intensity of 1.00.

Pre-treatment ROIs with zero Tregs move from 32 to 59 at t + 0.02. Pre-treatment ROIs with zero `B cell + HLA` move from 169 to 33 at t − 0.02.

### 5. Specificity (`output/step1_specificity.csv`, `output/step1_supplementary.md`)

Each value is the percentage of cells above the 90th percentile of a reference population:
- for immune markers, the reference is cancer cells and fibroblasts;
- for epithelial markers (Pan-keratin, E-cadherin, B7-H4), the reference is CD8 and Memory CD4 T cells.

| Marker | Treg | Memory CD4 | CD8 T | B cell + HLA | CD8 T | APC |
|---|---|---|---|---|---|---|
| CD3 | 77 | 56 | 49 | 34 | 49 | 23 |
| CD4 | 82 | 48 | 24 | | | |
| CD45 | 73 | 50 | 37 | 73 | 37 | 42 |
| CD8a | **53** | 10 | 53 | 31 | 53 | 8 |
| HLA-DR | | | | 68 | 7 | 31 |
| Pan-keratin | **46** | 2 | 13 | 7 | 13 | 3 |
| E-cadherin | **46** | 2 | 13 | 0 | 13 | 0 |
| B7-H4 | **60** | 2 | 13 | | | |

- **Treg:** CD3, CD4 and CD45 are higher than in Memory CD4. But so is everything else:
  - CD8a is at CD8 T cell level, and epithelial markers are at tumour level;
  - median intensity across 13 markers is 0.68, the highest of all 21 labels (Memory CD4 0.43);
  - 9.7% are also CD20 > 0.98.

  This is the signature of lateral spillover or bright masks, which the manuscript itself names as the reason the plain `B cell` cluster was set to Unassigned.
- **Treg, B7-H4 ≤ 0.70 subset (4,915 cells, 29%).** This subset has a coherent CD3⁺CD4⁺CD45RO⁺, CD8a-low, epithelial-low profile (medians: CD8a 0.38, Pan-keratin 0.27). It is reported as a diagnostic only. It is not a Treg definition: it uses a proxy cut, and its FOXP3 split still has no antimode.
- **B cell + HLA:** CD45 and HLA-DR are high and epithelial markers absent, which is consistent with leukocytes. But CD3 and CD8a are still elevated (residual CD8 parent signal).
  - Of the 27,500 cells in the cohort with CD20 > 0.98, only 3,337 (12%) are labelled `B cell + HLA`. 7,637 are in the Unassigned `B cell` cluster, and the rest are spread over every other label.
  - HLA-DR does not separate `B cell + HLA` from those cells (minimum HLA-DR in `B cell + HLA` is 0.03).

## Step 2

Not run for either cell type, because the gate allowed neither. No Treg pre/post comparison in non-responders and no B cell responder/non-responder comparison was computed.

## What cannot be concluded

- **No Treg change with treatment in non-responders.** Nothing can be said in either direction from this annotation, and a null result would be just as uninformative as a positive one.
- **No B cell difference between responders and non-responders** in pre-treatment tissue, in either direction.
- **The SMART comparator claims can be neither confirmed nor contradicted** with these data as annotated.
- **Existing results that use the `Regulatory T cell` label inherit this problem.** One example is the "Pro-Tumour Agents" composite in `figures/manuscript/Notebooks/Cell Counts.ipynb`, which adds Tregs to B7H4 cancer cells and M2 macrophages. Because 71% of the Treg cluster is B7H4-cancer-like, the Treg term in that composite mostly adds more B7H4-cancer-like cells.
- **This analysis can't establish whether true Tregs or B cells are present.** It shows that the current clusters don't isolate them. Resolving that would need a new, separately validated definition, such as:
  - CD8a-negative, epithelial-negative cells, with the split assessed on images (the manuscript's fallback when bimodality is not obvious) or on intensities before CLAHE/rank normalisation.

  That is new work, not a rescue of the existing labels.

## Caveats

- **Parent pools are reconstructed from final labels.** The order in which the Table S1 splits were applied is unknown. For example, APC also lost cells to Cancer cell through the E-cadherin split, and those cells can't be returned to the CD20 pool.
- **Whole-cell intensities are normalised (CLAHE, then per-batch and per-patient quantiles) and bounded at 1.** "High" therefore means high relative to the rest of the image, not absolute marker positivity. This is also why the Gaussian mixtures were fitted on both raw and logit scales.
- **No images were inspected.**

## Files

- `extract_cells.py`: one pass over the 8 GB cell table, writing `data/cells.parquet` (git-ignored).
- `step1_gate.py`: counts, quantiles, mixture fits, sensitivity and specificity → `output/step1_*.csv` and `output/step1_results.md`.
- `step1_supplementary.py`: cell size and brightness by label, the Treg B7-H4 split, and CD20-high cells by label → `output/step1_supplementary.md`.
- `step1_figure.py`: draws `output/step1_intensity.png`.

Run them from this folder with `conda run -n imc_analysis python <script>`, in the order above.
