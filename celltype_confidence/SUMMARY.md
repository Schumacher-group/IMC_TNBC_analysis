# Sensitivity of label-dependent results to cell type annotation errors

*17 December 2026. Written for Reviewer 2, major point 3. The published labels, existing files and git history are unchanged. Per-cell data are kept in `data/` on this Mac only (git-ignored); everything below is aggregated.*

## Primary analysis (18 December 2026)

The stroma-calibrated threshold (aS: Pan-keratin > 0.722 or E-cadherin > 0.670, the 95th percentiles in fibroblasts and endothelial cells) is the **primary analysis**, and the only threshold shown in Fig. S3-X (`fig_s3x.py`, `output/fig_s3x.png/.pdf`, legend in `fig_s3x_legend.md`). It was chosen after inspecting the data. The Table S1 cut-offs (0.30, 0.40) and the relabel-as-cancer scenarios below are a **secondary** stress test only: on this scale they are not specific (they flag 24% to 47% of stroma) and are not reported in the figure.

Pre-treatment cohort, Cliff's δ non-responder minus responder (patient bootstrap 95% CI):

| Result | Published labels | Flagged cells removed (aS) |
|---|---|---|
| Cross-PCF CD8 T cell to cancer cell, mean g 10–180 µm | +0.24 (−0.05, +0.52) | +0.20 (−0.10, +0.47) |
| NE CD8 T cell : Memory CD4 T cell | −0.39 (−0.65, −0.12) | −0.39 (−0.65, −0.12) |
| NE CD8 T cell : Cancer cell Prol | +0.40 (+0.11, +0.66) | +0.41 (+0.12, +0.68) |
| NE Cancer cell : Macrophage + HLA | +0.26 (−0.06, +0.55) | +0.26 (−0.06, +0.55) |
| NE B7H4 Cancer cell : Cancer cell | −0.10 (−0.39, +0.19) | −0.11 (−0.39, +0.18) |
| Regulatory T cell abundance | −0.12 (−0.40, +0.19) | −0.46 (−0.71, −0.17); CD3+ CD4+ B7-H4-low restricted −0.42 (−0.68, −0.12) |
| CD8 T cell abundance | +0.16 (−0.14, +0.45) | +0.09 (−0.21, +0.38) |
| NK/CD8 near B7H4+ vs B7H4− tumour, NR vs R | −0.19 (−0.48, +0.12) | −0.25 (−0.53, +0.06) |

At the primary threshold no result changes direction or significance, except Treg abundance, which becomes significant (higher in responders). The Cancer–Macrophage + HLA pair is unchanged but was not significant at patient level to begin with. The verdicts below that mention 0.30 or 0.40 refer to the secondary stress test.

## Bottom line (all scenarios, written 17 December)

- **The epithelial signal inside immune labels is real but mostly looks like spillover, not misclassified tumour.**
  - CD8 T cells flagged for epithelial signal are *brighter* for CD3 and CD8a than unflagged CD8 T cells (median CD8a 0.72 vs 0.61; cancer cells 0.41).
  - Flag rates fall steadily with distance from the nearest cancer cell.
  - So removing flagged cells is a conservative stress test, and relabelling them as cancer cells probably over-corrects.
- **The Table S1 E-cadherin cut-offs (0.30 / 0.40) are not specific on this scale.**
  - 44% / 32% of fibroblasts and endothelial cells pass them, as do 99% / 93% of cancer cells.
  - I therefore added a third flag calibrated on stroma (below). I report all three.
- **Per-result verdicts.**

| Result | Verdict |
|---|---|
| CD8 to Cancer cell cross-PCF, NR > R (Fig. 4B text) | **Weakens.** Already not significant at patient level with the published labels (Cliff's δ +0.24, 95% CI −0.05 to +0.52). The direction survives the calibrated cleaning (+0.20 to +0.24) but shrinks at the 0.40 cut-offs (+0.12 to +0.16) and reverses with 0.30 relabelling (−0.09). |
| NE CD8 – Memory CD4, higher in R (Fig. 4A) | **Holds** in 6 of 7 scenarios (δ −0.40 → −0.24 to −0.41). |
| NE CD8 – proliferating cancer, higher in NR (Fig. 4A) | **Holds** (δ +0.40 → +0.27 to +0.46; the CI touches 0 only with removal at 0.40 or 0.30). |
| NE Cancer – Macrophage + HLA, higher in NR (Fig. 4A) | **Does not hold.** Not significant to begin with (δ +0.26, −0.06 to +0.55), and falls towards 0 with cleaning. |
| NE B7H4 cancer – Cancer, no difference (Fig. 4A) | **Holds** (null in every scenario). |
| B7-H4 paired contrast: NK/CD8 nearer B7H4− than B7H4+ tumour | **Holds** and strengthens (rank-biserial −0.57 → −0.66 to −0.88). |
| B7-H4 paired contrast: CD8 T cell | **Not interpretable.** Null on published labels, strongly negative after cleaning. However, the cleaning removes CD8 cells next to B7H4+ tumour preferentially (34% vs 25% flagged), which by itself produces a shift of about this size. |
| B7-H4 contrast differs by response | **Holds** (no interaction in any scenario). |
| Treg more abundant in R (Fig. S4-1) | **Holds and strengthens**, with a caveat. Published labels at patient level: δ −0.12 (−0.40 to +0.19), not significant. Restricting Treg to CD3+ CD4+ B7-H4-low cells: δ −0.42 (−0.68 to −0.12). But only 20% of the label passes, about 4 cells per ROI. |
| Other abundance differences (Fig. S4-1A,B) | **Holds as "small effects".** No CI excludes 0 with the published labels at patient level. CD8 "more in NR" is fragile: it changes sign when ≥ 0.40 flags are removed, because NR CD8 cells are flagged more often. |

## What was run

All scripts are in this folder; each takes a few minutes or less on this Mac.

| Step | Script | Output |
|---|---|---|
| Extract cells (808 ROIs, whole-cell intensities, coordinates) | `extract_cells.py` | `data/cells.parquet` (local only) |
| Flags and scenarios | `common.py` | `data/scenario_labels.parquet` (local only) |
| Purity tables, per-ROI flags, Leap034 / Leap032_9 | `purity.py` | `output/purity.md`, `purity_by_*.csv`, `per_roi_flagged.csv`, `example_rois.csv`, `purity_by_label.png`, `flag_vs_roi_size.png` |
| Spillover diagnostic | `spillover.py` | `output/spillover.md`, `spillover.png` |
| CD8 to Cancer cross-PCF | `crosspcf.py` | `output/crosspcf_stats.csv`, `crosspcf_curves.png` |
| B7-H4 paired contrast | `b7h4.py` | `output/b7h4_stats.csv` |
| Fig. 4A neighbourhood enrichment | `ne.py` | `output/ne_stats.csv`, `ne_per_roi.csv` |
| Abundance and Treg | `abundance.py` | `output/abundance_stats.csv` |
| Side-by-side table and forest plot | `forest.py` | `output/side_by_side.csv`, `forest.png` |

### Data and cohort

- **Cell table.** `CellTable_CleanCohort/updated_cell_table_Ki67.csv`, `cell_meta_cluster`. This is the only table with the Prol splits: 21 labels, where plain `B cell` is the manuscript's Unassigned.
- **Marker scale.** Marker values are the whole-cell columns, the scale on which the Table S1 thresholds reproduce exactly (`treg_bcell_resolvability/SUMMARY.md`). The retired `qc_pass` column is not used.
- **Cohort.** The revision cohort is 808 ROIs, 63 patients and 4,183,318 cells, without patient 57 (LEAP149/150) or the five duplicate, broken or palette ROIs.
- **Analyses.** All response analyses use the **pre-treatment cohort of the spatial analyses: 593 ROIs, 62 patients (37 R / 25 NR; 433 / 160 ROIs), 3,227,482 cells.** I used `cd8_mixing/cohort_pre.py` unchanged.
  - Leap084a is included: the cross-PCF export used 593 ROIs including all 11 Leap084a ROIs.
  - The 582-ROI cohort without Leap084a was run for the cross-PCF and changes nothing (δ within 0.02 of the 593 values).
- **Unit of analysis.** Patients (Patient_ID). Group comparisons give Cliff's δ (NR minus R) with a patient bootstrap 95% CI (10,000 resamples). Mann-Whitney p-values are secondary.

### Flags

All flags are on per-cell whole-cell intensities.

- **(a) Epithelial signal in a non-cancer label.** Pan-keratin or E-cadherin above a cut-off, applied to any label except the four cancer labels. Three cut-offs:
  - **0.30 and 0.40**: the Table S1 E-cadherin cut-offs, as briefed.
  - **Stroma-calibrated (aS)**: Pan-keratin > 0.722 or E-cadherin > 0.670, the 95th percentiles in fibroblasts and endothelial cells. 7.9% of stromal cells and 34% of cancer cells exceed it.
  - I added aS *after* seeing that 0.30 and 0.40 flag about a third of stroma (see Caveats).
- **(b) Regulatory T cell** not CD3+ and CD4+, or with B7-H4 > 0.70.
  - Positivity is above the 90th percentile of non-immune cells (CD3 > 0.691, CD4 > 0.739).
  - No per-cell pre-refinement label is stored, so B7-H4 > 0.70 stands in for "derived from the B7-H4 cancer cluster".
- **(c) CD8 T cell with CD20 > 0.98.** This flags zero cells by construction, because Table S1 already moved every such cell to `B cell + HLA`.

### Scenarios

| Scenario | What it does |
|---|---|
| `orig` | Published labels |
| `rmS`, `rm40`, `rm30` | Remove cells flagged by (a) at that cut-off, or by (b) or (c) |
| `rlS`, `rl40`, `rl30` | Relabel (a) cells as cancer cells by the Table S1 cancer rules (B7-H4 > 0.70 to B7H4 Cancer cell, then Ki-67 > 0.40 to Prol); nothing removed |
| `tregStrict` | Abundance only: published labels, with Treg restricted to cells that pass (b) |

Pre-treatment cells removed: rmS 7.5%, rm40 28.7%, rm30 38.3%. The relabel scenarios change about the same shares (7.4%, 28.6%, 38.2%).

## Purity

### Per label

Fraction of cells flagged, pre-treatment cohort (593 ROIs).

| Label | Cells | (a) > 0.30 | (a) > 0.40 | (a) stroma-cal. | (b) Treg |
|---|---:|---:|---:|---:|---:|
| CD8 T cell | 595,530 | 0.75 | 0.66 | **0.22** | |
| Memory CD8 T cell | 55,483 | 0.64 | 0.27 | 0.01 | |
| NK/CD8 | 96,091 | 0.44 | 0.30 | 0.05 | |
| Antigen presenting cell | 205,999 | 0.35 | 0.22 | 0.02 | |
| Memory CD4 T cell | 245,011 | 0.38 | 0.26 | 0.04 | |
| Monocyte (NonCl) | 22,338 | 0.86 | 0.75 | 0.17 | |
| Cl Monocyte | 11,890 | 0.97 | 0.92 | 0.38 | |
| Int Monocyte | 5,079 | 0.99 | 0.97 | 0.62 | |
| Macrophage (M1) | 257,084 | 0.41 | 0.23 | 0.01 | |
| Macrophage + HLA | 17,424 | 0.53 | 0.34 | 0.02 | |
| Neutrophil | 39,408 | 0.50 | 0.35 | 0.04 | |
| Regulatory T cell | 13,088 | 0.87 | 0.82 | 0.59 | **0.80** |
| Fibroblast (reference) | 484,631 | 0.47 | 0.36 | 0.10 | |
| Endothelial cell (reference) | 250,490 | 0.37 | 0.24 | 0.03 | |

- **APC and Memory CD8.** For these labels E-cadherin cannot exceed its Table S1 cut-off, because those cells were already moved to Cancer cell. Their (a) flags come from Pan-keratin.
- **Treg (b) flags.**
  - 40% of Tregs are not CD3+CD4+, and 71% have B7-H4 > 0.70.
  - With the positivity cut-off at p75 / p95 instead of p90, (b) flags 74% / 87%.

### Per response group

Pre-treatment, fraction flagged by (a) at 0.40 and stroma-calibrated.

| Label | NR > 0.40 | R > 0.40 | NR aS | R aS |
|---|---:|---:|---:|---:|
| CD8 T cell | 0.73 | 0.62 | 0.25 | 0.21 |
| NK/CD8 | 0.24 | 0.31 | 0.04 | 0.05 |
| Antigen presenting cell | 0.25 | 0.21 | 0.03 | 0.02 |
| Memory CD4 T cell | 0.31 | 0.25 | 0.06 | 0.04 |
| Regulatory T cell, flag (a) | 0.88 | 0.80 | 0.64 | 0.57 |

### Per staining batch

All 808 ROIs, non-cancer cells pooled, with CD8 T cells separately.

| Batch | ROIs | Patients | Median cells / ROI | Non-cancer > 0.40 | Non-cancer aS | CD8 T cell aS |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 96 | 9 | 3,228 | 0.45 | 0.13 | 0.26 |
| 2 | 60 | 5 | 5,180 | 0.53 | 0.17 | 0.28 |
| 3 | 46 | 5 | 4,257 | **0.58** | **0.17** | **0.31** |
| 4 | 357 | 33 | 6,029 | 0.33 | 0.08 | 0.19 |
| 6 | 181 | 11 | 4,933 | 0.45 | 0.10 | 0.22 |
| 7 | 68 | 3 | 2,899 | 0.42 | 0.14 | 0.17 |

### Do flags concentrate in particular batches or in small ROIs?

**Both.** `output/per_roi_flagged.csv` has every ROI sorted by flagged fraction, with cell count, area and batch.

- **Batch.** The flag rate per ROI differs strongly by batch (Kruskal-Wallis p = 1e−22 for aS, 2e−16 for > 0.40). Batch 4, the largest and the only one balanced for response, is the cleanest. Batches 2 and 3 are the worst.
- **ROI size.** Smaller ROIs carry more flags.
  - The rank correlation between flagged fraction (aS) and cell count is −0.37.
  - The smallest 10% of ROIs (< 1,724 cells) have a median aS fraction of 0.175, against 0.100 for the rest.
  - The 40 most-flagged ROIs (aS) are mostly small and from batches 7, 6 and 1, many of them mid-treatment.

### Leap034 and Leap032_9 (Luciana's question)

All 9 Leap034 ROIs and Leap032_9 are pre-treatment, non-responder, **staining batch 3**. Percentiles below are against all 808 ROIs.

| ROI | Cells (pct) | Area (pct) | CD8 share (pct) | Tumour share | CD8 flagged > 0.40 | CD8 flagged aS (pct) |
|---|---|---|---|---:|---:|---|
| Leap034_1 to _9 | 3,319 to 6,681 (28th to 72nd) | 20th to 54th | 0.51 to 0.72 (94th to 99.6th) | 0.01 to 0.05 | 0.86 to 0.94 | 0.21 to 0.31 (56th to 77th) |
| Leap032_9 | 4,194 (40th) | 53rd | 0.38 (86th) | 0.09 | 0.91 | 0.37 (86th) |

- **Not small ROIs.** Leap034 and Leap032_9 are of ordinary size and cell count, so the small-ROI explanation does not apply to them, although it does apply to other heavily flagged ROIs.
- **Batch fits.** They are in the batch with the highest flag rates.
- **Keratin is bright across the whole ROI.** In every Leap034 ROI the median Pan-keratin of *all* cells (0.39 to 0.51) is about the same as that of the ROI's own cancer cells (0.41 to 0.57).
- **Two readings.** Either these regions are largely tumour labelled as CD8, or keratin staining or normalisation in this patient is diffusely high. Both fit Luciana's second hypothesis (staining variation under joint annotation), and only the images can tell them apart.
- **On the calibrated flag they are not extreme** (56th to 86th percentile). A per-cell intensity flag cannot fix them, because their cancer cells are not brighter than their CD8 cells.

## Spillover diagnostic

CD8 T cells, pre-treatment (`output/spillover.md`).

| Distance to nearest cancer cell (µm) | 0 to 10 | 10 to 15 | 15 to 20 | 20 to 30 | 30 to 50 | 50 to 100 | > 100 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Flagged, aS | 0.30 | 0.27 | 0.23 | 0.22 | 0.18 | 0.13 | 0.07 |
| Flagged, > 0.40 | 0.82 | 0.79 | 0.68 | 0.62 | 0.55 | 0.47 | 0.28 |

| Median intensity | CD3 | CD8a | CD45 | Pan-keratin |
|---|---:|---:|---:|---:|
| CD8 T cell, not flagged | 0.60 | 0.61 | 0.56 | 0.35 |
| CD8 T cell, flagged (aS) | 0.69 | 0.72 | 0.58 | 0.73 |
| Cancer cells | 0.41 | 0.41 | 0.37 | 0.56 |

- **Flagged CD8 cells are T-cell-like.** They keep (in fact exceed) T-cell marker levels, and the flag rate rises towards tumour. This is the signature of lateral spillover or mask overlap at tumour borders rather than of tumour cells carrying a CD8 label.
- **Consequence 1.** Removing flags removes CD8 cells *next to* tumour preferentially, so any CD8 to tumour proximity statistic is pushed down by construction. This shows in the cross-PCF curves falling towards g = 1 under rm40 and rl40.
- **Consequence 2.** Among CD8 cells within 15 µm of tumour, 34% are flagged if the nearest cancer cell is B7H4+, against 25% if it is B7H4−. B7H4+ cancer cells have brighter keratin (median 0.64 vs 0.48). This is what makes the cleaned CD8 B7-H4 contrast circular.

## Results side by side

Cliff's δ is NR minus R (positive means higher in non-responders), with patient bootstrap 95% CI and p in brackets. The full table is `output/side_by_side.csv`; the plot is `output/forest.png`.

| Result | orig | rmS | rlS | rm40 | rl40 | rm30 | rl30 |
|---|---|---|---|---|---|---|---|
| **Cross-PCF CD8 to Cancer cell, mean g 10–180 µm** | +0.24 (−0.05, +0.52) [p .11] | +0.20 (−0.10, +0.47) | +0.24 (−0.06, +0.51) | +0.16 (−0.13, +0.44) | +0.12 (−0.18, +0.40) | +0.10 (−0.19, +0.38) | −0.09 (−0.38, +0.20) |
| Cross-PCF CD8 to all tumour | +0.22 (−0.07, +0.49) | +0.22 (−0.08, +0.49) | +0.25 (−0.04, +0.53) | +0.16 (−0.13, +0.44) | +0.14 (−0.16, +0.42) | +0.08 (−0.22, +0.35) | −0.09 (−0.38, +0.21) |
| NE CD8 – Memory CD4 | −0.40 (−0.65, −0.12) [.009] | −0.40 (−0.65, −0.12) | −0.41 (−0.65, −0.14) | −0.32 (−0.58, −0.04) | −0.37 (−0.63, −0.10) | −0.24 (−0.51, +0.05) | −0.34 (−0.60, −0.06) |
| NE CD8 – Cancer cell Prol | +0.40 (+0.11, +0.67) [.008] | +0.41 (+0.12, +0.68) | +0.46 (+0.18, +0.72) | +0.29 (−0.00, +0.57) | +0.37 (+0.09, +0.64) | +0.27 (−0.02, +0.55) | +0.31 (+0.03, +0.58) |
| NE Macrophage + HLA – Cancer | +0.26 (−0.06, +0.55) [.09] | +0.26 (−0.06, +0.55) | +0.19 (−0.11, +0.49) | +0.16 (−0.16, +0.47) | +0.07 (−0.24, +0.38) | +0.15 (−0.18, +0.47) | −0.03 (−0.35, +0.29) |
| NE B7H4 cancer – Cancer | −0.11 (−0.39, +0.19) [.49] | −0.11 | −0.10 | −0.09 | −0.06 | −0.06 | +0.00 |
| NE B7H4 cancer Prol – Cancer | −0.27 (−0.54, +0.03) [.08] | −0.27 (−0.54, +0.03) | −0.24 (−0.51, +0.06) | −0.21 (−0.49, +0.09) | −0.04 (−0.32, +0.26) | −0.17 (−0.46, +0.12) | +0.01 (−0.28, +0.31) |
| Abundance Regulatory T cell | −0.12 (−0.40, +0.19) [.43] | −0.46 (−0.71, −0.17) | −0.28 (−0.55, +0.02) | −0.53 (−0.76, −0.27) | −0.52 (−0.75, −0.26) | −0.52 (−0.76, −0.26) | −0.54 (−0.76, −0.28) |
| Abundance CD8 T cell | +0.16 (−0.14, +0.45) [.29] | +0.09 | +0.10 | −0.24 (−0.52, +0.06) | −0.25 (−0.52, +0.04) | −0.26 | −0.24 |
| Abundance APC | −0.22 (−0.51, +0.08) [.15] | −0.19 | −0.21 | −0.14 | −0.15 | −0.14 | −0.12 |

- **tregStrict** (published labels, Treg = CD3+ CD4+ B7-H4 ≤ 0.70): Treg abundance −0.42 (−0.68, −0.12), p = 0.006.
- **NonCl Monocyte and M2 macrophage abundance** stay within ±0.1 of the original in every scenario, and every CI spans 0.

**B7-H4+ vs B7-H4− tumour, paired within patient.** Values are rank-biserial r (95% CI) of log2(B7H4+ / B7H4−). Negative means the effector sits nearer B7H4− tumour.

| Effector, statistic | orig | rmS | rlS | rm40 | rl40 |
|---|---|---|---|---|---|
| CD8, O/E 20 µm | −0.01 (−0.30, +0.26) | −0.84 (−0.96, −0.67) | −0.44 (−0.67, −0.16) | −0.88 | −0.92 |
| CD8, cross-PCF 10–30 µm | +0.19 (−0.09, +0.47) | −0.54 (−0.75, −0.30) | −0.01 (−0.28, +0.28) | −0.60 | −0.76 |
| NK/CD8, O/E 20 µm | −0.57 (−0.77, −0.33) | −0.66 (−0.84, −0.44) | −0.72 (−0.87, −0.53) | −0.72 | −0.82 |
| NK/CD8, cross-PCF 10–30 µm | −0.24 (−0.49, +0.06) | −0.27 (−0.52, +0.02) | −0.33 (−0.58, −0.04) | −0.39 | −0.54 |

The NR vs R interaction (Cliff's δ) spans 0 in every scenario shown for CD8 (−0.12 to +0.14) and for NK/CD8 O/E (−0.17 to −0.25). The single exception across all seven scenarios is NK/CD8 cross-PCF under rm30 (−0.32, −0.60 to −0.03).

## Caveats

1. **The cross-PCF here is patient-level, not the published curve.** The published curves (SpOOx `average_by_condition`) pool all CD8 cells of a response group, so large-ROI patients dominate. Here each patient's CD8 cells are pooled and patients are compared. The estimator is the SpOOx one: dr 10 µm, rectangular domain edge correction. I checked it against `utils_alt.crossPCF` on Leap011_1 and the values agree to 3 decimals. On the published labels the patient-level difference is already not significant, so the Fig. 4B text should not claim a patient-level difference on the strength of the cross-PCF alone, whatever the labels.
2. **Flags mark signal, not identity.** The spillover diagnostic suggests most flagged cells are T cells with contaminating epithelial signal. Removal and relabelling therefore bracket the effect of annotation error but are not corrections. With removal at 0.40 or 0.30, 29% to 38% of all pre-treatment cells go, including a quarter to a half of stroma.
3. **The Table S1 E-cadherin cut-offs are not specific on this scale.** Marker values are normalised per batch and patient and are compressed: median Pan-keratin is 0.48 in Cancer cell and 0.42 in CD8 T cell. The stroma-calibrated flag (aS) was added after seeing this, so it is a post hoc choice. It is reported alongside, not instead of, the briefed cut-offs.
4. **Treg resolution is weak.** CD3/CD4 positivity has no Table S1 value; I used the p90 of non-immune cells, and the (b) flag rate is 74% to 87% across p75 to p95. Strict Tregs are rare: 2,561 pre-treatment cells, about 4 per ROI. This agrees with `treg_bcell_resolvability/SUMMARY.md`, which judged the label not resolvable.
5. **The TDA B7-H4 analysis was not re-run.** I used the brief's fallback: `cd8_mixing/b7h4_contact.py`, imported unchanged and run on each scenario's labels. Its CD8 result after cleaning is confounded by the flag itself (see the spillover section).
6. **NE was recomputed, not taken from the pickle.** I recomputed it with squidpy 1.6.5 (`coord_type='grid'`, 1,000 permutations, seed 0). On three ROIs it matches the published pickle to within permutation noise. Patients were aggregated by Patient_ID rather than LEAP_ID, so the original-label results differ slightly from the published U statistics.
7. **Nothing here was checked against images.** Luciana's planned image review of Leap034 and Leap032_9 is the right way to separate misclassified tumour from diffuse keratin signal there.
