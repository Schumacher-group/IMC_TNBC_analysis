# ROI-level QC for over-amplified, poorly separated ROIs

*18 December 2026. Follows Luciana's image review of Leap032_9 and Leap034_1. Both are weakly stained, collagen-rich ROIs where contrast adjustment amplified background, so CD8a and Pan-keratin became near-saturated and hard to tell apart. Leap042_6 is her example of an ROI that processed well. Script: `roi_qc.py`. Per-ROI table: `output/roi_qc_metrics.csv`. Results: `output/roi_qc_stats.csv`. Plot: `output/roi_qc.png`. Nothing existing was changed.*

## Metrics (pre-treatment cohort, 593 ROIs, published labels, whole-cell intensities)

| Metric | Definition |
|---|---|
| `auc_keratin` | AUROC of Pan-keratin, cancer cells (four cancer labels) vs CD8 T cells. 1 means perfect separation; 0.5 means none; below 0.5 means the labelled CD8 T cells are brighter for keratin than the labelled cancer cells. Requires at least 20 of each, which all 593 ROIs meet. |
| `auc_cd8a` | AUROC of CD8a, CD8 T cells vs cancer cells. |
| `stroma_keratin`, `stroma_cd8a` | Median in fibroblasts and endothelial cells: the signal in cells that should be negative. This is a background proxy on the processed data. |
| `keratin_contrast` | Median Pan-keratin in cancer cells minus that in stroma. |
| `collagen_frac` | Fibre area divided by ROI area, from `results_analysis/collagen/.../fiber_object_table.csv`. |
| `flag_noncancer`, `flag_cd8` | Fraction flagged at the stroma 95th percentile threshold, as in Fig. S3-X. |

**Not done: the CLAHE/uncorrected background ratio.** The uncorrected (denoised, no CLAHE) per-cell table, `adata_uncorrected.h5ad` from `clahe_batch_eval/02_extract.py`, was built on the Linux machine (`/mnt/data/...`) and is not on this Mac. Neither are the `non_processed/` images. That metric can be added if the file is copied over (about 4 million cells by 37 markers).

## Where the named ROIs fall (value, percentile among 593 ROIs)

| ROI | Batch | auc_keratin | auc_cd8a | stroma_cd8a | collagen_frac | flag_cd8 |
|---|---|---|---|---|---|---|
| Leap032_9 (bad) | 3 | 0.46 (p15) | 0.59 (p19) | 0.35 (p42) | 0.23 (p47) | 0.37 (p86) |
| Leap034_1 (bad) | 3 | 0.35 (p3) | 0.67 (p38) | 0.48 (p77) | 0.28 (p96) | 0.25 (p67) |
| Leap034_2 to _9 | 3 | 0.33 to 0.53 (p1 to p23) | 0.51 to 0.70 (p9 to p45) | 0.41 to 0.52 (p59 to p86) | 0.24 to 0.28 (p56 to p97) | 0.21 to 0.31 (p59 to p79) |
| Leap042_6 (good) | 4 | 0.95 (p93) | 0.92 (p90) | 0.31 (p33) | 0.21 (p34) | 0.02 (p8) |

- **Keratin separability separates Luciana's bad examples from the good one cleanly.** All ten Leap032_9 and Leap034 ROIs are in the bottom quarter of `auc_keratin`, and Leap042_6 is in the top decile. CD8a separability points the same way, less sharply.
- **Leap034 is collagen-rich.** Its ROIs sit at the 56th to 97th percentile of collagen fraction, and its stromal CD8a is high (59th to 86th percentile). Leap032_9 is average on both. Across all ROIs, collagen fraction barely tracks separability (Spearman ρ +0.11). Stromal CD8a tracks it (ρ −0.49), and so does stromal keratin, but only weakly (ρ −0.10).
- **Low separability is the same thing the flags measure.** `auc_keratin` correlates ρ −0.88 with the CD8 flagged fraction. In other words, the ROIs where CD8 T cells carry keratin are the ROIs where keratin does not separate the two labels.

## The rule

- **The rule chosen in advance from the distribution's shape excludes nothing.** It was the Tukey lower fence (Q1 − 1.5 IQR). The distribution is broad, not a bulk with a few outliers: median 0.71, Q1 0.54, Q3 0.86, deciles 0.42 / 0.50 / 0.57 / ... / 0.93. So the fence falls at 0.07 and excludes no ROIs.
- **The rule used: `auc_keratin` < 0.5.** It is chance level, fixed without reference to the results. It means that in that ROI the cells labelled CD8 T cell are, on average, brighter for keratin than the cells labelled cancer.
  - It fails Leap032_9 and 7 of the 9 Leap034 ROIs. Leap034_2 (0.50) and Leap034_4 (0.53) pass narrowly. Leap042_6 passes.
- **How much it removes.** **119 of 593 ROIs (20%) fail, from 33 of 62 patients.**
  - By response: 49 of 160 non-responder ROIs and 70 of 433 responder ROIs.
  - By batch: 1 16/73, 2 12/37, 3 12/22 (55%), 4 50/257, 6 28/174, 7 1/30.
  - Only one patient loses all their ROIs: patient 1 (LEAP001, non-responder). That leaves 24 non-responders and 37 responders.
- **This failure mode is not confined to batch 3 or to these two patients.** Batch 3 has the highest failure rate, but most failing ROIs come from batches 4 and 6. The rule is therefore a coarse exclusion, not a targeted fix for the two ROIs Luciana inspected.

## Panel C results excluding failing ROIs

Patient-level Cliff's δ (non-responder minus responder), patient bootstrap 95% CI. "All" reproduces Fig. S3-X panel C exactly.

| Result | Published, all ROIs | Published, QC pass | Flagged removed, all ROIs | Flagged removed, QC pass |
|---|---|---|---|---|
| Cross-PCF CD8 T cell to cancer cell | +0.24 (−0.05, +0.52) | +0.23 (−0.07, +0.51) | +0.20 (−0.10, +0.47) | +0.20 (−0.10, +0.48) |
| NE CD8 T cell : Memory CD4 T cell | −0.39 (−0.65, −0.12) | −0.36 (−0.61, −0.07) | −0.39 (−0.65, −0.12) | −0.36 (−0.62, −0.08) |
| NE CD8 T cell : Cancer cell Prol | +0.40 (+0.11, +0.66) | +0.48 (+0.21, +0.73) | +0.41 (+0.12, +0.68) | +0.50 (+0.20, +0.75) |
| NE Cancer cell : Macrophage + HLA | +0.26 (−0.06, +0.55) | +0.27 (−0.06, +0.56) | +0.26 (−0.06, +0.55) | +0.26 (−0.06, +0.56) |
| NE B7H4 Cancer cell : Cancer cell | −0.10 (−0.39, +0.19) | −0.17 (−0.45, +0.13) | −0.11 (−0.39, +0.18) | −0.12 (−0.41, +0.18) |
| Regulatory T cell abundance | −0.12 (−0.40, +0.19) | −0.09 (−0.38, +0.21) | −0.46 (−0.71, −0.17) | −0.45 (−0.70, −0.17) |
| Regulatory T cell, CD3+ CD4+ B7-H4-low | −0.42 (−0.68, −0.12) | −0.37 (−0.64, −0.06) | | |
| CD8 T cell abundance | +0.16 (−0.14, +0.45) | +0.11 (−0.21, +0.41) | +0.09 (−0.21, +0.38) | +0.03 (−0.27, +0.33) |
| NK/CD8 near B7H4+ vs B7H4− tumour, NR vs R | −0.19 (−0.48, +0.12) | −0.27 (−0.55, +0.03) | −0.25 (−0.53, +0.06) | −0.31 (−0.58, −0.02) |

- **Nothing changes direction.** The two significant Fig. 4A pairs stay significant. CD8 to proliferating cancer gets stronger (+0.40 to +0.48). The Treg results are unchanged.
- **One CI moves just past 0:** NK/CD8 B7-H4 contrast by response, with flagged cells removed and QC-pass ROIs only (−0.31, −0.58 to −0.02). That is one of 16 comparisons and borderline. I would not report it as a new finding.
- **CD8 T cell abundance shrinks further towards 0** (+0.16 to +0.11 with published labels; +0.03 with flagged cells removed).

## Caveats

- `auc_keratin` is computed on the published labels. A low value can mean either of two things: over-amplified keratin in true CD8 T cells (Luciana's reading), or tumour cells mislabelled as CD8 T cells. The metric cannot tell them apart. Either way the ROI is one where the CD8/cancer distinction is unreliable.
- The rule is applied per ROI, on the same labels the downstream results use. It does not use the response labels or the panel C results.
- The background-amplification metric the brief asked for (CLAHE vs uncorrected) still needs the uncorrected table (see above).
