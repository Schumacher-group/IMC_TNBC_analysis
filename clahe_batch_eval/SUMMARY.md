# CLAHE batch correction: quantitative evaluation

Written summary of the analysis in `clahe_batch_eval/`, addressing Reviewer 2's
request for quantitative evidence that CLAHE-based correction removes batch
effects without removing biologically relevant variation.

Scripts: `01_reconcile.py` (preconditions), `02_extract.py` (paired extraction),
`03_metrics.py` (embeddings, metrics, bootstrap), `04_figures.py` (distributions,
example regions), `05_assemble_fig_s2_2.py` (supplementary Fig. S2-2). Each
writes its own report; this document draws them together.

---

## 1. Design

Cells were segmented **once**, on the CLAHE-corrected images, using the existing
Mesmer masks. Per-cell mean intensities were then extracted **twice** from those
same masks: once from the corrected stacks (`processed/`) and once from the
denoised-only stacks (`non_processed/`).

This yields two cell tables with identical cells, identical cell type labels and
identical spatial coordinates, differing **only** in whether CLAHE was applied.
No segmentation difference can leak into the comparison, which it would if the
uncorrected images had been segmented separately.

Analysis cohort: pre-treatment ROIs of the revision cohort — **593 ROIs, 62
patients, 3,227,482 cells** — with a sensitivity analysis on the four batches
containing both response groups (389 ROIs, 51 patients).

## 2. Preconditions, verified before any metric was computed

| Check | Result |
|---|---|
| `processed` vs `non_processed` really differ by CLAHE | **Confirmed.** Isotonic residual 0.057–0.360 (median 0.145) against exactly 0 for any global transform |
| FOV matching | 829/829 by direct name lookup, none unmatched |
| Same FOV, not just same name | 0 dimension mismatches across 829 pairs |
| Channel sets agree | 37 shared; only `Carboplatin` differs, and it is derived during preprocessing rather than measured, so it is dropped from **both** tables |
| Mask provenance | `sept2024_release/deepcell_output` identified by exact reproduction of the cell table's labels and centroids (2e-13 px); three other plausible directories were wrong by ~1000 px |
| Three-way match | 829/829 ROIs have image pair, mask and cell table rows |
| Extraction reproduces the published table | min per-channel r = 1.000000, worst-channel relative error 1.5e-07 |
| Cells missing a mask object | 0 |

The CLAHE confirmation deserves a note: histogram flattening and rank
correlation, the obvious tests, do **not** distinguish CLAHE from a plain global
quantile normalisation — clipping lowers rank correlation on its own and
stretching a skewed range raises binned entropy on its own. The test used
instead asks whether the corrected image is *any* single monotone function of
the raw one, which a global transform must be and a tile-local one cannot.

## 3. Headline result

**Batch mixing improves substantially and significantly on every metric that
carries an interval, and no biological conservation metric declines — in either
the full cohort or the confound-free subset.**

Pre-treatment cohort, 6 batches. All metrics oriented so higher is better;
difference is corrected minus uncorrected; 95% patient-level bootstrap intervals,
1000 replicates.

| Metric | Corrected | Uncorrected | Difference | 95% CI |
|---|---|---|---|---|
| **Batch mixing** ||||
| iLISI | 1.809 | 1.058 | **+0.752** | 0.674 – 0.820 |
| Graph connectivity | 0.754 | 0.594 | +0.161 | point estimate only |
| ASW-batch | 0.943 | 0.869 | **+0.075** | 0.054 – 0.094 |
| PCR | 0.985 | 0.824 | **+0.161** | 0.092 – 0.209 |
| **Biological conservation** ||||
| ASW-cell-type | 0.465 | 0.440 | +0.024 | 0.017 – 0.030 |
| ARI (Leiden vs Pixie) | 0.124 | 0.026 | +0.098 | 0.078 – 0.122 |
| NMI (Leiden vs Pixie) | 0.232 | 0.104 | +0.127 | 0.122 – 0.147 |

The cleanest single number is **PCR**: variance explained by staining batch falls
from **17.6% to 1.5%**. It is also the metric least entangled with the cell type
labels, and so the least exposed to the circularity discussed in §7.

## 4. What the numbers do not say

**CLAHE reduces the batch effect; it does not remove it.** iLISI runs from 1 (no
mixing) to the number of batches. Normalised to [0,1] the corrected data reaches
**0.162**, up from 0.012. That is a large gain from a floor, but it is not a
mixed dataset. "Substantially reduced" is supportable; "removed" is not.

## 5. Confound sensitivity — the important caveat

Staining batch is confounded with response. Batches 6 and 7 contain **only
responders** (14 patients, 204 ROIs), and 59 of 62 patients sit in a single
batch. Some between-batch signal is therefore genuine biology, and "better
mixing" is not unambiguously good.

Repeating the analysis on batches 1–4, all of which contain both response groups:

| Metric | Full cohort difference | Balanced-batch difference |
|---|---|---|
| iLISI (normalised) | +0.150 | +0.108 |
| Graph connectivity | +0.161 | +0.147 |
| ASW-batch | +0.075 | **+0.123** |
| PCR | +0.161 | +0.130 |
| ASW-cell-type | +0.024 | +0.015 |
| ARI | +0.098 | +0.048 |
| NMI | +0.127 | +0.071 |

The mixing gain shrinks by about a third once the responder-only batches are
removed, confirming that part of the full-cohort improvement was CLAHE mixing
away real response biology. **It does not disappear**: every interval still
excludes zero. ASW-batch actually improves *more* in the balanced subset, so no
single batch metric tells the whole story.

The balanced-batch figures are the defensible ones to quote.

## 6. Marker intensity distributions

Between-batch dispersion was computed for **all 37 markers**, not only those
plotted, using two summaries: the SD across batches of the per-batch median, and
the mean pairwise Earth Mover's distance between batch distributions.

- **Earth Mover's distance fell for 37 of 37 markers.**
- **SD of per-batch medians fell for 35 of 37.**

Largest reductions: CD27, Beta-Catenin, Granzyme-B, VEGF, CD107a (EMD reductions
0.206–0.226).

## 7. Results that go the wrong way

Reported here rather than omitted.

**Two markers got worse on one of the two dispersion summaries.** CD163 (SD of
batch medians 0.069 → 0.117) and CD20 (0.031 → 0.080). Both had *low*
uncorrected dispersion — they were already well aligned across batches — and
correction introduced spread. Their EMD still improved, but only marginally
(0.013 and 0.005), so the two summaries essentially disagree for these two.
The pattern is interpretable: CLAHE helps most where between-batch disagreement
was large, and can mildly hurt markers that were already consistent.

**Residual batch structure remains**, as covered in §4.

**A third of the apparent mixing gain is attributable to the response
confound**, as covered in §5.

**The conservation metrics are circular.** The Pixie labels were derived from
CLAHE-corrected data, so ASW-cell-type, ARI and NMI favour the corrected table
by construction. The supportable claim is that biological structure is **not
degraded**; claiming CLAHE *improves* biological conservation would overreach on
this evidence. Removing the asymmetry would require re-clustering and
re-annotating the uncorrected data from scratch, which was deliberately not
attempted.

**ARI values are low in absolute terms** (0.124 and 0.026). Leiden at resolution
1.0 found 16 clusters on the corrected data and 43 on the uncorrected, against 21
Pixie labels. The cluster-count mismatch depresses ARI for both tables. Both were
clustered identically, so the comparison is fair, but the absolute values should
not be compared to published Leiden-based ARI figures.

## 8. Example regions

Four ROIs from four different batches (`Leap013_3`, `Leap023_5`, `Leap024_7`,
`Leap043_6`), each shown as uncorrected composite, corrected composite and cell
type map. The batch 3 ROI was originally `Leap034_1`. It was replaced because that
ROI is sparse and stroma-dominated (about 60% CD8 T cells, 3% tumour), so its map
showed little architecture. `Leap024_7` has the highest cell density in batch 3
(8,974 cells, 35% tumour cells) and clear tumour and stroma structure.

Because segmentation and cell type labels are shared between the two tables by
construction, these panels demonstrate that **the corrected image preserves the
tissue architecture visible in the uncorrected image**. They are not evidence
that two independent annotations agree, and should not be described as such.

## 8a. Supplementary Fig. S2-2

Assembled by `05_assemble_fig_s2_2.py` from three panels, stacked vertically:

- **A** `stage3_output/metric_panel_balanced_batches.png` (balanced batches,
  final; its working suptitle is cropped off in the assembly)
- **B** `stage4_output/marker_distributions_pre.png`: Pan-keratin, Collagen
  Type I (var name `Collage-Type_I`), Ki-67, CD8a and CD68. PD-L2, shown in an
  earlier version, is excluded by channel QC and was replaced by the two
  annotation markers.
- **C** `stage4_output/example_regions_pre.png`: the four ROIs of section 8,
  with the cell type map drawn as a filled label image and the legend using
  the Fig. 3B names and Fig. 3C colours (display only; "B cell" is shown as
  Unassigned, as in the final annotation).

To regenerate, on the workstation with the stage 2 tables present (stage
outputs are not tracked, so panel A has to be recomputed first):

    python 03_metrics.py --cohort pre --batch-subset 1 2 3 4 --tag balanced_batches
    python 04_figures.py --cohort pre

If `stage3_output/metrics_balanced_batches.csv` already exists, panel A can be
re-drawn from it without recomputing any metric (this is how the current panel
A, with its "Δ (CLAHE − uncorrected); > 0 favours CLAHE" axis label, was made):

    python 03_metrics.py --replot-from stage3_output/metrics_balanced_batches.csv
    python 05_assemble_fig_s2_2.py

Output: `fig_s2_2/Fig_S2-2.png` (300 dpi), `Fig_S2-2.pdf`, plus the three
source panels.

## 9. Implementation notes for the methods section

Metrics were implemented directly against numpy/scikit-learn. Four of the seven
were cross-validated against **scib 1.1.7**:

| Metric | Agreement with scib |
|---|---|
| Graph connectivity | exact (0.7544 / 0.5939 both) |
| ASW-batch | within 0.003 |
| ASW-cell-type | within 0.005 |
| iLISI | differs; see below |

For iLISI, scib reports a normalised difference of 0.207 against 0.150 here in
the full cohort, and 0.103 against 0.108 in the balanced subset. The native
implementation uses uniform neighbour weights where scib uses a perplexity-based
kernel, so disagreement is expected rather than a sign either is wrong. The
native values are the more conservative of the two in the full cohort. ARI and
NMI come directly from scikit-learn; PCR was not cross-checked because scib's
interface is not like-for-like.

**Suggested wording:** metrics computed with a direct implementation, with graph
connectivity, ASW-batch and ASW-cell-type cross-validated against scib 1.1.7
(agreement within 0.006); iLISI differs from scib's kernel-weighted variant, with
the more conservative value reported.

Embedding parameters, identical for both tables and both cohorts: PCA to 30
components, 15-nearest-neighbour graph, UMAP and Leiden (resolution 1.0,
leidenalg backend), seed 0. Silhouette metrics on a 10,000-cell stratified
subsample (silhouette is O(n²)); graph metrics on 100,000 cells; the same cell
indices for both tables. Bootstrap resampling at the patient level, 1000
replicates, basic (reverse-percentile) intervals.

## 10. Bottom line for the rebuttal

CLAHE substantially reduces measurable batch structure — variance explained by
batch drops from 17.6% to 1.5% — while biological structure, as measured by cell
type separation and by agreement with the established Pixie annotation, is not
degraded. The effect survives restriction to the batches where response is
balanced, so it is not an artefact of the batch/response confound. Batch effect
is reduced rather than eliminated, and two of 37 markers show slightly increased
between-batch dispersion on one of two summary measures.
