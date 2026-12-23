# Manuscript figure scripts (revision)

One script per group of panels. Data panels use the 808-ROI revision cohort
defined in `revision_cohort.py` (pre-treatment subset: 593 ROIs, 62 patients).
Outputs go to `figures/manuscript/replots/` (PNG at 300 dpi, PDF, and CSVs of
the plotted numbers and tests), which is not tracked.

Run from this folder with the `imc_analysis` environment. The first run reads
the 8 GB cell table once into `cache/` (not tracked).

| Panel | Script | Notes |
|---|---|---|
| 2A | `image_panels.py --only 2A` | Workstation (image data under `/mnt/data/Delta_Tissue/IMC`) |
| 2B, S2-1A | `clahe_batch_eval/06_umap_s2_1.py` | Workstation for the embedding; `--replot-from` redraws locally |
| 2C | `image_panels.py --only 2C` | Workstation |
| S2-2 | `clahe_batch_eval/03_metrics.py`, `04_figures.py`, `05_assemble_fig_s2_2.py` | See `clahe_batch_eval/SUMMARY.md` |
| 3D, 3E | `fig3de_abundance.py` | |
| S3-1A | `phenotyping_figures.py --only S3-1A` | Committed Pixie artefact, 12 initial clusters |
| S3-1B | `phenotyping_figures.py --only S3-1B` | Table S1 splits on final labels |
| S3-2 | `phenotyping_figures.py --only S3-2` | All cells; the derived Carboplatin channel is left out |
| S3-X | `celltype_confidence/fig_s3x.py` | |
| 4A | `fig4a_ne_pairs.py` | Six prespecified pairs |
| 4B | `tda_pilot/fig_b7h4_main.py --what field` | On the tda-pilot branch |
| S4-1A, B, C, D | `cell_counts.py` | |
| S4-2A, B | `ne_figures.py` | |
| S4-2C | `phenotyping_figures.py --only S4-2C` | Cell-level ranking; patient-level test in the CSV |
| S4-3 | `celltype_confidence/fig_s4_3_v5.py` | Builds on `celltype_confidence/fig_s3x.py` |
| S4-4 | `cd8_mixing/fig_s4_4_v2.py` | |
| 5B | `cell_counts.py` | Medians of per-ROI ratios, as the legend states |
| 5C | `ne_figures.py` | |
| S5-1A | `cell_counts.py` | |
| S5-1B, C | `ne_figures.py` | |
| S5-2, Table 1 | `ne_figures.py` | |
| 6A | `image_panels.py --only 6A` | Workstation; Leap001_8, matched to the published panel |
| 6B, S6-1 | `fig6_collagen_shape_2026-12-23.py` | Imports `fig6_collagen_2026-12-23.py`. Anisotropy corrected for ROI shape; circular variance from doubled angles |

Manual (schematics, tables, image montages): 1A to 1C, S1, 3A, 3B, 3C, 4B images,
5A, S2-1B, S2-1C, S3-1C, Table S1.
