# Neighbourhood enrichment regenerated from the final labels

*18 December 2026. Script: `ne_regen.py` (steps `compute`, `figures`, `stats`, `s3x`). Everything below is written under `output/ne_regen/`. No existing file was modified, and nothing was committed.*

## Why the stored matrices differed from my earlier recomputation

**The stored matrices were built with Unassigned cells removed.**
- The stored files (`CellTable_CleanCohort/neighbours_matrix_{pretreatment,nonresponders}.pkl`, 26 June 2025) were made by `Neighbourhood_Enrichment.ipynb` from `updated_cell_table_Ki67.csv` (19 June 2025). So they use the same label table as now.
- The notebook loads cells via `phenotyping_utils.generate_anndata_from_cell_table`, which drops Unassigned cells before the graph is built. The stored matrices contain 20 cell types and no Unassigned.
- `ne.py` and `fig5c.py` kept Unassigned (`B cell`) as a cluster in the graph. That shifts the z-scores of other pairs.
- I tested this on 25 non-responder ROIs:
  - With Unassigned kept, z differs from the stored value by a mean of +0.37 to +0.54 for the Fig. 5C pairs.
  - With it removed, the mean difference is +0.03 to +0.06, and the median absolute difference is 0.06 to 0.08. That is the size of the permutation noise between two seeds of the same run (median 0.03 to 0.05).
- **Ruled out:**
  - Coordinates: both use (centroid-0, centroid-1).
  - NE settings: both use a grid graph and 1,000 permutations; only the seed differs.
  - Label version: same table.
  - ROI set: the stored pre-treatment file also holds LEAP149/150 and the 5 revision-excluded ROIs, but the figure code already filters them out.

**The new matrices** follow the stored procedure: Unassigned removed, manuscript label names, grid graph, 1,000 permutations, NaN set to 0. The seed is fixed at 0, and only the 808 revision-cohort ROIs are included. They are built for three label sets:

| Label set | File |
|---|---|
| Published labels | `neighbours_matrix_orig_2026-12-18.pkl` |
| Flagged cells removed (stroma 95th percentile, `flag_anyS`) | `neighbours_matrix_rmS_2026-12-18.pkl` |
| Treg restricted to CD3+ CD4+ B7-H4-low | `neighbours_matrix_tregStrict_2026-12-18.pkl` |

Each is a dict from fov to DataFrame, the same format as the stored files, so the figure code can read them directly.

## Figures, made with the existing code

`fig4a_ne_pairs.py` and `ne_figures.py` were run unchanged, with input paths pointed at `neighbours_matrix_orig_2026-12-18.pkl` and output folders redirected.

- **`output/ne_regen/figures/`**:
  - Fig. 4A, the six pairs in the committed script (`fig4a_ne_pairs_smart-none.*`).
  - Fig. 5C (`fig5C_ne_prepost.*`).
  - Figs. S4-2A/B, S5-1B/C and S5-2, and Table 1.
- **`output/ne_regen/figures_prespecified_cd8_pairs/`**: the same Fig. 4A code with only Memory CD4 : CD8 and Cancer cell Prol : CD8, with its own BH.
- **`output/ne_regen/fig_s3x_2026-12-18.{png,pdf}`**: Fig. S3-X, with the panel C NE rows from the new matrices.
  - The Cancer : Macrophage + HLA row is dropped because that pair is out of the paper.
  - The current `output/fig_s3x.*` is unchanged.

All statistics, including the old stored matrices run through the same tests, are in `output/ne_regen/ne_regen_stats.csv`.

## Old (stored) vs new, published labels, and new with flagged cells removed

Mann-Whitney U on per-patient mean z; Cliff's δ with patient bootstrap 95% CI (10,000 resamples); BH within each set.

### Fig. 4A (six pairs, BH across six). Non-responders minus responders, n = 25 NR / 37 R (24 / 37 for M2 pairs)

| Pair | Old: U, p, q, δ (CI) | New: U, p, q, δ (CI) | New, flagged removed: U, p, q, δ (CI) |
|---|---|---|---|
| CD8 T cell : Cancer cell | 602, 0.046, 0.28, +0.30 (+0.01, +0.58) | 602, 0.046, 0.28, +0.30 (+0.01, +0.58) | 621, 0.023, 0.14, +0.34 (+0.06, +0.61) |
| NK/CD8 : Cancer cell | 493, 0.67, 0.80, +0.07 (−0.24, +0.36) | 499, 0.61, 0.73, +0.08 (−0.22, +0.37) | 502, 0.58, 0.69, +0.09 (−0.22, +0.37) |
| Macrophage M2 : CD8 T cell | 367, 0.26, 0.52, −0.17 (−0.47, +0.13) | 360, 0.22, 0.44, −0.19 (−0.48, +0.11) | 358, 0.21, 0.54, −0.19 (−0.48, +0.11) |
| Macrophage M1 : CD8 T cell | 370, 0.19, 0.52, −0.20 (−0.49, +0.10) | 369, 0.18, 0.44, −0.20 (−0.48, +0.09) | 385, 0.27, 0.54, −0.17 (−0.46, +0.13) |
| Fibroblast : Macrophage M2 | 454, 0.89, 0.89, +0.02 (−0.28, +0.31) | 449, 0.95, 0.95, +0.01 (−0.29, +0.31) | 472, 0.69, 0.69, +0.06 (−0.24, +0.35) |
| Fibroblast : CD8 T cell | 410, 0.46, 0.68, −0.11 (−0.39, +0.18) | 407, 0.43, 0.65, −0.12 (−0.40, +0.18) | 432, 0.67, 0.69, −0.07 (−0.35, +0.23) |

### Prespecified CD8 pairs (BH across two)

| Pair | Old | New | New, flagged removed |
|---|---|---|---|
| Memory CD4 T cell : CD8 T cell | 291, 0.014, 0.014, −0.37 (−0.63, −0.09) | 291, 0.014, 0.014, −0.37 (−0.63, −0.09) | 289, 0.013, 0.013, −0.38 (−0.63, −0.10) |
| Cancer cell Prol : CD8 T cell | 657, 0.005, 0.011, +0.42 (+0.14, +0.68) | 646, 0.009, 0.014, +0.40 (+0.11, +0.66) | 649, 0.008, 0.013, +0.40 (+0.12, +0.67) |

### Fig. 5C (BH across four). Post minus pre, non-responders, n = 25 pre / 21 post, 20 matched

Each cell gives MWU U, p, q; Cliff's δ (CI); then the Wilcoxon signed-rank W, p, q and the matched rank-biserial (CI).

| Pair | Old | New | New, flagged removed |
|---|---|---|---|
| Macrophage M1 : Memory CD4 T cell | 123, 0.002, 0.004; +0.53 (+0.23, +0.79); W 36, p 0.008, q 0.011; rb +0.66 (+0.22, +0.94) | 120, 0.002, 0.003; +0.54 (+0.25, +0.80); W 32, p 0.005, q 0.010; rb +0.70 (+0.29, +0.96) | 121, 0.002, 0.008; +0.54 (+0.24, +0.80); W 32, p 0.005, q 0.019; rb +0.70 (+0.30, +0.96) |
| Antigen presenting cell : Regulatory T cell | 66, 0.00002, 0.00006; +0.75 (+0.51, +0.94); W 17, p 0.0004, q 0.002; rb +0.84 (+0.56, +1.00) | 68, 0.00002, 0.00008; +0.74 (+0.51, +0.93); W 22, p 0.001, q 0.004; rb +0.79 (+0.47, +1.00) | n 19 / 17 (12 matched): 104, 0.071, 0.12; +0.36 (−0.02, +0.70); W 13, p 0.043, q 0.057; rb +0.67 (+0.10, +1.00) |
| Cancer cell Prol : CD8 T cell | 367, 0.022, 0.029; −0.40 (−0.68, −0.08); W 33, p 0.006, q 0.011; rb −0.69 (−0.95, −0.29) | 359, 0.034, 0.046; −0.37 (−0.66, −0.04); W 40, p 0.014, q 0.018; rb −0.62 (−0.91, −0.19) | 337, 0.10, 0.12; −0.28 (−0.60, +0.05); W 38, p 0.011, q 0.021; rb −0.64 (−0.94, −0.20) |
| Macrophage M1 : Fibroblast | 190, 0.11, 0.11; +0.28 (−0.06, +0.59); W 71, p 0.22, q 0.22; rb +0.32 (−0.19, +0.71) | 188, 0.10, 0.10; +0.28 (−0.05, +0.59); W 69, p 0.19, q 0.19; rb +0.34 (−0.17, +0.73) | 192, 0.12, 0.12; +0.27 (−0.07, +0.58); W 66, p 0.15, q 0.15; rb +0.37 (−0.11, +0.77) |

The Treg restricted to CD3+ CD4+ version of APC : Regulatory T cell gives n 20 / 17 (13 matched): U 120, p 0.13, δ +0.29 (−0.08, +0.65); W 32, p 0.38, rb +0.30 (−0.34, +0.78).

### Fig. S3-X panel C, NE rows. NR minus R, published labels → flagged removed

| Pair | Published labels | Flagged removed |
|---|---|---|
| Memory CD4 T cell : CD8 T cell | −0.37 (−0.63, −0.09) | −0.38 (−0.63, −0.10) |
| Cancer cell Prol : CD8 T cell | +0.40 (+0.11, +0.66) | +0.40 (+0.12, +0.67) |
| B7H4 Cancer cell : Cancer cell | −0.11 (−0.39, +0.18) | −0.11 (−0.40, +0.18) |

The earlier panel C values, which kept Unassigned in the graph, were −0.39 / −0.39, +0.40 / +0.41 and −0.10 / −0.11. Panel C therefore barely moves. Its row labels still say "(Fig. 4A)" for these pairs; that needs updating now that Fig. 4A has different pairs.

## What changes a claim

- **The regenerated published-label results reproduce the stored ones.** The largest change is Fig. 5C Cancer cell Prol : CD8, where the Mann-Whitney p goes from 0.022 to 0.034 and q from 0.029 to 0.046. It is still significant.
- **Fig. 4A.** No pair passes BH, either with the stored or the regenerated matrices. CD8 T cell : Cancer cell is nominally p 0.046 (q 0.28). With flagged cells removed it is p 0.023, still q 0.14.
- **Prespecified CD8 pairs.** Both are significant (q 0.014) and unchanged by removing flagged cells.
- **Fig. 5C, flagged cells removed (same conclusions as `FIG5C.md`, now on the matched procedure):**
  - **APC : Regulatory T cell** does not survive. q goes from 0.0001 to 0.12, and with Treg restricted to CD3+ CD4+ it is p 0.13. Any text that leans on this pair needs a caveat.
  - **Cancer cell Prol : CD8** holds in the paired test (q 0.021) but not in the unpaired test the figure reports (q 0.12).
  - **Macrophage M1 : Memory CD4** holds.
  - **Macrophage M1 : Fibroblast** is not significant, as before.
- **Superseded files.** `FIG5C.md`, `ne.py` / `ne_stats.csv` and the NE rows in `ROI_QC.md` were computed with Unassigned kept in the graph. They are superseded by this file. Their conclusions do not change.
