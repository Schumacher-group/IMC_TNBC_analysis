Cohort: 808 ROIs, 63 patients, 4,183,318 cells (all cells, no cell-level filter)
Timepoints (ROIs): {'pre': 593, 'post': 177, 'mid-early': 23, 'mid-late': 15}

## 0. Label reproduction check (whole-cell intensities)
- Regulatory T cell: min FOXP3 in child = 0.9600 (n=17,143); max FOXP3 in parents ['Memory CD4 T cell', 'B7H4 Cancer cell', 'B7H4 Cancer cell Prol'] = 0.9600 (n=612,999); child cells < t: 0, parent cells > t: 0
- B cell + HLA: min CD20 in child = 0.9800 (n=3,337); max CD20 in parents ['CD8 T cell', 'Antigen presenting cell'] = 0.9800 (n=1,041,626); child cells < t: 0, parent cells > t: 0

## 1. Cell counts
| cell type | ROI set | ROIs | patients | cells | % of all cells | per-ROI median | per-ROI IQR | per-ROI max | ROIs with 0 | ROIs with <10 | patients with 0 | per-ROI median % of cells |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Regulatory T cell | all 808 ROIs | 808 | 63 | 17143 | 0.41 | 16.5 | 6-31 | 106 | 43 | 280 | 0 | 0.343 |
| Regulatory T cell | pre-treatment ROIs | 593 | 62 | 13088 | 0.406 | 17 | 6-32 | 106 | 32 | 197 | 0 | 0.356 |
| Regulatory T cell | pre, Responder | 433 | 37 | 10177 | 0.424 | 19 | 9-32 | 100 | 12 | 121 | 0 | 0.368 |
| Regulatory T cell | pre, Non-Responder | 160 | 25 | 2911 | 0.351 | 10 | 3-29 | 106 | 20 | 76 | 0 | 0.306 |
| Regulatory T cell | post-treatment ROIs | 215 | 25 | 4055 | 0.424 | 14 | 4-30 | 100 | 11 | 83 | 0 | 0.314 |
| B cell + HLA | all 808 ROIs | 808 | 63 | 3337 | 0.0798 | 2 | 0-5 | 50 | 242 | 700 | 1 | 0.0398 |
| B cell + HLA | pre-treatment ROIs | 593 | 62 | 2560 | 0.0793 | 2 | 0-6 | 50 | 169 | 507 | 2 | 0.0421 |
| B cell + HLA | pre, Responder | 433 | 37 | 1961 | 0.0818 | 3 | 0-6 | 42 | 115 | 366 | 1 | 0.0468 |
| B cell + HLA | pre, Non-Responder | 160 | 25 | 599 | 0.0722 | 1 | 0-5 | 50 | 54 | 141 | 1 | 0.0309 |
| B cell + HLA | post-treatment ROIs | 215 | 25 | 777 | 0.0813 | 2 | 0-4 | 43 | 73 | 193 | 0 | 0.0364 |

## Regulatory T cell: FOXP3 (threshold 0.96)
  GMM [requested: Memory CD4 T cell + Treg, raw]: dBIC=21879, modes=2, P(high|t)=0.999, boundary=0.561
  GMM [requested: Memory CD4 T cell + Treg, logit]: dBIC=63611, modes=1, P(high|t)=0.962, boundary=0.002
  GMM [Table S1: + B7H4 Cancer cell (+Prol), raw]: dBIC=58637, modes=1, P(high|t)=0.996, boundary=0.567
  GMM [Table S1: + B7H4 Cancer cell (+Prol), logit]: dBIC=44643, modes=1, P(high|t)=0.935, boundary=0.002

## B cell + HLA: CD20 (threshold 0.98)
  GMM [requested = Table S1: CD8 T cell + APC + B cell+HLA, raw]: dBIC=108798, modes=2, P(high|t)=1.000, boundary=0.432
  GMM [requested = Table S1: CD8 T cell + APC + B cell+HLA, logit]: dBIC=60710, modes=1, P(high|t)=0.299, boundary=0.178

### Intensity quantiles
| marker | group | n | p05 | p25 | median | p75 | p95 | % > t |
|---|---|---|---|---|---|---|---|---|
| FOXP3 | Regulatory T cell | 17143 | 0.962 | 0.97 | 0.982 | 0.993 | 0.999 | 100 |
| FOXP3 | Memory CD4 T cell | 301313 | 0.147 | 0.331 | 0.5 | 0.686 | 0.882 | 0 |
| FOXP3 | B7H4 Cancer cell | 209469 | 0.371 | 0.564 | 0.69 | 0.797 | 0.906 | 0 |
| FOXP3 | CD8 T cell | 790436 | 0.184 | 0.387 | 0.553 | 0.705 | 0.875 | 0.894 |
| FOXP3 | REFERENCE Cancer cell/Fibroblast/Endothelial cell | 1425650 | 0.179 | 0.363 | 0.506 | 0.647 | 0.826 | 0.369 |
| CD20 | B cell + HLA | 3337 | 0.982 | 0.989 | 0.995 | 0.998 | 1 | 100 |
| CD20 | CD8 T cell | 790436 | 0.0567 | 0.318 | 0.535 | 0.707 | 0.884 | 0 |
| CD20 | Antigen presenting cell | 251190 | 0.0274 | 0.154 | 0.356 | 0.587 | 0.855 | 0 |
| CD20 | B cell | 195177 | 0.00723 | 0.0444 | 0.169 | 0.372 | 0.832 | 3.91 |
| CD20 | REFERENCE Cancer cell/Fibroblast/Endothelial cell | 1425650 | 0.0203 | 0.126 | 0.327 | 0.538 | 0.795 | 0.334 |

### Mixture fits
| cell type | pool | scale | n | dBIC = BIC1-BIC2 | dBIC per 1000 cells | CV held-out logL gain/cell | comp means (lo, hi) | comp sd (lo, hi) | high-comp weight | Ashman D | modes in fitted density | P(high | x = t) | GMM 50% boundary (orig. scale) | mean P(high) above t | mean P(high) below t | % above t with P(high)>0.5 | observed % above t |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Regulatory T cell | requested: Memory CD4 T cell + Treg | raw | 318456 | 2.19e+04 | 68.7 | 0.0344 | 0.358, 0.744 | 0.149, 0.154 | 0.453 | 2.55 | 2 | 0.999 | 0.561 | 0.999 | 0.421 | 100 | 5.38 |
| Regulatory T cell | requested: Memory CD4 T cell + Treg | logit | 318456 | 6.36e+04 | 200 | 0.0999 | -0.078, 1.558 | 0.975, 2.246 | 0.22 | 0.945 | 1 | 0.962 | 0.00239 | 0.992 | 0.175 | 100 | 5.38 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | raw | 630142 | 5.86e+04 | 93.1 | 0.0465 | 0.404, 0.755 | 0.158, 0.126 | 0.589 | 2.46 | 1 | 0.996 | 0.567 | 0.997 | 0.576 | 100 | 2.72 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | logit | 630142 | 4.46e+04 | 70.8 | 0.0353 | 0.450, 0.835 | 0.887, 1.699 | 0.385 | 0.284 | 1 | 0.935 | 0.00239 | 0.984 | 0.359 | 100 | 2.72 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | raw | 1044963 | 1.09e+05 | 104 | 0.0521 | 0.235, 0.663 | 0.152, 0.156 | 0.571 | 2.78 | 2 | 1 | 0.432 | 1 | 0.573 | 100 | 0.319 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | logit | 1044963 | 6.07e+04 | 58.1 | 0.0289 | -1.144, 0.258 | 1.903, 1.075 | 0.687 | 0.907 | 1 | 0.299 | 0.178 | 0.0714 | 0.683 | 0 | 0.319 |

### Threshold sensitivity
| cell type | pool | threshold | delta | cells > t | proportional change vs chosen t | ROIs with 0 | pre-ROIs with 0 |
|---|---|---|---|---|---|---|---|
| Regulatory T cell | requested: Memory CD4 T cell + Treg | 0.91 | -0.05 | 26236 | 0.53 | 27 | 19 |
| Regulatory T cell | requested: Memory CD4 T cell + Treg | 0.94 | -0.02 | 20477 | 0.194 | 36 | 27 |
| Regulatory T cell | requested: Memory CD4 T cell + Treg | 0.96 | 0 | 17143 | 0 | 43 | 32 |
| Regulatory T cell | requested: Memory CD4 T cell + Treg | 0.98 | 0.02 | 9179 | -0.465 | 86 | 59 |
| Regulatory T cell | requested: Memory CD4 T cell + Treg | 1.01 | 0.05 | 0 | -1 | 808 | 593 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | 0.91 | -0.05 | 44563 | 1.6 | 11 | 7 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | 0.94 | -0.02 | 26698 | 0.557 | 21 | 14 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | 0.96 | 0 | 17143 | 0 | 43 | 32 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | 0.98 | 0.02 | 9179 | -0.465 | 86 | 59 |
| Regulatory T cell | Table S1: + B7H4 Cancer cell (+Prol) | 1.01 | 0.05 | 0 | -1 | 808 | 593 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | 0.93 | -0.05 | 24103 | 6.22 | 14 | 12 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | 0.96 | -0.02 | 10711 | 2.21 | 40 | 33 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | 0.98 | 0 | 3337 | 0 | 242 | 169 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | 1 | 0.02 | 0 | -1 | 808 | 593 |
| B cell + HLA | requested = Table S1: CD8 T cell + APC + B cell+HLA | 1.03 | 0.05 | 0 | -1 | 808 | 593 |

## Per-ROI share of cells above threshold, all cell types (rank-normalisation check)
- FOXP3 > 0.96: all cells median 0.77% (IQR 0.47-1.26%), ROIs with 0: 4; reference cells median 0.27% (IQR 0.10-0.55%)
- CD20 > 0.98: all cells median 0.63% (IQR 0.32-1.09%), ROIs with 0: 6; reference cells median 0.27% (IQR 0.10-0.56%)

## 5. Specificity
| tested | marker | group | median | ref 90th pct | ref set | % above ref 90th pct |
|---|---|---|---|---|---|---|
| Regulatory T cell | CD3 | Regulatory T cell | 0.794 | 0.625 | Cancer cell/Fibroblast | 77.1 |
| Regulatory T cell | CD3 | Memory CD4 T cell | 0.652 | 0.625 | Cancer cell/Fibroblast | 55.6 |
| Regulatory T cell | CD3 | CD8 T cell | 0.62 | 0.625 | Cancer cell/Fibroblast | 48.9 |
| Regulatory T cell | CD3 | Cancer cell | 0.366 | 0.625 | Cancer cell/Fibroblast | 9.02 |
| Regulatory T cell | CD4 | Regulatory T cell | 0.86 | 0.677 | Cancer cell/Fibroblast | 82.3 |
| Regulatory T cell | CD4 | Memory CD4 T cell | 0.669 | 0.677 | Cancer cell/Fibroblast | 48.4 |
| Regulatory T cell | CD4 | CD8 T cell | 0.543 | 0.677 | Cancer cell/Fibroblast | 23.6 |
| Regulatory T cell | CD4 | Cancer cell | 0.434 | 0.677 | Cancer cell/Fibroblast | 10.9 |
| Regulatory T cell | CD45 | Regulatory T cell | 0.786 | 0.636 | Cancer cell/Fibroblast | 73.2 |
| Regulatory T cell | CD45 | Memory CD4 T cell | 0.634 | 0.636 | Cancer cell/Fibroblast | 49.6 |
| Regulatory T cell | CD45 | CD8 T cell | 0.57 | 0.636 | Cancer cell/Fibroblast | 37 |
| Regulatory T cell | CD45 | Cancer cell | 0.327 | 0.636 | Cancer cell/Fibroblast | 11.2 |
| Regulatory T cell | CD45RO | Regulatory T cell | 0.744 | 0.603 | Cancer cell/Fibroblast | 67.9 |
| Regulatory T cell | CD45RO | Memory CD4 T cell | 0.638 | 0.603 | Cancer cell/Fibroblast | 56.9 |
| Regulatory T cell | CD45RO | CD8 T cell | 0.515 | 0.603 | Cancer cell/Fibroblast | 33 |
| Regulatory T cell | CD45RO | Cancer cell | 0.347 | 0.603 | Cancer cell/Fibroblast | 12.5 |
| Regulatory T cell | CD8a | Regulatory T cell | 0.655 | 0.62 | Cancer cell/Fibroblast | 53.3 |
| Regulatory T cell | CD8a | Memory CD4 T cell | 0.309 | 0.62 | Cancer cell/Fibroblast | 10.5 |
| Regulatory T cell | CD8a | CD8 T cell | 0.636 | 0.62 | Cancer cell/Fibroblast | 53.4 |
| Regulatory T cell | CD8a | Cancer cell | 0.359 | 0.62 | Cancer cell/Fibroblast | 10.1 |
| Regulatory T cell | Pan-keratin | Regulatory T cell | 0.672 | 0.706 | CD8 T cell/Memory CD4 T cell | 46.2 |
| Regulatory T cell | Pan-keratin | Memory CD4 T cell | 0.18 | 0.706 | CD8 T cell/Memory CD4 T cell | 2.24 |
| Regulatory T cell | Pan-keratin | CD8 T cell | 0.423 | 0.706 | CD8 T cell/Memory CD4 T cell | 13 |
| Regulatory T cell | Pan-keratin | Cancer cell | 0.477 | 0.706 | CD8 T cell/Memory CD4 T cell | 12 |
| Regulatory T cell | E-Cadherin | Regulatory T cell | 0.672 | 0.703 | CD8 T cell/Memory CD4 T cell | 45.6 |
| Regulatory T cell | E-Cadherin | Memory CD4 T cell | 0.151 | 0.703 | CD8 T cell/Memory CD4 T cell | 2.23 |
| Regulatory T cell | E-Cadherin | CD8 T cell | 0.47 | 0.703 | CD8 T cell/Memory CD4 T cell | 13 |
| Regulatory T cell | E-Cadherin | Cancer cell | 0.519 | 0.703 | CD8 T cell/Memory CD4 T cell | 10.4 |
| Regulatory T cell | B7-H4 | Regulatory T cell | 0.814 | 0.763 | CD8 T cell/Memory CD4 T cell | 60.1 |
| Regulatory T cell | B7-H4 | Memory CD4 T cell | 0.397 | 0.763 | CD8 T cell/Memory CD4 T cell | 1.67 |
| Regulatory T cell | B7-H4 | CD8 T cell | 0.561 | 0.763 | CD8 T cell/Memory CD4 T cell | 13.2 |
| Regulatory T cell | B7-H4 | Cancer cell | 0.541 | 0.763 | CD8 T cell/Memory CD4 T cell | 0.11 |
| B cell + HLA | CD45 | B cell + HLA | 0.76 | 0.636 | Cancer cell/Fibroblast | 72.6 |
| B cell + HLA | CD45 | CD8 T cell | 0.57 | 0.636 | Cancer cell/Fibroblast | 37 |
| B cell + HLA | CD45 | Antigen presenting cell | 0.593 | 0.636 | Cancer cell/Fibroblast | 41.6 |
| B cell + HLA | CD45 | Cancer cell | 0.327 | 0.636 | Cancer cell/Fibroblast | 11.2 |
| B cell + HLA | CD20 | B cell + HLA | 0.995 | 0.698 | Cancer cell/Fibroblast | 100 |
| B cell + HLA | CD20 | CD8 T cell | 0.535 | 0.698 | Cancer cell/Fibroblast | 26.4 |
| B cell + HLA | CD20 | Antigen presenting cell | 0.356 | 0.698 | Cancer cell/Fibroblast | 15.2 |
| B cell + HLA | CD20 | Cancer cell | 0.364 | 0.698 | Cancer cell/Fibroblast | 10.9 |
| B cell + HLA | HLA-DR-DQ-DP | B cell + HLA | 0.696 | 0.581 | Cancer cell/Fibroblast | 67.9 |
| B cell + HLA | HLA-DR-DQ-DP | CD8 T cell | 0.17 | 0.581 | Cancer cell/Fibroblast | 6.83 |
| B cell + HLA | HLA-DR-DQ-DP | Antigen presenting cell | 0.469 | 0.581 | Cancer cell/Fibroblast | 30.6 |
| B cell + HLA | HLA-DR-DQ-DP | Cancer cell | 0.278 | 0.581 | Cancer cell/Fibroblast | 17 |
| B cell + HLA | CD3 | B cell + HLA | 0.479 | 0.625 | Cancer cell/Fibroblast | 33.6 |
| B cell + HLA | CD3 | CD8 T cell | 0.62 | 0.625 | Cancer cell/Fibroblast | 48.9 |
| B cell + HLA | CD3 | Antigen presenting cell | 0.428 | 0.625 | Cancer cell/Fibroblast | 22.7 |
| B cell + HLA | CD3 | Cancer cell | 0.366 | 0.625 | Cancer cell/Fibroblast | 9.02 |
| B cell + HLA | CD8a | B cell + HLA | 0.474 | 0.62 | Cancer cell/Fibroblast | 30.7 |
| B cell + HLA | CD8a | CD8 T cell | 0.636 | 0.62 | Cancer cell/Fibroblast | 53.4 |
| B cell + HLA | CD8a | Antigen presenting cell | 0.306 | 0.62 | Cancer cell/Fibroblast | 8.31 |
| B cell + HLA | CD8a | Cancer cell | 0.359 | 0.62 | Cancer cell/Fibroblast | 10.1 |
| B cell + HLA | Pan-keratin | B cell + HLA | 0.183 | 0.706 | CD8 T cell/Memory CD4 T cell | 7.22 |
| B cell + HLA | Pan-keratin | CD8 T cell | 0.423 | 0.706 | CD8 T cell/Memory CD4 T cell | 13 |
| B cell + HLA | Pan-keratin | Antigen presenting cell | 0.214 | 0.706 | CD8 T cell/Memory CD4 T cell | 3.24 |
| B cell + HLA | Pan-keratin | Cancer cell | 0.477 | 0.706 | CD8 T cell/Memory CD4 T cell | 12 |
| B cell + HLA | E-Cadherin | B cell + HLA | 0.156 | 0.703 | CD8 T cell/Memory CD4 T cell | 0 |
| B cell + HLA | E-Cadherin | CD8 T cell | 0.47 | 0.703 | CD8 T cell/Memory CD4 T cell | 13 |
| B cell + HLA | E-Cadherin | Antigen presenting cell | 0.152 | 0.703 | CD8 T cell/Memory CD4 T cell | 0 |
| B cell + HLA | E-Cadherin | Cancer cell | 0.519 | 0.703 | CD8 T cell/Memory CD4 T cell | 10.4 |

Tregs with B7-H4 > 0.70 (candidate B7H4-cancer-parent origin): 12,228 of 17,143 (71.3%); Memory CD4 T cells with B7-H4 > 0.70: 4.1%
