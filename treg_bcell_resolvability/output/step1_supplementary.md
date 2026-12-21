## (a) Cell size and mean intensity over 13 markers, by final label

| cell_meta_cluster       |      n |   median_cell_size |   median_mean_marker |
|:------------------------|-------:|-------------------:|---------------------:|
| Regulatory T cell       |  17143 |                 71 |                0.683 |
| Macrophage + HLA        |  21508 |                 79 |                0.614 |
| Int Monocyte            |  12184 |                 98 |                0.583 |
| B7H4 Cancer cell Prol   | 102217 |                106 |                0.579 |
| Macrophage M2           |   9690 |                 82 |                0.562 |
| B cell + HLA            |   3337 |                 70 |                0.546 |
| B7H4 Cancer cell        | 209469 |                 98 |                0.528 |
| CD8 T cell              | 790436 |                103 |                0.5   |
| Cl Monocyte             |  17181 |                106 |                0.478 |
| Macrophage              | 317482 |                 96 |                0.445 |
| Antigen presenting cell | 251190 |                 89 |                0.434 |
| Memory CD4 T cell       | 301313 |                 89 |                0.428 |
| Cancer cell Prol        | 235185 |                127 |                0.425 |
| Endothelial cell        | 311318 |                 90 |                0.42  |
| Cancer cell             | 527815 |                119 |                0.412 |
| Neutrophil              |  46067 |                 86 |                0.392 |
| Monocyte                |  32204 |                100 |                0.375 |
| Fibroblast              | 586517 |                102 |                0.349 |
| NK/CD8                  | 132150 |                 94 |                0.341 |
| Memory CD8 T cell       |  63735 |                128 |                0.317 |
| B cell                  | 195177 |                 88 |                0.26  |

## (b) Median marker intensity: Tregs split by B7-H4 (diagnostic only)

|                                    |      n |   FOXP3 |   CD20 |   CD3 |   CD4 |   CD8a |   CD45 |   CD45RO |   HLA-DR-DQ-DP |   B7-H4 |   E-Cadherin |   Pan-keratin |   CD68 |   CD11b |
|:-----------------------------------|-------:|--------:|-------:|------:|------:|-------:|-------:|---------:|---------------:|--------:|-------------:|--------------:|-------:|--------:|
| B7-H4 <= 0.70 (MemCD4-parent-like) |   4915 |   0.98  |  0.319 | 0.812 | 0.841 |  0.375 |  0.773 |    0.837 |          0.414 |   0.5   |        0.228 |         0.27  |  0.273 |   0.513 |
| B7-H4 > 0.70 (cancer-parent-like)  |  12228 |   0.982 |  0.745 | 0.78  | 0.87  |  0.787 |  0.794 |    0.674 |          0.688 |   0.877 |        0.767 |         0.789 |  0.56  |   0.872 |
| B7H4 Cancer cell                   | 209469 |   0.69  |  0.418 | 0.473 | 0.578 |  0.471 |  0.419 |    0.345 |          0.427 |   0.784 |        0.653 |         0.641 |  0.265 |   0.702 |
| CD8 T cell                         | 790436 |   0.553 |  0.535 | 0.62  | 0.543 |  0.636 |  0.57  |    0.515 |          0.17  |   0.561 |        0.47  |         0.423 |  0.289 |   0.576 |
| Memory CD4 T cell                  | 301313 |   0.5   |  0.234 | 0.652 | 0.669 |  0.309 |  0.634 |    0.638 |          0.27  |   0.397 |        0.151 |         0.18  |  0.224 |   0.421 |

## (c) Cells with CD20 > 0.98, by final label

| cell_meta_cluster     |   cells |
|:----------------------|--------:|
| B cell                |    7637 |
| B cell + HLA          |    3337 |
| Endothelial cell      |    1982 |
| Macrophage            |    1942 |
| Cancer cell           |    1712 |
| B7H4 Cancer cell Prol |    1701 |
| Regulatory T cell     |    1665 |
| Memory CD4 T cell     |    1623 |
| B7H4 Cancer cell      |    1372 |
| Cancer cell Prol      |    1213 |
| Macrophage + HLA      |    1131 |
| Fibroblast            |    1072 |
| NK/CD8                |     463 |
| Macrophage M2         |     187 |
| Cl Monocyte           |     133 |
| Monocyte              |     127 |
| Int Monocyte          |     102 |
| Neutrophil            |      75 |
| Memory CD8 T cell     |      26 |

HLA-DR in 'B cell + HLA': min 0.031, median 0.696; HLA-DR in CD20>0.98 cells labelled 'B cell': max 1.000, median 0.458
