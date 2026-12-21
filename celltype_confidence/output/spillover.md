# Spillover diagnostic (CD8 T cell, pre-treatment, 593 ROIs)

Flag rate by distance to the nearest cancer cell:

| d_bin         |          n |   flag_aS |   flag_a40 |
|:--------------|-----------:|----------:|-----------:|
| [0.0, 10.0)   | 107486.000 |     0.295 |      0.818 |
| [10.0, 15.0)  | 135649.000 |     0.265 |      0.786 |
| [15.0, 20.0)  |  72310.000 |     0.233 |      0.681 |
| [20.0, 30.0)  |  92193.000 |     0.215 |      0.619 |
| [30.0, 50.0)  |  89409.000 |     0.178 |      0.549 |
| [50.0, 100.0) |  70301.000 |     0.129 |      0.465 |
| [100.0, inf)  |  28182.000 |     0.067 |      0.278 |

CD8 cells within 15 um of a cancer cell, by subtype of that nearest cancer cell:

| nn_b7h4pos                |          n |   flag_aS |   flag_a40 |
|:--------------------------|-----------:|----------:|-----------:|
| nearest cancer cell B7H4- | 178144.000 |     0.254 |      0.793 |
| nearest cancer cell B7H4+ |  64991.000 |     0.344 |      0.818 |

Median lineage markers:

|                              |   CD3 |   CD8a |   CD45 |   Pan-keratin |
|:-----------------------------|------:|-------:|-------:|--------------:|
| CD8 T cell, not flagged (aS) | 0.596 |  0.611 |  0.556 |         0.352 |
| CD8 T cell, flagged (aS)     | 0.687 |  0.716 |  0.579 |         0.727 |
| cancer cells (4 labels)      | 0.407 |  0.412 |  0.369 |         0.555 |
