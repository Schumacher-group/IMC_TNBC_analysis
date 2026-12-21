"""Step (a): check lab_orig gives the same CD8/tumour point sets as data/rois, and
reproduce the published field-effect numbers from the cached B = 99 scores."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
TDA = HERE.parents[1]
REPO = TDA.parent
sys.path.insert(0, str(TDA))
sys.path.insert(0, str(REPO / "celltype_confidence"))
import pair_defs  # noqa: E402
import day2_b7h4_roi_level as r  # noqa: E402
import common as c  # noqa: E402

CD8 = pair_defs.DEFINITIONS["CD8_primary"]
TUM = pair_defs.TUMOUR
KEEP = CD8 | TUM

pre = c.pre_cohort("primary")
sl = pd.read_parquet(c.SCEN_FILE, columns=["fov", "x", "y", "lab_orig"])
sl["fov"] = sl.fov.astype(str)
sl = sl[sl.fov.isin(set(pre.fov)) & sl.lab_orig.isin(KEEP)]

bad = []
for fov, g in sl.groupby("fov"):
    roi = pd.read_csv(TDA / "data" / "rois" / f"{fov}.csv", usecols=["x", "y", "celltype"])
    roi = roi[roi.celltype.isin(KEEP)]
    a = set(zip(np.round(g.x, 4), np.round(g.y, 4), g.lab_orig))
    b = set(zip(np.round(roi.x, 4), np.round(roi.y, 4), roi.celltype))
    if a != b or len(g) != len(roi):
        bad.append((fov, len(g), len(roi), len(a ^ b)))
print(f"ROIs compared: {sl.fov.nunique()} / {len(pre)}; mismatching: {len(bad)}")
for x in bad[:10]:
    print("  ", x)

d = r.load()
covars = [np.log(d.n_cd8 + 1), np.log(d.n_cancer_neg + 1), np.log(d.density), np.log(d.hull_area)]
print("n ROIs", len(d), "patients", d.pid.nunique())
print("partial (published covars):", r.partial_spearman(d.b7h4_frac, d.exclusion, covars))
print("partial (+ CD8:tumour ratio):",
      r.partial_spearman(d.b7h4_frac, d.exclusion, covars + [d.cd8_ratio]))
for agg in ("median", "mean"):
    pat = d.groupby("pid")[["b7h4_frac", "exclusion"]].agg(agg)
    print(f"per-patient {agg}:", spearmanr(pat.b7h4_frac, pat.exclusion), len(pat))
