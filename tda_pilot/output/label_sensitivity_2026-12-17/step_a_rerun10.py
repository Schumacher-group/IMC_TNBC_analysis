"""Rerun 10 ROIs through perm_null._process_roi exactly as the cached run did (CD8_primary,
other_only, B=99, seed 20260805) and compare with the cached parquet."""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd
TDA = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(TDA))
import os; os.chdir(TDA)
import perm_null, pair_defs
cached = pd.read_parquet(TDA/"output/perm_null_CD8_primary_other_only.parquet").set_index("roi_id")
ok = cached[cached.status == "ok"]
n = (ok.n_tumour + ok.n_other).sort_values()
pick = list(n.index[np.linspace(0, len(n)//2, 10).astype(int)])
perm_null._init(pair_defs.DEFINITIONS["CD8_primary"], "CD8_primary", 99, 20260805, "other_only")
worst = 0.0
for fov in pick:
    t = time.time(); row = perm_null._process_roi(fov); dt = time.time() - t
    cols = [k for k in row if "__" in k]
    diff = max(abs(row[k] - cached.loc[fov, k]) for k in cols)
    exact = all(row[k] == cached.loc[fov, k] for k in cols)
    worst = max(worst, diff)
    print(f"{fov:16s} n={int(n[fov]):5d} {dt:6.1f}s  identical={exact} maxdiff={diff:.2e}")
print("worst", worst)
