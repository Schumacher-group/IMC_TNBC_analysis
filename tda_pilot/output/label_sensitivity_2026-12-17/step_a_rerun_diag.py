import sys, os
from pathlib import Path
import numpy as np, pandas as pd
TDA = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(TDA)); os.chdir(TDA)
import perm_null, pair_defs
cached = pd.read_parquet("output/perm_null_CD8_primary_other_only.parquet").set_index("roi_id")
perm_null._init(pair_defs.DEFINITIONS["CD8_primary"], "CD8_primary", 99, 20260805, "other_only")
def excl(r):
    rd = lambda s: (r[f"{s}__obs"] - r[f"{s}__null_mean"]) / r[f"{s}__null_mean"]
    return (rd("ker1-avg_length") - rd("ker1-num_bars")) / np.sqrt(2)
for fov in ["Leap008_11", "Leap133_30", "Leap077_5"]:
    a = perm_null._process_roi(fov); b = cached.loc[fov]
    cols = [k for k in a if "__" in k]
    rel = {k: abs(a[k]-b[k]) / max(abs(b[k]), 1e-12) for k in cols}
    top = sorted(rel.items(), key=lambda kv: -kv[1])[:6]
    obsd = max(abs(a[k]-b[k]) for k in cols if k.endswith("__obs"))
    print(fov, "max |obs diff|", f"{obsd:.2e}", " excl new/cached", f"{excl(a):.6f} {excl(b):.6f}")
    for k, v in top: print("    ", k, f"rel {v:.2e}", a[k], b[k])
