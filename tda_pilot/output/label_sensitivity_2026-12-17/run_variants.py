#!/usr/bin/env python
"""Label-sensitivity run of the chromatic-TDA exclusion score (CD8_primary, other_only).

Uses tda_pilot/perm_null.py unchanged (branch tda-pilot): only its module-level ROIS_DIR,
species and permutation budget are set per task, and _process_roi is called as is.

Variants (label source: celltype_confidence/data/scenario_labels.parquet, row-aligned with
data/rois/<fov>.csv; checked per ROI below):
  rmS_B99   lab_rmS removal, B = 99, recomputed only where the CD8 point set changes
  rm40_B99  lab_rm40 removal, same
  orig_B19  published labels, B = 19
  rmS_B19   lab_rmS removal, B = 19
  rand00..19_B19  in each ROI remove the same NUMBER of CD8_primary cells as lab_rmS does,
            chosen uniformly at random among that ROI's CD8_primary cells, B = 19
Tumour cells are never removed by any variant (asserted).

Outputs: results/perm_null_<tag>.parquet (one row per ROI, perm_null's columns),
         results/variant_counts.csv (per ROI: n CD8 before/after per variant)
Resumable: ROIs already in a tag's parquet are skipped.
"""
import argparse
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

W = Path(__file__).resolve().parent
TDA = W.parents[1]
sys.path.insert(0, str(W / "M2S2_demo"))
sys.path.insert(0, str(TDA))
import pair_defs  # noqa: E402
import perm_null  # noqa: E402
from functools import partial  # noqa: E402

# chalc parallelises each filtration with Intel TBB (one thread per core by default), which
# with 16 worker processes oversubscribes the machine ~20x. Pin it to one thread per worker.
# Same algorithm and output; perm_null.py itself is not modified.
_orig_filt = getattr(perm_null.chromatic, perm_null.FILTRATION)
setattr(perm_null.chromatic, perm_null.FILTRATION, partial(_orig_filt, max_num_threads=1))

IN = W / "inputs"
VAR = W / "variant_rois"
RES = W / "results"
CD8 = pair_defs.DEFINITIONS["CD8_primary"]
TUM = pair_defs.TUMOUR
SEED = 20260805
N_RAND = 20
RAND_SEED = 20261217


def build_variants():
    cached = pd.read_parquet(TDA / "output" / "perm_null_CD8_primary_other_only.parquet")
    fovs = sorted(cached.roi_id)
    sl = pd.read_parquet(IN / "scenario_labels.parquet",
                         columns=["fov", "lab_orig", "lab_rmS", "lab_rm40"])
    sl["fov"] = sl.fov.astype(str)
    sl = sl[sl.fov.isin(set(fovs))]
    groups = {f: g for f, g in sl.groupby("fov", sort=False)}
    rng_master = np.random.default_rng(RAND_SEED)
    rand_seeds = rng_master.integers(0, 2**32, size=N_RAND)
    rows = []
    for fov in fovs:
        roi = pd.read_csv(IN / "rois" / f"{fov}.csv")
        g = groups[fov]
        assert len(g) == len(roi), fov
        lab0 = g.lab_orig.str.replace(" Prol", "", regex=False).to_numpy()
        assert (lab0 == roi.celltype.to_numpy()).all(), fov
        is_cd8 = roi.celltype.isin(CD8).to_numpy()
        is_tum = roi.celltype.isin(TUM).to_numpy()
        rec = {"roi_id": fov, "n_cd8_orig": int(is_cd8.sum()), "n_tumour": int(is_tum.sum())}
        for v in ("rmS", "rm40"):
            keep = g[f"lab_{v}"].notna().to_numpy()
            assert keep[is_tum].all(), (fov, v, "tumour removed")
            rec[f"n_cd8_{v}"] = int((is_cd8 & keep).sum())
            rec[f"changed_{v}"] = bool((is_cd8 & ~keep).any())
            d = VAR / v
            d.mkdir(parents=True, exist_ok=True)
            roi[keep].to_csv(d / f"{fov}.csv", index=False)
        n_rm = rec["n_cd8_orig"] - rec["n_cd8_rmS"]
        idx_cd8 = np.flatnonzero(is_cd8)
        fov_key = int.from_bytes(fov.encode(), "little") % (2**32)
        for k in range(N_RAND):
            rng = np.random.default_rng([int(rand_seeds[k]), fov_key])
            drop = rng.choice(idx_cd8, size=n_rm, replace=False)
            keep = np.ones(len(roi), bool)
            keep[drop] = False
            d = VAR / f"rand{k:02d}"
            d.mkdir(parents=True, exist_ok=True)
            roi[keep].to_csv(d / f"{fov}.csv", index=False)
        rows.append(rec)
    counts = pd.DataFrame(rows)
    RES.mkdir(exist_ok=True)
    counts.to_csv(RES / "variant_counts.csv", index=False)
    return counts


def _task(args):
    tag, rois_dir, nperm, fov = args
    perm_null._init(CD8, "CD8_primary", nperm, SEED, "other_only")
    perm_null.ROIS_DIR = Path(rois_dir)
    t = time.perf_counter()
    row = perm_null._process_roi(fov)
    row["tag"] = tag
    row["secs"] = time.perf_counter() - t
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--only", nargs="*", help="restrict to these tags (e.g. for timing)")
    ap.add_argument("--limit", type=int, default=0, help="ROIs per tag, for timing")
    a = ap.parse_args()

    if a.rebuild or not (RES / "variant_counts.csv").exists():
        print("building variant point clouds ...", flush=True)
        counts = build_variants()
    else:
        counts = pd.read_csv(RES / "variant_counts.csv")
    size = dict(zip(counts.roi_id, counts.n_cd8_orig + counts.n_tumour))
    allf = list(counts.roi_id)

    # Phases in priority order; within a phase, biggest ROIs first.
    plan = [("rmS_B99", VAR / "rmS", 99, list(counts.roi_id[counts.changed_rmS]))]
    plan += [("orig_B19", IN / "rois", 19, allf), ("rmS_B19", VAR / "rmS", 19, allf)]
    plan += [(f"rand{k:02d}_B19", VAR / f"rand{k:02d}", 19, allf) for k in range(N_RAND)]
    plan += [("rm40_B99", VAR / "rm40", 99, list(counts.roi_id[counts.changed_rm40]))]
    if a.only:
        plan = [p for p in plan if p[0] in a.only]

    done, tasks = {}, []
    for tag, d, b, fl in plan:
        f = RES / f"perm_null_{tag}.parquet"
        prev = pd.read_parquet(f) if f.exists() else pd.DataFrame()
        done[tag] = prev.to_dict("records")
        have = set(prev.roi_id) if len(prev) else set()
        fl = sorted((x for x in fl if x not in have), key=lambda x: -size[x])
        if a.limit:
            fl = fl[: a.limit]
        tasks += [(tag, str(d), b, x) for x in fl]
    print(f"{len(tasks)} ROI-tasks over {len(plan)} tags, workers={a.workers}", flush=True)

    def flush(tag):
        pd.DataFrame(done[tag]).to_parquet(RES / f"perm_null_{tag}.parquet", index=False)

    mp.set_start_method("fork", force=True)
    t0 = time.perf_counter()
    pending = {}
    with mp.Pool(a.workers) as pool:
        for i, row in enumerate(pool.imap_unordered(_task, tasks, chunksize=1), 1):
            done[row["tag"]].append(row)
            pending[row["tag"]] = pending.get(row["tag"], 0) + 1
            if row.get("status") == "failed":
                print("FAILED", row["tag"], row["roi_id"], row["error"], flush=True)
            if pending[row["tag"]] >= 25:
                flush(row["tag"]); pending[row["tag"]] = 0
            if i % 50 == 0 or i == len(tasks):
                el = (time.perf_counter() - t0) / 60
                print(f"{i}/{len(tasks)} {el:.1f} min, last tag {row['tag']}", flush=True)
    for tag in done:
        if done[tag]:
            flush(tag)
    print("finished in", f"{(time.perf_counter() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
