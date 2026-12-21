#!/usr/bin/env python
"""Step 3c: Fig. 4A neighbourhood enrichment pairs, re-computed per scenario.

Same procedure as figures/manuscript/Notebooks/Neighbourhood_Enrichment.ipynb
(the source of CellTable_CleanCohort/neighbours_matrix_pretreatment.pkl) and
nbr_enrich_violins.ipynb: per ROI, sq.gr.spatial_neighbors(coord_type='grid')
and sq.gr.nhood_enrichment(cluster_key='Pixie') with squidpy defaults
(1,000 permutations), NaN z-scores set to 0; per patient, the mean z over the
ROIs that contain both cell types. The published version averaged per LEAP_ID;
here per Patient_ID (62), as everywhere else in this folder.
Only the permutation seed (0) is fixed here; the published run did not fix it.

Removed cells are dropped before the graph is built (they are gone from the
tissue as far as the analysis is concerned).
"""
import multiprocessing as mp
import os
import sys
import warnings

os.environ.setdefault("OBJC_DISABLE_INITIALIZE_FORK_SAFETY", "YES")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
import statsutil  # noqa: E402

PAIRS = {
    "CD8-CancerProl": ("CD8 T cell", "Cancer cell Prol"),
    "CD8-MemoryCD4": ("CD8 T cell", "Memory CD4 T cell"),
    "MacHLA-Cancer": ("Macrophage + HLA", "Cancer cell"),
    "B7H4-Cancer": ("B7H4 Cancer cell", "Cancer cell"),
    "B7H4Prol-Cancer": ("B7H4 Cancer cell Prol", "Cancer cell"),
}
# Published direction (nbr_enrich_violins.ipynb comments / Fig. 4A):
PUBLISHED = {
    "CD8-CancerProl": "higher in NR",
    "CD8-MemoryCD4": "higher in R",
    "MacHLA-Cancer": "higher in NR",
    "B7H4-Cancer": "no difference reported (p = 0.67)",
    "B7H4Prol-Cancer": "higher in R",
}


def ne_roi(args):
    fov, g = args
    import anndata as ad
    import squidpy as sq
    out = []
    for scen in c.SCENARIOS:
        lab = g[f"lab_{scen}"]
        keep = lab.notna().to_numpy()
        if keep.sum() < 10:
            continue
        a = ad.AnnData(X=np.zeros((int(keep.sum()), 1), dtype=np.float32))
        a.obs["Pixie"] = pd.Categorical(lab[keep].astype(str).to_numpy())
        a.obsm["spatial"] = g.loc[keep, ["y", "x"]].to_numpy(float)
        sq.gr.spatial_neighbors(a, coord_type="grid")
        sq.gr.nhood_enrichment(a, cluster_key="Pixie", seed=0, n_jobs=1, show_progress_bar=False)
        z = pd.DataFrame(a.uns["Pixie_nhood_enrichment"]["zscore"],
                         index=a.obs.Pixie.cat.categories, columns=a.obs.Pixie.cat.categories).fillna(0)
        z = z.replace([np.inf, -np.inf], 0)
        for name, (t1, t2) in PAIRS.items():
            if t1 in z.index and t2 in z.index:
                out.append(dict(fov=fov, scenario=scen, pair=name, z=float(z.loc[t1, t2])))
    return out


def main():
    pre = c.pre_cohort("primary")
    lab = c.build_scenario_labels()
    lab = lab[lab.fov.isin(pre.fov)]
    groups = list(lab.groupby("fov", sort=False))
    rows = []
    with mp.Pool(9) as pool:
        for i, r in enumerate(pool.imap_unordered(ne_roi, groups, chunksize=1)):
            rows.extend(r)
            if i % 50 == 0:
                print(f"{i}/{len(groups)} ROIs", flush=True)
    roi = pd.DataFrame(rows).merge(pre[["fov", "patient_id", "response", "leap_id"]], on="fov")
    roi.to_csv(c.OUT / "ne_per_roi.csv", index=False)
    analyse(roi)


def analyse(roi=None):
    if roi is None:
        roi = pd.read_csv(c.OUT / "ne_per_roi.csv")
    pat = roi.groupby(["scenario", "pair", "patient_id", "response"]).z.mean().reset_index()
    stats = []
    for (scen, pair), p in pat.groupby(["scenario", "pair"]):
        res = statsutil.compare_groups(p, "z")
        stats.append(dict(scenario=scen, pair=pair, published=PUBLISHED[pair],
                          n_nr=res["n_Non-Responder"], n_r=res["n_Responder"],
                          median_nr=res["median_Non-Responder"], median_r=res["median_Responder"],
                          p=res["p"], cliffs_delta=res["cliffs_delta"], ci_low=res["ci_low"],
                          ci_high=res["ci_high"]))
    st = pd.DataFrame(stats)
    st["scenario"] = pd.Categorical(st.scenario, c.SCENARIOS)
    st = st.sort_values(["pair", "scenario"])
    st.to_csv(c.OUT / "ne_stats.csv", index=False)
    print(st.round(3).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "analyse":
        analyse()
    else:
        main()
