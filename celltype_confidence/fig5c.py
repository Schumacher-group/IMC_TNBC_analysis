#!/usr/bin/env python
"""Fig. 5C checks: non-responders, pre- vs post-treatment NE for the four plotted
pairs, with published labels, with flagged cells removed (stroma 95th percentile,
flag_anyS = lab_rmS) and, for the Treg pair, with Treg restricted to CD3+ CD4+
B7-H4-low cells (flag_b removed; tregStrict, as in Fig. S3-X).

Test as implemented for Fig. 5C (figures/manuscript/scripts/ne_figures.py, fig5c):
per patient and time point, the mean z over that patient's ROIs that contain both
types (NaN z set to 0); two-sided Mann-Whitney U pre vs post (unpaired, as
published) and Wilcoxon signed-rank on patients with both time points; BH across
the four pairs. Effect sizes added here: Cliff's delta post minus pre (bootstrap
within group, statsutil.cliffs_delta_ci) and matched-pairs rank-biserial of
post - pre (bootstrap over patients, b7h4_contact.paired_test), both 10,000
resamples. NE recomputed per ROI exactly as ne.py (squidpy grid graph, 1,000
permutations, seed 0). Revision cohort (808 ROIs; patient 57 excluded).
Writes output/fig5c_ne_per_roi.csv, output/fig5c_stats.csv.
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
from scipy.stats import mannwhitneyu, wilcoxon

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
sys.path.insert(0, str(c.ROOT / "figures" / "manuscript" / "scripts"))
import statsutil  # noqa: E402
import b7h4_contact as bc  # noqa: E402

PAIRS = {  # display (Fig. 5C) -> cell table labels
    "Macrophage M1 : Memory CD4 T cell": ("Macrophage", "Memory CD4 T cell"),
    "Antigen presenting cell : Regulatory T cell": ("Antigen presenting cell", "Regulatory T cell"),
    "Cancer cell Prol : CD8 T cell": ("Cancer cell Prol", "CD8 T cell"),
    "Macrophage M1 : Fibroblast": ("Macrophage", "Fibroblast"),
}
SCEN = ["orig", "rmS", "tregStrict"]


def ne_roi(args):
    fov, g = args
    import anndata as ad
    import squidpy as sq
    out = []
    for scen in SCEN:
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
                         index=a.obs.Pixie.cat.categories, columns=a.obs.Pixie.cat.categories)
        z = z.replace([np.inf, -np.inf], np.nan).fillna(0)
        for name, (t1, t2) in PAIRS.items():
            if t1 in z.index and t2 in z.index:
                out.append(dict(fov=fov, scenario=scen, pair=name, z=float(z.loc[t1, t2])))
    return out


def stats(roi):
    rng_seed = 0
    rows = []
    pat = roi.groupby(["scenario", "pair", "patient_id", "sample_type"]).z.mean().reset_index()
    for (scen, pair), p in pat.groupby(["scenario", "pair"]):
        if scen == "tregStrict" and "Regulatory" not in pair:
            continue
        pre = p[p.sample_type == "pre"].set_index("patient_id").z
        post = p[p.sample_type == "post"].set_index("patient_id").z
        u, pu = mannwhitneyu(pre, post, alternative="two-sided")
        d = statsutil.cliffs_delta(post.to_numpy(), pre.to_numpy())
        lo, hi = statsutil.cliffs_delta_ci(post.to_numpy(), pre.to_numpy())
        both = pre.index.intersection(post.index)
        diff = (post[both] - pre[both]).to_numpy()
        w, pw = wilcoxon(post[both], pre[both])
        pt = bc.paired_test(diff, np.random.default_rng(rng_seed))
        rows.append(dict(scenario=scen, pair=pair, n_pre=len(pre), n_post=len(post),
                         median_pre=pre.median(), median_post=post.median(),
                         U=u, p_MWU=pu, cliffs_delta_post_minus_pre=d, cd_lo=lo, cd_hi=hi,
                         n_paired=len(both), W=w, p_signed_rank=pw,
                         rank_biserial_post_minus_pre=pt["rbc"], rb_lo=pt["lo"], rb_hi=pt["hi"]))
    st = pd.DataFrame(rows)
    for scen in st.scenario.unique():
        m = (st.scenario == scen) & (scen != "tregStrict")
        if m.sum() == 4:
            st.loc[m, "q_MWU_BH"] = statsutil_bh(st.loc[m, "p_MWU"])
            st.loc[m, "q_signed_rank_BH"] = statsutil_bh(st.loc[m, "p_signed_rank"])
    return st


def statsutil_bh(p):
    import revision_cohort as rc
    return rc.bh(p)


def main():
    rt = c.roi_table()
    nr = rt[rt.response == "Non-Responder"]
    lab = c.build_scenario_labels()
    cells = c.load_cells(["fov", "label", "CD3", "CD4", "B7-H4", "Pan-keratin", "E-Cadherin", "CD20"])
    c.add_flags(cells)
    assert len(cells) == len(lab) and (cells.fov.to_numpy() == lab.fov.to_numpy()).all()
    strict = cells.label.to_numpy().astype(object)
    strict[cells.flag_b.to_numpy()] = None
    lab = lab[["fov", "x", "y", "lab_orig", "lab_rmS"]].assign(lab_tregStrict=strict)
    lab = lab[lab.fov.isin(nr.fov)]
    print("NR ROIs:", nr.groupby("sample_type").fov.size().to_dict(),
          "patients:", nr.groupby("sample_type").patient_id.nunique().to_dict())
    groups = list(lab.groupby("fov", sort=False))
    rows = []
    with mp.Pool(9) as pool:
        for i, r in enumerate(pool.imap_unordered(ne_roi, groups, chunksize=1)):
            rows.extend(r)
            if i % 50 == 0:
                print(f"{i}/{len(groups)}", flush=True)
    roi = pd.DataFrame(rows).merge(nr[["fov", "patient_id", "sample_type"]], on="fov")
    roi.to_csv(c.OUT / "fig5c_ne_per_roi.csv", index=False)
    st = stats(roi)
    st.to_csv(c.OUT / "fig5c_stats.csv", index=False)
    print(st.round(4).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "analyse":
        st = stats(pd.read_csv(c.OUT / "fig5c_ne_per_roi.csv"))
        st.to_csv(c.OUT / "fig5c_stats.csv", index=False)
        print(st.round(4).to_string(index=False))
    else:
        main()
