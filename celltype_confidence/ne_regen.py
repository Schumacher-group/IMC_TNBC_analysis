#!/usr/bin/env python
"""Regenerate the per-ROI neighbourhood enrichment (NE) matrices from the current
(final) cell table, so Fig. 4A, Fig. 5C, their stats and the annotation-sensitivity
checks all come from one computation.

Procedure as for the stored matrices (figures/manuscript/Notebooks/
Neighbourhood_Enrichment.ipynb via phenotyping_utils.generate_anndata_from_cell_table):
Unassigned cells (label `B cell`) are dropped BEFORE the graph is built; labels
renamed as in the manuscript (Macrophage -> Macrophage M1, Monocyte -> NonCl Monocyte);
sq.gr.spatial_neighbors(coord_type='grid') on (centroid-0, centroid-1);
sq.gr.nhood_enrichment(cluster_key='Pixie'), 1,000 permutations; NaN z set to 0.
Differences from the stored run: permutation seed fixed (0); revision cohort only
(808 ROIs); squidpy 1.6.5.

Label sets: orig (published labels), rmS (flag_anyS removed, stroma 95th percentile),
tregStrict (Treg not CD3+ CD4+ or B7-H4 > 0.70 removed).

Step `compute` writes output/ne_regen/neighbours_matrix_<scenario>_2026-12-18.pkl
(dict fov -> DataFrame, the stored format). Step `figures` runs the existing figure
code (figures/manuscript/scripts: fig4a_ne_pairs.py, ne_figures.py) unchanged, with
its input paths and output folder redirected to the new matrices and to
output/ne_regen/. Step `stats` writes output/ne_regen/ne_regen_stats.csv (old
stored matrices and new ones, every label set, same tests).
"""
import multiprocessing as mp
import os
import pickle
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
import revision_cohort as rc  # noqa: E402

TAG = "2026-12-18"
OUTD = c.OUT / "ne_regen"
REN = {"Macrophage": "Macrophage M1", "Monocyte": "NonCl Monocyte"}
SCEN = ["orig", "rmS", "tregStrict"]
OLD_PRE = rc.NE_PRE
OLD_NR = rc.NE_NONRESP

FIG4A_BRIEF = {  # separate prespecified set, own BH (coordinator, 18 Dec 16:46)
    "Memory CD4 T cell : CD8 T cell": ("Memory CD4 T cell", "CD8 T cell"),
    "Cancer cell Prol : CD8 T cell": ("Cancer cell Prol", "CD8 T cell"),
}
S3X_B7H4 = {"B7H4 Cancer cell : Cancer cell": ("B7H4 Cancer cell", "Cancer cell")}
FIG4A_SCRIPT = {f"{a} : {b}": (a, b) for a, b in [
    ("CD8 T cell", "Cancer cell"), ("NK/CD8", "Cancer cell"), ("Macrophage M2", "CD8 T cell"),
    ("Macrophage M1", "CD8 T cell"), ("Fibroblast", "Macrophage M2"), ("Fibroblast", "CD8 T cell")]}
FIG5C = {
    "Macrophage M1 : Memory CD4 T cell": ("Macrophage M1", "Memory CD4 T cell"),
    "Antigen presenting cell : Regulatory T cell": ("Antigen presenting cell", "Regulatory T cell"),
    "Cancer cell Prol : CD8 T cell": ("Cancer cell Prol", "CD8 T cell"),
    "Macrophage M1 : Fibroblast": ("Macrophage M1", "Fibroblast"),
}
S3X_EXTRA = {"Cancer cell : Macrophage + HLA (removed from paper)": ("Macrophage + HLA", "Cancer cell")}


def pkl_path(scen):
    return OUTD / f"neighbours_matrix_{scen}_{TAG}.pkl"


def ne_roi(args):
    fov, g = args
    import anndata as ad
    import squidpy as sq
    out = {}
    for scen in SCEN:
        lab = g[f"lab_{scen}"]
        keep = (lab.notna() & (lab != c.UNASSIGNED)).to_numpy()
        if keep.sum() < 10:
            continue
        a = ad.AnnData(X=np.zeros((int(keep.sum()), 1), dtype=np.float32))
        a.obs["Pixie"] = pd.Categorical(lab[keep].map(lambda s: REN.get(s, s)).astype(str).to_numpy())
        a.obsm["spatial"] = g.loc[keep, ["y", "x"]].to_numpy(float)
        sq.gr.spatial_neighbors(a, coord_type="grid")
        sq.gr.nhood_enrichment(a, cluster_key="Pixie", seed=0, n_jobs=1, show_progress_bar=False)
        cats = np.array(a.obs.Pixie.cat.categories)
        out[scen] = pd.DataFrame(a.uns["Pixie_nhood_enrichment"]["zscore"], index=cats, columns=cats).fillna(0)
    return fov, out


def compute():
    OUTD.mkdir(parents=True, exist_ok=True)
    lab = c.build_scenario_labels()
    cells = c.load_cells(["fov", "label", "CD3", "CD4", "B7-H4", "Pan-keratin", "E-Cadherin", "CD20"])
    c.add_flags(cells)
    assert len(cells) == len(lab) and (cells.fov.to_numpy() == lab.fov.to_numpy()).all()
    strict = cells.label.to_numpy().astype(object)
    strict[cells.flag_b.to_numpy()] = None
    lab = lab[["fov", "x", "y", "lab_orig", "lab_rmS"]].assign(lab_tregStrict=strict)
    groups = list(lab.groupby("fov", sort=False))
    res = {s: {} for s in SCEN}
    with mp.Pool(9) as pool:
        for i, (fov, out) in enumerate(pool.imap_unordered(ne_roi, groups, chunksize=1)):
            for s, m in out.items():
                res[s][fov] = m
            if i % 100 == 0:
                print(f"{i}/{len(groups)}", flush=True)
    for s in SCEN:
        with open(pkl_path(s), "wb") as fh:
            pickle.dump(res[s], fh)
        print(s, len(res[s]), "ROIs ->", pkl_path(s))


def figures():
    """Existing figure code, unchanged, pointed at the new published-label matrices."""
    import fig4a_ne_pairs as f4
    import ne_figures as nf
    rc.NE_PRE = rc.NE_NONRESP = pkl_path("orig")
    rc.OUT = OUTD / "figures"
    sys.argv = ["fig4a_ne_pairs.py"]
    f4.main()   # the six pairs currently in the committed script
    core = dict(f4.CORE)
    f4.CORE.clear()
    f4.CORE.update({"cd4_cd8": ("Memory CD4 T cell", "CD8 T cell"),
                    "cancerprol_cd8": ("Cancer cell Prol", "CD8 T cell")})
    rc.OUT = OUTD / "figures_prespecified_cd8_pairs"
    f4.main()   # the three pairs in the brief / manuscript text
    f4.CORE.clear()
    f4.CORE.update(core)
    rc.OUT = OUTD / "figures"
    nf.main()   # Fig. 5C, S4-2, S5-1, S5-2, Table 1


def per_patient(ne, rois, a, b, by):
    rows = []
    for fov in rois.fov:
        m = ne.get(fov)
        if m is not None and a in m.index and b in m.columns:
            z = m.loc[a, b]
            rows.append((fov, 0.0 if pd.isna(z) or np.isinf(z) else float(z)))
    z = pd.DataFrame(rows, columns=["fov", "z"]).merge(rois, on="fov")
    return z.groupby(list(by), as_index=False).z.mean()


def test_rvsnr(pp):
    nr = pp.loc[pp.response == "Non-Responder", "z"].to_numpy()
    r = pp.loc[pp.response == "Responder", "z"].to_numpy()
    u, p = mannwhitneyu(nr, r, alternative="two-sided")
    lo, hi = statsutil.cliffs_delta_ci(nr, r)
    return dict(n_a=len(nr), n_b=len(r), median_a=np.median(nr), median_b=np.median(r), U=u, p=p,
                delta=statsutil.cliffs_delta(nr, r), lo=lo, hi=hi)


def test_prepost(pp):
    pre = pp[pp.sample_type == "pre"].set_index("patient_id").z
    post = pp[pp.sample_type == "post"].set_index("patient_id").z
    u, p = mannwhitneyu(pre, post, alternative="two-sided")
    lo, hi = statsutil.cliffs_delta_ci(post.to_numpy(), pre.to_numpy())
    both = pre.index.intersection(post.index)
    w, pw = wilcoxon(post[both], pre[both])
    pt = bc.paired_test((post[both] - pre[both]).to_numpy(), np.random.default_rng(0))
    return dict(n_a=len(pre), n_b=len(post), median_a=pre.median(), median_b=post.median(), U=u, p=p,
                delta=statsutil.cliffs_delta(post.to_numpy(), pre.to_numpy()), lo=lo, hi=hi,
                n_paired=len(both), W=w, p_signed_rank=pw, rb=pt["rbc"], rb_lo=pt["lo"], rb_hi=pt["hi"])


def stats():
    rt = c.roi_table()
    rt = rt[rt.fov.map(rc.in_revision_cohort)]
    pre = rt[rt.sample_type == "pre"]
    nr = rt[rt.response == "Non-Responder"]
    assert len(pre) == 593 and pre.patient_id.nunique() == 62
    sources = {"old stored": {"pre": pickle.load(open(OLD_PRE, "rb")), "nr": pickle.load(open(OLD_NR, "rb"))}}
    for s in SCEN:
        m = pickle.load(open(pkl_path(s), "rb"))
        sources[f"new {s}"] = {"pre": m, "nr": m}
    rows = []
    for src, ne in sources.items():
        sets = [("Fig. 4A", FIG4A_SCRIPT, "rvsnr"), ("Prespecified CD8 pairs", FIG4A_BRIEF, "rvsnr"),
                ("Fig. S3-X only", S3X_B7H4, "rvsnr"), ("Removed from paper", S3X_EXTRA, "rvsnr"),
                ("Fig. 5C", FIG5C, "prepost")]
        for fig, pairs, kind in sets:
            block = []
            for name, (a, b) in pairs.items():
                if src == "new tregStrict" and "Regulatory" not in name:
                    continue
                if kind == "rvsnr":
                    r = test_rvsnr(per_patient(ne["pre"], pre, a, b, ("patient_id", "response")))
                else:
                    r = test_prepost(per_patient(ne["nr"], nr, a, b, ("patient_id", "sample_type")))
                block.append(dict(source=src, figure=fig, pair=name, **r))
            if len(block) == len(pairs) and len(block) > 1:
                q = rc.bh([x["p"] for x in block])
                for x, qq in zip(block, q):
                    x["q_BH"] = qq
                if kind == "prepost":
                    q2 = rc.bh([x["p_signed_rank"] for x in block])
                    for x, qq in zip(block, q2):
                        x["q_signed_rank_BH"] = qq
            rows.extend(block)
    st = pd.DataFrame(rows)
    st.to_csv(OUTD / "ne_regen_stats.csv", index=False)
    with pd.option_context("display.width", 250):
        print(st.round(4).to_string(index=False))
    return st


def s3x():
    """Re-render Fig. S3-X with its NE rows taken from the new matrices (published labels
    and flagged removed); the Cancer : Macrophage + HLA row is dropped (removed from the
    paper). Writes output/ne_regen/fig_s3x_2026-12-18.png/.pdf; fig_s3x.py is unchanged."""
    import fig_s3x as fx
    pre = c.pre_cohort("primary")
    rows = []
    keys = {"CD8-MemoryCD4": ("Memory CD4 T cell", "CD8 T cell"),
            "CD8-CancerProl": ("Cancer cell Prol", "CD8 T cell"),
            "B7H4-Cancer": ("B7H4 Cancer cell", "Cancer cell")}
    for scen in ("orig", "rmS"):
        ne = pickle.load(open(pkl_path(scen), "rb"))
        for key, (a, b) in keys.items():
            r = test_rvsnr(per_patient(ne, pre, a, b, ("patient_id", "response")))
            rows.append(dict(scenario=scen, pair=key, cliffs_delta=r["delta"], ci_low=r["lo"], ci_high=r["hi"],
                             p=r["p"], n_nr=r["n_a"], n_r=r["n_b"]))
    new = pd.DataFrame(rows)
    new.to_csv(OUTD / "fig_s3x_ne_rows_2026-12-18.csv", index=False)
    print(new.round(3).to_string(index=False))
    orig_rows = fx.forest_rows

    def forest_rows():
        spec = orig_rows()
        out = []
        for name, d in spec:
            if "Macrophage + HLA" in name:
                continue
            for key in keys:
                lbl = {"CD8-MemoryCD4": "Memory CD4", "CD8-CancerProl": "Cancer cell Prol",
                       "B7H4-Cancer": "NE B7H4"}[key]
                if name.startswith("NE") and lbl in name:
                    d = new[new.pair == key]
                    name = name.replace(" (Fig. 4A)", "\n(prespecified)" if key == "B7H4-Cancer"
                                        else "\n(Fig. 4A, prespecified)")
            out.append((name, d))
        return out

    import shutil
    fx.forest_rows = forest_rows
    keep = {ext: OUTD / f"_fig_s3x_current.{ext}" for ext in ("png", "pdf")}
    for ext, tmp in keep.items():   # fig_s3x.main writes to output/fig_s3x.*: protect the current files
        shutil.copy2(c.OUT / f"fig_s3x.{ext}", tmp)
    try:
        fx.main()
        for ext in keep:
            (c.OUT / f"fig_s3x.{ext}").replace(OUTD / f"fig_s3x_{TAG}.{ext}")
    finally:
        for ext, tmp in keep.items():
            tmp.replace(c.OUT / f"fig_s3x.{ext}")


if __name__ == "__main__":
    step = sys.argv[1] if len(sys.argv) > 1 else "all"
    if step in ("compute", "all"):
        compute()
    if step in ("figures", "all"):
        figures()
    if step in ("stats", "all"):
        stats()
    if step in ("s3x", "all"):
        s3x()
