#!/usr/bin/env python
"""Stage 3: embeddings, batch-correction metrics, biological conservation, bootstrap.

Reads the paired tables from stage 2 and computes, for each independently and
with identical parameters and seed:

  batch mixing        iLISI, graph connectivity, ASW-batch, PCR
  bio conservation    ASW-cell-type, ARI, NMI (Leiden vs Pixie)

then bootstraps the corrected-minus-uncorrected difference at the PATIENT
level, and writes a results CSV plus a metric panel figure.

    python 03_metrics.py                       # primary: pre-treatment cohort
    python 03_metrics.py --cohort all          # sensitivity: every ROI
    python 03_metrics.py --batch-subset 4      # sensitivity: response-balanced

Sign conventions are stated explicitly in the output for every metric, because
they differ between metrics and scib's normalisation inverts some of them.

Three design points the spec did not have to confront, resolved here:

1. Subsampling. Silhouette is O(n^2) and the cohort has 3.2M cells, so ASW is
   computed on a stratified subsample and the graph metrics on a larger one.
   The SAME cell indices are used for both tables, so the pairing is exact.

2. Bootstrap. Recomputing embeddings 1000 times is not feasible. Metrics with
   a per-cell value (iLISI, both ASWs) are computed once and then aggregated
   over bootstrap-resampled PATIENTS -- which is what resampling at the patient
   level means, and it correctly propagates the dependence between cells of the
   same patient. Metrics that are global but cheap (ARI, NMI, PCR) are fully
   recomputed per replicate from precomputed labels and PCs. Graph connectivity
   is defined on the whole graph and is reported as a point estimate only.

3. scib. Metrics are implemented directly against numpy/sklearn so the script
   does not depend on an install that may not be possible on the workstation.
   If scib IS importable, --cross-check-scib compares against it and reports
   any disagreement rather than silently preferring one.

Known caveat, recorded rather than engineered around: the Pixie labels were
derived from CLAHE-corrected data, so the conservation metrics mildly favour
the corrected table. This is stated in the output and belongs in the rebuttal.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

IN_DIR = Path(__file__).resolve().parent / "output"
OUT_DIR = Path(__file__).resolve().parent / "output"

BATCH_KEY = "Stain_Batch"
LABEL_KEY = "Pixie"
PATIENT_KEY = "Patient_ID"
ROI_KEY = "acquisition_ID"

N_PCS = 30
N_NEIGHBORS = 15
LEIDEN_RESOLUTION = 1.0
SEED = 0

N_GRAPH_CELLS = 100_000   # for iLISI, graph connectivity, Leiden, UMAP
N_ASW_CELLS = 10_000      # silhouette is O(n^2)
N_BOOTSTRAP = 1000

# Higher is better for every metric as reported here; ASW-batch and PCR are
# inverted at the point of computation so the whole table reads one way.
METRIC_DIRECTION = {
    "iLISI (batch mixing)": "higher = better mixing",
    "graph connectivity": "higher = better",
    "ASW-batch (1-|sil|, scib convention)": "higher = less batch structure",
    "PCR (1 - R2 of batch on PCs)": "higher = less variance explained by batch",
    "ASW-cell-type": "higher = better conservation",
    "ARI (Leiden vs Pixie)": "higher = better conservation",
    "NMI (Leiden vs Pixie)": "higher = better conservation",
}
BATCH_METRICS = list(METRIC_DIRECTION)[:4]


def log(msg, t0):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# metric implementations
# --------------------------------------------------------------------------

def ilisi_per_cell(neighbor_idx, batch_codes, n_batches):
    """Inverse Simpson index of batch identity among each cell's neighbours.

    1 means every neighbour shares the cell's batch (no mixing); n_batches
    means neighbours are drawn evenly from all batches (perfect mixing).
    Uniform neighbour weights -- the Gaussian-kernel weighting of the original
    LISI changes the value slightly but not the ordering between two embeddings
    computed with identical parameters, which is all this comparison needs.
    """
    neigh_batches = batch_codes[neighbor_idx]
    counts = np.zeros((neigh_batches.shape[0], n_batches), dtype=np.float32)
    for b in range(n_batches):
        counts[:, b] = (neigh_batches == b).sum(axis=1)
    p = counts / counts.sum(axis=1, keepdims=True)
    return 1.0 / np.square(p).sum(axis=1)


def scib_crosscheck(embeddings, batch_key, label_key):
    """Recompute the metrics with scib and return them beside ours.

    Every call is wrapped: scib's function signatures have changed across
    releases, so a metric that fails records the error rather than aborting the
    comparison. Nothing here overrides the native values -- disagreement is
    reported for a human to adjudicate, since silently preferring one
    implementation is how a wrong number gets into a rebuttal.
    """
    import scib

    def _prepare(adata):
        a = adata.copy()
        # scib expects categorical/string grouping columns.
        a.obs["_batch"] = pd.Categorical(a.obs[batch_key].astype(str))
        a.obs["_label"] = pd.Categorical(a.obs[label_key].astype(str))
        return a

    calls = {
        "iLISI (normalised)": lambda a: scib.metrics.ilisi_graph(
            a, batch_key="_batch", type_="knn", use_rep="X_pca"),
        "graph connectivity": lambda a: scib.metrics.graph_connectivity(
            a, label_key="_label"),
        "ASW-batch": lambda a: scib.metrics.silhouette_batch(
            a, batch_key="_batch", label_key="_label", embed="X_pca", verbose=False),
        "ASW-cell-type": lambda a: scib.metrics.silhouette(
            a, label_key="_label", embed="X_pca"),
    }

    rows = []
    prepared = {name: _prepare(a) for name, a in embeddings.items()}
    for metric, fn in calls.items():
        row = {"metric": metric}
        for name, a in prepared.items():
            try:
                row[name] = float(fn(a))
            except Exception as exc:  # noqa: BLE001 - report, do not abort
                row[name] = np.nan
                row["error"] = f"{type(exc).__name__}: {exc}"
        rows.append(row)
    return pd.DataFrame(rows)


def normalise_ilisi(value, n_batches):
    """Rescale iLISI from [1, n_batches] to [0, 1].

    Raw iLISI is bounded by the NUMBER OF BATCHES, so values from cohorts with
    different batch counts are not comparable -- the primary run spans 6
    batches and the balanced-batch sensitivity run only 4, which made the
    latter's gain look smaller than it is.
    """
    if not np.isfinite(value) or n_batches < 2:
        return np.nan
    return (value - 1.0) / (n_batches - 1.0)


def graph_connectivity(connectivities, labels):
    """scib's graph connectivity: per cell type, the fraction of its cells in
    the largest connected component of the subgraph induced on that type.

    Measures whether cells of one type remain reachable from each other rather
    than fragmenting into batch-specific islands.
    """
    from scipy.sparse.csgraph import connected_components

    scores = []
    for lab in np.unique(labels):
        mask = labels == lab
        if mask.sum() < 2:
            continue
        sub = connectivities[mask][:, mask]
        n_comp, comp_labels = connected_components(sub, connection="weak")
        largest = np.bincount(comp_labels).max()
        scores.append(largest / mask.sum())
    return float(np.mean(scores)) if scores else np.nan


def asw_batch_per_cell(X, batch_codes, label_codes):
    """scib's batch ASW, per cell, already oriented so higher = better.

    Silhouette is computed with BATCH as the grouping, within each cell type
    separately, then folded as 1 - |s|. A cell sitting equally close to both
    batches scores near 1; one sitting in a batch-pure neighbourhood scores
    near 0. Restricting to within-cell-type is what stops genuine biological
    separation from being counted as batch structure.
    """
    from sklearn.metrics import silhouette_samples

    out = np.full(len(X), np.nan, dtype=np.float64)
    for lab in np.unique(label_codes):
        mask = label_codes == lab
        if mask.sum() < 10 or len(np.unique(batch_codes[mask])) < 2:
            continue
        s = silhouette_samples(X[mask], batch_codes[mask])
        out[mask] = 1.0 - np.abs(s)
    return out


def asw_label_per_cell(X, label_codes):
    """Cell-type ASW, per cell, rescaled from [-1,1] to [0,1]."""
    from sklearn.metrics import silhouette_samples

    if len(np.unique(label_codes)) < 2:
        return np.full(len(X), np.nan)
    return (silhouette_samples(X, label_codes) + 1.0) / 2.0


def pcr(pcs, variances, batch_codes):
    """Principal component regression, returned as 1 - R2 so higher = better.

    Variance-weighted mean R^2 from regressing each PC on batch identity: the
    share of total variance that batch explains. Reported inverted to match the
    direction of every other metric in the table.
    """
    from sklearn.linear_model import LinearRegression

    design = pd.get_dummies(pd.Series(batch_codes).astype("category"),
                            drop_first=True).to_numpy(dtype=float)
    if design.shape[1] == 0:
        return np.nan
    r2 = np.empty(pcs.shape[1])
    for i in range(pcs.shape[1]):
        y = pcs[:, i]
        pred = LinearRegression().fit(design, y).predict(design)
        ss_tot = np.sum((y - y.mean()) ** 2)
        r2[i] = 1.0 - np.sum((y - pred) ** 2) / ss_tot if ss_tot > 0 else 0.0
    return float(1.0 - np.average(r2, weights=variances))


# --------------------------------------------------------------------------
# embedding
# --------------------------------------------------------------------------

def choose_cluster_method(resolution, n_fallback_clusters):
    """Decide Leiden vs KMeans ONCE, before either table is clustered.

    Deciding per table is a trap: a first run had the corrected table fall back
    to KMeans and the uncorrected one use Leiden, because a conda install of
    igraph finished midway through the run. ARI comparing KMeans against Leiden
    is meaningless. Probing the dependency once and committing to the result
    means both tables are always clustered the same way.
    """
    try:
        import igraph  # noqa: F401
        import leidenalg  # noqa: F401
        return "leiden", f"Leiden (resolution {resolution}, flavor=leidenalg)"
    except ImportError:
        return "kmeans", (f"KMeans (k={n_fallback_clusters}); Leiden unavailable, "
                          "igraph/leidenalg not importable")


def cluster(adata, sc, method, resolution, n_fallback_clusters):
    """Apply the pre-chosen clustering. Never decides for itself."""
    if method == "leiden":
        # Pinned explicitly: scanpy warns that the default backend will change
        # from leidenalg to igraph, and results must not depend on which scanpy
        # version happens to be installed. Older scanpy has no `flavor` kwarg,
        # where leidenalg is already the only behaviour, so the fallback is
        # equivalent rather than a silent change of method.
        try:
            sc.tl.leiden(adata, resolution=resolution, key_added="leiden",
                         random_state=SEED, flavor="leidenalg", directed=True)
        except TypeError:
            sc.tl.leiden(adata, resolution=resolution, key_added="leiden",
                         random_state=SEED)
    else:
        from sklearn.cluster import KMeans

        km = KMeans(n_clusters=n_fallback_clusters, random_state=SEED, n_init=10)
        adata.obs["leiden"] = pd.Categorical(
            km.fit_predict(adata.obsm["X_pca"]).astype(str))


def embed(adata, sc, t0, name, method, n_pcs=N_PCS, resolution=LEIDEN_RESOLUTION,
          n_fallback_clusters=20):
    """PCA -> neighbours -> UMAP -> clustering, identical parameters and seed."""
    n_pcs = min(n_pcs, adata.n_vars - 1, adata.n_obs - 1)
    sc.pp.pca(adata, n_comps=n_pcs, svd_solver="arpack", random_state=SEED)
    log(f"{name}: PCA done", t0)
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, use_rep="X_pca", random_state=SEED)
    log(f"{name}: neighbours done", t0)
    sc.tl.umap(adata, random_state=SEED)
    log(f"{name}: UMAP done", t0)
    cluster(adata, sc, method, resolution, n_fallback_clusters)
    log(f"{name}: clustered -> {adata.obs['leiden'].nunique()} clusters", t0)


def neighbor_indices(adata, k):
    """Row-wise neighbour indices from the scanpy connectivity graph."""
    dist = adata.obsp["distances"]
    counts = np.diff(dist.indptr)
    # scanpy gives every cell the same number of neighbours, so the common case
    # is a single reshape rather than a per-row loop over millions of cells.
    if counts.size and (counts == counts[0]).all() and counts[0] >= k:
        return dist.indices.reshape(adata.n_obs, counts[0])[:, :k].astype(np.int64)

    idx = np.zeros((adata.n_obs, k), dtype=np.int64)
    for i in range(adata.n_obs):
        row = dist.indices[dist.indptr[i]:dist.indptr[i + 1]]
        idx[i] = (row[:k] if len(row) >= k
                  else np.pad(row, (0, k - len(row)), constant_values=i))
    return idx


# --------------------------------------------------------------------------
# bootstrap
# --------------------------------------------------------------------------

def bootstrap_difference(per_cell_a, per_cell_b, patients, rng, n_rep):
    """Patient-level bootstrap of the difference in a per-cell metric.

    Resamples PATIENTS with replacement -- cells within a patient are not
    independent, so resampling cells would understate the interval badly.
    """
    uniq = np.unique(patients)
    groups = {p: np.where(patients == p)[0] for p in uniq}
    diffs = np.empty(n_rep)
    for r in range(n_rep):
        picked = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([groups[p] for p in picked])
        diffs[r] = np.nanmean(per_cell_a[idx]) - np.nanmean(per_cell_b[idx])
    return diffs


def bootstrap_global(fn_a, fn_b, patients, rng, n_rep):
    """Same, for metrics that must be recomputed on the resampled cells."""
    uniq = np.unique(patients)
    groups = {p: np.where(patients == p)[0] for p in uniq}
    diffs = np.empty(n_rep)
    for r in range(n_rep):
        picked = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([groups[p] for p in picked])
        diffs[r] = fn_a(idx) - fn_b(idx)
    return diffs


def ci(values, observed, alpha=0.05):
    """Basic (reverse-percentile) bootstrap interval, plus the raw percentiles.

    The percentile interval is wrong here. Resampling patients with replacement
    duplicates whole patients' worth of cells, and ARI/NMI are sensitive to
    that: their bootstrap distribution sits systematically below the observed
    difference, so the percentile interval can exclude the point estimate
    entirely -- which is what a first run produced (ARI difference 0.478,
    percentile interval 0.333-0.472).

    The basic bootstrap uses the bootstrap distribution to estimate the
    distribution of (estimate - truth) and reflects it around the observed
    value, which is exactly the bias this resampling scheme introduces. Both
    intervals and the bias are reported so the correction is visible rather
    than hidden.
    """
    lo_q, hi_q = np.percentile(values, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return {
        "ci_low": float(2 * observed - hi_q),
        "ci_high": float(2 * observed - lo_q),
        "pct_low": float(lo_q),
        "pct_high": float(hi_q),
        "bootstrap_bias": float(np.mean(values) - observed),
    }


# --------------------------------------------------------------------------

METRIC_PANEL_XLABEL = "\u0394 (CLAHE \u2212 uncorrected); > 0 favours CLAHE"


def plot_metric_panel(table, tag, fig_path):
    """Forest plot of corrected - uncorrected differences with bootstrap CIs.

    `table` is the metrics table this script writes to metrics_<tag>.csv, so the
    panel can be re-drawn from the stored CSV (--replot-from) without
    recomputing any metric.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for ax, fam, title in [(axes[0], "batch", "Batch mixing"),
                           (axes[1], "biological", "Biological conservation")]:
        sub = table[table["family"] == fam]
        y = np.arange(len(sub))
        ax.hlines(y, sub["ci_low"], sub["ci_high"], color="#888888", lw=2)
        ax.plot(sub["difference"], y, "o", color="#222222", zorder=3)
        ax.axvline(0, color="#bb2222", lw=1, ls="--")
        ax.set_yticks(y)
        ax.set_yticklabels([m.split(" (")[0] for m in sub["metric"]])
        ax.set_xlabel(METRIC_PANEL_XLABEL)
        ax.set_title(f"{title}\n95% CI, patient-level bootstrap")
        ax.invert_yaxis()
    fig.suptitle(f"CLAHE batch correction: {tag}", fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", type=Path, default=IN_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--cohort", choices=["pre", "revision", "all"], default="pre",
                    help="pre = revision cohort restricted to pre-treatment (primary)")
    ap.add_argument("--batch-subset", type=int, nargs="*", default=None,
                    help="Restrict to these Stain_Batch values (e.g. 4 for the "
                         "response-balanced sensitivity analysis)")
    ap.add_argument("--n-graph-cells", type=int, default=N_GRAPH_CELLS)
    ap.add_argument("--n-asw-cells", type=int, default=N_ASW_CELLS)
    ap.add_argument("--n-bootstrap", type=int, default=N_BOOTSTRAP)
    ap.add_argument("--leiden-resolution", type=float, default=LEIDEN_RESOLUTION)
    ap.add_argument("--cross-check-scib", action="store_true")
    ap.add_argument("--tag", default=None, help="Suffix for output filenames")
    ap.add_argument("--replot-from", type=Path, default=None, metavar="CSV",
                    help="Only re-draw the metric panel from a stored "
                         "metrics_<tag>.csv; computes nothing")
    args = ap.parse_args()

    if args.replot_from is not None:
        table = pd.read_csv(args.replot_from)
        tag = args.tag or args.replot_from.stem.removeprefix("metrics_")
        args.out_dir.mkdir(parents=True, exist_ok=True)
        fig_path = args.out_dir / f"metric_panel_{tag}.png"
        plot_metric_panel(table, tag, fig_path)
        print(f"re-drew {fig_path} from {args.replot_from}")
        return 0

    import anndata as ad
    import scanpy as sc

    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "reconcile", Path(__file__).resolve().parent / "01_reconcile.py")
    reconcile = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reconcile)

    t0 = time.time()
    tag = args.tag or (args.cohort + (f"_batch{'-'.join(map(str, args.batch_subset))}"
                                      if args.batch_subset else ""))
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    rep = reconcile.Report()
    rep(f"# CLAHE batch-correction evaluation -- stage 3 metrics ({tag})\n")

    cor = ad.read_h5ad(args.in_dir / "adata_corrected.h5ad")
    unc = ad.read_h5ad(args.in_dir / "adata_uncorrected.h5ad")
    log(f"loaded {cor.shape}", t0)

    # --- cohort selection, identical for both tables -----------------------
    rep.h("Cohort")
    keep = np.ones(cor.n_obs, dtype=bool)
    if args.cohort in ("pre", "revision"):
        keep &= cor.obs["in_revision_cohort"].to_numpy()
    if args.cohort == "pre":
        keep &= cor.obs["is_pre_treatment"].to_numpy()
    if args.batch_subset:
        keep &= cor.obs[BATCH_KEY].isin(args.batch_subset).to_numpy()

    rep(f"- cohort: `{args.cohort}`"
        + (f", batches {args.batch_subset}" if args.batch_subset else ""))
    rep(f"- cells {int(keep.sum()):,}, ROIs {cor.obs.loc[keep, ROI_KEY].nunique()}, "
        f"patients {cor.obs.loc[keep, PATIENT_KEY].nunique()}")

    obs = cor.obs[keep]
    rep("\nBatch x response, at ROI level -- read the metrics against this:\n")
    roi = obs.drop_duplicates(ROI_KEY)
    rep.table(pd.crosstab(roi[BATCH_KEY], roi["Response"], margins=True))
    # De-duplicate on the PAIR, not on patient alone: three patients have samples
    # in two batches, and collapsing to one row per patient assigns them to
    # whichever batch happened to come first. That silently under-reported the
    # confound -- a first run flagged only batch 6 when 6 and 7 are both
    # responder-only.
    pat = obs.drop_duplicates([PATIENT_KEY, BATCH_KEY])
    single = [b for b, g in pat.groupby(BATCH_KEY)["Response"].nunique().items() if g == 1]
    if single:
        rep(f"\n**Batches with a single response group: {single}.** Between-batch "
            "differences there are partly real biology, so improved mixing is not "
            "unambiguously good. See the batch-4-only run for a balanced comparison.")

    # --- subsample: same cells for both tables -----------------------------
    idx_all = np.where(keep)[0]
    n_graph = min(args.n_graph_cells, len(idx_all))
    graph_idx = np.sort(rng.choice(idx_all, size=n_graph, replace=False))
    asw_idx_local = np.sort(rng.choice(n_graph, size=min(args.n_asw_cells, n_graph),
                                       replace=False))

    rep.h("Subsampling")
    rep(f"- graph metrics (iLISI, connectivity, Leiden, UMAP, PCR): "
        f"{n_graph:,} cells")
    rep(f"- silhouette metrics (ASW-batch, ASW-cell-type): "
        f"{len(asw_idx_local):,} cells, since silhouette is O(n^2)")
    rep("- the identical cell indices are used for both tables, so every "
        "comparison is exactly paired")

    results = {}
    per_cell = {}
    embeddings = {}
    n_pixie = cor.obs.loc[keep, LABEL_KEY].nunique()
    cluster_method, cluster_described = choose_cluster_method(
        args.leiden_resolution, n_pixie)
    log(f"clustering method fixed up front: {cluster_described}", t0)

    for name, adata in [("corrected", cor), ("uncorrected", unc)]:
        sub = adata[graph_idx].copy()
        sub.X = sub.layers["scaled"]
        embed(sub, sc, t0, name, cluster_method, resolution=args.leiden_resolution,
              n_fallback_clusters=n_pixie)
        embeddings[name] = sub

    batch_codes = pd.Categorical(embeddings["corrected"].obs[BATCH_KEY]).codes
    label_codes = pd.Categorical(embeddings["corrected"].obs[LABEL_KEY]).codes
    patients = embeddings["corrected"].obs[PATIENT_KEY].to_numpy()
    n_batches = len(np.unique(batch_codes))

    for name, sub in embeddings.items():
        nn = neighbor_indices(sub, N_NEIGHBORS)
        per_cell[(name, "iLISI (batch mixing)")] = ilisi_per_cell(nn, batch_codes, n_batches)
        results[(name, "graph connectivity")] = graph_connectivity(
            sub.obsp["connectivities"], label_codes)
        log(f"{name}: iLISI + connectivity done", t0)

        Xa = sub.obsm["X_pca"][asw_idx_local]
        per_cell[(name, "ASW-batch (1-|sil|, scib convention)")] = asw_batch_per_cell(
            Xa, batch_codes[asw_idx_local], label_codes[asw_idx_local])
        per_cell[(name, "ASW-cell-type")] = asw_label_per_cell(
            Xa, label_codes[asw_idx_local])
        log(f"{name}: silhouettes done", t0)

    # --- point estimates ---------------------------------------------------
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

    leiden = {n: pd.Categorical(s.obs["leiden"]).codes for n, s in embeddings.items()}
    pcs = {n: s.obsm["X_pca"] for n, s in embeddings.items()}
    variances = {n: s.uns["pca"]["variance"] for n, s in embeddings.items()}

    for name in embeddings:
        results[(name, "ARI (Leiden vs Pixie)")] = adjusted_rand_score(
            label_codes, leiden[name])
        results[(name, "NMI (Leiden vs Pixie)")] = normalized_mutual_info_score(
            label_codes, leiden[name])
        results[(name, "PCR (1 - R2 of batch on PCs)")] = pcr(
            pcs[name], variances[name], batch_codes)
        for metric in ["iLISI (batch mixing)", "ASW-batch (1-|sil|, scib convention)",
                       "ASW-cell-type"]:
            results[(name, metric)] = float(np.nanmean(per_cell[(name, metric)]))
    log("point estimates done", t0)

    # --- bootstrap ---------------------------------------------------------
    rep.h("Clustering for ARI / NMI")
    rep(f"- {cluster_described}, identical for both tables")
    if cluster_method != "leiden":
        rep("- Leiden was unavailable (igraph/leidenalg not installed and the "
            "workstation may not be able to install it). ARI and NMI are therefore "
            "against KMeans, not Leiden. Both tables use the identical method, "
            "parameters and seed, so the DIFFERENCE between them remains "
            "interpretable, but the absolute values are not comparable to published "
            "Leiden-based ARI/NMI figures.")

    rep.h("Bootstrap")
    rep(f"- {args.n_bootstrap} replicates, resampling **patients** with replacement "
        f"({len(np.unique(patients))} patients), not cells")
    rep("- per-cell metrics are re-aggregated over the resampled patients; ARI, NMI "
        "and PCR are fully recomputed on the resampled cells")
    rep("- graph connectivity is a whole-graph quantity and is reported as a point "
        "estimate with no interval")

    intervals = {}
    per_cell_metrics = ["iLISI (batch mixing)",
                        "ASW-batch (1-|sil|, scib convention)", "ASW-cell-type"]
    for metric in per_cell_metrics:
        pat_vec = patients[asw_idx_local] if metric != "iLISI (batch mixing)" else patients
        diffs = bootstrap_difference(per_cell[("corrected", metric)],
                                     per_cell[("uncorrected", metric)],
                                     pat_vec, rng, args.n_bootstrap)
        observed = (results[("corrected", metric)] - results[("uncorrected", metric)])
        intervals[metric] = ci(diffs, observed)
    log("bootstrap: per-cell metrics done", t0)

    for metric, fn in [
        ("ARI (Leiden vs Pixie)",
         lambda n: (lambda i: adjusted_rand_score(label_codes[i], leiden[n][i]))),
        ("NMI (Leiden vs Pixie)",
         lambda n: (lambda i: normalized_mutual_info_score(label_codes[i], leiden[n][i]))),
        ("PCR (1 - R2 of batch on PCs)",
         lambda n: (lambda i: pcr(pcs[n][i], variances[n], batch_codes[i]))),
    ]:
        reps = min(args.n_bootstrap, 200) if metric.startswith("PCR") else args.n_bootstrap
        diffs = bootstrap_global(fn("corrected"), fn("uncorrected"),
                                 patients, rng, reps)
        observed = (results[("corrected", metric)] - results[("uncorrected", metric)])
        intervals[metric] = ci(diffs, observed)
        log(f"bootstrap: {metric} done ({reps} reps)", t0)

    # --- results table -----------------------------------------------------
    rows = []
    label_for = {"ARI (Leiden vs Pixie)": f"ARI ({cluster_method} vs Pixie)",
                 "NMI (Leiden vs Pixie)": f"NMI ({cluster_method} vs Pixie)"}
    for metric, direction in METRIC_DIRECTION.items():
        c = results.get(("corrected", metric), np.nan)
        u = results.get(("uncorrected", metric), np.nan)
        iv = intervals.get(metric, {})
        lo = iv.get("ci_low", np.nan)
        hi = iv.get("ci_high", np.nan)
        rows.append({
            "metric": label_for.get(metric, metric),
            "family": "batch" if metric in BATCH_METRICS else "biological",
            "direction": direction,
            "corrected": c,
            "uncorrected": u,
            "difference": c - u,
            "ci_low": lo,
            "ci_high": hi,
            "pct_low": iv.get("pct_low", np.nan),
            "pct_high": iv.get("pct_high", np.nan),
            "bootstrap_bias": iv.get("bootstrap_bias", np.nan),
            "n_batches": n_batches,
            "corrected_norm": (normalise_ilisi(c, n_batches)
                               if metric.startswith("iLISI") else np.nan),
            "uncorrected_norm": (normalise_ilisi(u, n_batches)
                                 if metric.startswith("iLISI") else np.nan),
            "interval_excludes_zero": bool(np.isfinite(lo) and (lo > 0 or hi < 0)),
        })
    table = pd.DataFrame(rows)
    csv_path = out_dir / f"metrics_{tag}.csv"
    table.to_csv(csv_path, index=False)

    rep.h("Results")
    rep(f"Every metric is oriented so that **higher is better**; ASW-batch and PCR "
        "are inverted at computation to achieve this, following scib's normalised "
        "convention. `difference` is corrected minus uncorrected, so a positive "
        "value favours CLAHE.\n")
    rep.table(table.drop(columns=["direction", "pct_low", "pct_high"]).round(4))
    rep("\niLISI is bounded by the number of batches ({n_batches} here), so it cannot be "
        "compared across cohorts with different batch counts; `corrected_norm` and "
        "`uncorrected_norm` in the CSV rescale it to [0, 1] for that purpose.\n\n"
        "`ci_low`/`ci_high` are basic (reverse-percentile) bootstrap intervals. "
        "`bootstrap_bias` is the mean bootstrap difference minus the observed one: "
        "resampling patients with replacement duplicates whole patients, which biases "
        "ARI and NMI downward, and a raw percentile interval can then exclude the "
        "point estimate. The raw percentiles are kept in the CSV as `pct_low`/"
        "`pct_high` so the correction is auditable.")

    rep.h("Reading these numbers")
    worse = table[(table["family"] == "biological") & (table["difference"] < 0)
                  & table["interval_excludes_zero"]]
    better = table[(table["family"] == "batch") & (table["difference"] > 0)
                   & table["interval_excludes_zero"]]
    rep(f"- batch metrics significantly improved by CLAHE: {len(better)} of "
        f"{len(BATCH_METRICS)}")
    rep(f"- biological conservation metrics significantly REDUCED by CLAHE: "
        f"{len(worse)} of {len(METRIC_DIRECTION) - len(BATCH_METRICS)}")
    if len(worse):
        rep(f"\n**Conservation drops on: {list(worse['metric'])}.** The spec asks "
            "for this to be raised immediately rather than buried -- it changes the "
            "rebuttal, because it means CLAHE is removing biological signal along "
            "with batch signal.")
    rep("\n**Caveat, to be stated in the rebuttal**: the Pixie labels were derived "
        "from CLAHE-corrected data, so ASW-cell-type, ARI and NMI mildly favour the "
        "corrected table by construction. Conservation metrics that are merely "
        "unchanged should be read in that light. Re-clustering and re-annotating "
        "the uncorrected data from scratch would remove this asymmetry and is a "
        "much larger job, deliberately not attempted here.")
    rep("\n**Patient identity is not used as a secondary conservation label**: 59 of "
        "62 patients sit in a single stain batch, so patient and batch are nearly "
        "the same variable and the check would be uninformative.")

    # --- figure ------------------------------------------------------------
    fig_path = out_dir / f"metric_panel_{tag}.png"
    plot_metric_panel(table, tag, fig_path)

    # --- optional scib cross-check ----------------------------------------
    if args.cross_check_scib:
        rep.h("scib cross-check")
        try:
            import scib  # noqa: F401
        except ImportError as exc:
            rep(f"scib not importable (`{exc}`). All metrics above are the native "
                "implementations. Installing scib and re-running with "
                "--cross-check-scib would validate them against the reference.")
        else:
            cross = scib_crosscheck(embeddings, BATCH_KEY, LABEL_KEY)
            cross["native_corrected"] = [
                normalise_ilisi(results[("corrected", "iLISI (batch mixing)")], n_batches),
                results[("corrected", "graph connectivity")],
                results[("corrected", "ASW-batch (1-|sil|, scib convention)")],
                results[("corrected", "ASW-cell-type")]]
            cross["native_uncorrected"] = [
                normalise_ilisi(results[("uncorrected", "iLISI (batch mixing)")], n_batches),
                results[("uncorrected", "graph connectivity")],
                results[("uncorrected", "ASW-batch (1-|sil|, scib convention)")],
                results[("uncorrected", "ASW-cell-type")]]
            # Compare the quantity actually reported -- the corrected-minus-
            # uncorrected difference -- not just the corrected column. Checking
            # one column alone passed iLISI as agreeing when the two
            # implementations differed by 0.057 on the difference itself.
            cross["scib_difference"] = cross["corrected"] - cross["uncorrected"]
            cross["native_difference"] = (cross["native_corrected"]
                                          - cross["native_uncorrected"])
            cross["abs_diff_of_difference"] = (cross["scib_difference"]
                                               - cross["native_difference"]).abs()
            cross["abs_diff_corrected"] = (cross["corrected"]
                                           - cross["native_corrected"]).abs()
            cross.to_csv(out_dir / f"scib_crosscheck_{tag}.csv", index=False)
            rep(f"scib {getattr(scib, '__version__', 'unknown')}. Native iLISI is "
                "compared after normalising to [0,1], which is scib's convention.\n")
            rep.table(cross.round(4))
            big = cross[cross["abs_diff_of_difference"] > 0.05]
            if len(big):
                for _, row in big.iterrows():
                    rep(f"\n**{row['metric']}: scib and the native implementation "
                        f"disagree on the reported difference** "
                        f"({row['scib_difference']:.4f} vs "
                        f"{row['native_difference']:.4f}). Neither overrides the "
                        "other. Decide which to quote, and say which was used. For "
                        "iLISI specifically, the native version uses uniform "
                        "neighbour weights where scib uses a perplexity-based "
                        "kernel, so some disagreement is expected rather than a "
                        "sign either is wrong.")
            else:
                rep("\nEvery metric agrees with scib to within 0.05 on the reported "
                    "difference, so the native implementations can be quoted "
                    "without qualification.")

    (out_dir / f"embedding_{tag}.json").write_text(json.dumps({
        "n_pcs": N_PCS, "n_neighbors": N_NEIGHBORS,
        "leiden_resolution": args.leiden_resolution, "seed": SEED,
        "n_graph_cells": int(n_graph), "n_asw_cells": int(len(asw_idx_local)),
        "n_bootstrap": args.n_bootstrap,
        "clustering": cluster_described,
        "leiden_clusters": {n: int(pd.Series(v).nunique()) for n, v in leiden.items()},
    }, indent=2))

    rep(f"\nWritten: `{csv_path.name}`, `{fig_path.name}`.")
    rep.write(out_dir / f"metrics_report_{tag}.md")
    log("done", t0)
    return 0


if __name__ == "__main__":
    sys.exit(main())
