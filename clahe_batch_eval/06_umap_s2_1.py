#!/usr/bin/env python
"""Fig. 2B and Fig. S2-1A: UMAP of per-cell intensities before and after CLAHE.

Replaces the published panels, which came from an exploratory notebook with no
fixed seed and a separately built "before" table. Here both views come from the
stage 2 paired tables, so the cells, masks and cell type labels are identical
and only CLAHE differs:

    adata_uncorrected.h5ad   denoised only
    adata_corrected.h5ad     denoised + CLAHE (the published intensities)

Embedding as in 03_metrics.py: scaled layer, PCA to 30 components,
15-nearest-neighbour graph, UMAP, seed 0, on a 100,000-cell subsample drawn
with the same generator, so for the same cohort the cells match the stage 3
embedding exactly. No clustering is run.

    python 06_umap_s2_1.py                    # revision cohort, 808 ROIs (default)
    python 06_umap_s2_1.py --cohort pre       # pre-treatment only, as Fig. S2-2
    python 06_umap_s2_1.py --replot-from output/umap_revision.parquet

Output (under --out-dir): umap_<cohort>.parquet with both embeddings and the
cell metadata; fig_umap_<cohort>.png/.pdf with all three rows (staining
batch, patient, cell type; columns uncorrected and corrected); and the two
figure versions, fig_umap_<cohort>_2B (batch row) and _S2-1A (patient and
cell type rows)
(the cell type row shows that biological structure is kept).

Adopt it for 2B/S2-1A only if the corrected view visibly mixes batches. The
caption should say the batch effect is "substantially reduced", not removed
(Fig. S2-2: variance explained by batch 17.6% to 1.5%).
"""
import argparse
import importlib.util
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("metrics", HERE / "03_metrics.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

IN_DIR = Path(__file__).resolve().parent / "output"
OUT_DIR = Path(__file__).resolve().parent / "output"
POINT_SIZE = 0.3
# Manuscript names for cell table labels (as in Cell Counts.ipynb)
LABEL_NAMES = {"Macrophage": "Macrophage M1", "Monocyte": "NonCl Monocyte", "B cell": "Unassigned"}


def select(obs: pd.DataFrame, cohort: str) -> np.ndarray:
    keep = np.ones(len(obs), dtype=bool)
    if cohort in ("pre", "revision"):
        keep &= obs["in_revision_cohort"].to_numpy()
    if cohort == "pre":
        keep &= obs["is_pre_treatment"].to_numpy()
    return keep


def compute(args) -> pd.DataFrame:
    import anndata as ad
    import scanpy as sc

    t0 = time.time()
    cor = ad.read_h5ad(args.in_dir / "adata_corrected.h5ad")
    unc = ad.read_h5ad(args.in_dir / "adata_uncorrected.h5ad")
    assert (cor.obs_names == unc.obs_names).all(), "paired tables out of order"
    m.log(f"loaded {cor.shape}", t0)

    keep = select(cor.obs, args.cohort)
    idx_all = np.where(keep)[0]
    rng = np.random.default_rng(m.SEED)  # same first draw as 03_metrics.py
    n = min(args.n_cells, len(idx_all))
    idx = np.sort(rng.choice(idx_all, size=n, replace=False))

    obs = cor.obs.iloc[idx][[m.ROI_KEY, m.PATIENT_KEY, m.BATCH_KEY, m.LABEL_KEY, "Response"]]
    out = obs.reset_index(drop=True).copy()
    for name, adata in [("uncorrected", unc), ("corrected", cor)]:
        sub = adata[idx].copy()
        sub.X = sub.layers["scaled"]
        n_pcs = min(m.N_PCS, sub.n_vars - 1)
        sc.pp.pca(sub, n_comps=n_pcs, svd_solver="arpack", random_state=m.SEED)
        sc.pp.neighbors(sub, n_neighbors=m.N_NEIGHBORS, use_rep="X_pca", random_state=m.SEED)
        sc.tl.umap(sub, random_state=m.SEED)
        out[f"{name}_umap1"] = sub.obsm["X_umap"][:, 0]
        out[f"{name}_umap2"] = sub.obsm["X_umap"][:, 1]
        m.log(f"{name}: UMAP done", t0)

    print(f"cohort {args.cohort}: {keep.sum():,} cells, "
          f"{cor.obs.loc[keep, m.ROI_KEY].nunique()} ROIs, "
          f"{cor.obs.loc[keep, m.PATIENT_KEY].nunique()} patients; embedded {n:,}")
    return out


# Fig. 2B shows the batch row; Fig. S2-1A the patient and cell type rows.
FIGURES = {"2B": ("batch",), "S2-1A": ("patient", "celltype")}


def plot(df: pd.DataFrame, stem: Path, rows=("batch", "patient", "celltype"), dpi=600) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rng = np.random.default_rng(m.SEED)
    df = df.iloc[rng.permutation(len(df))]  # no batch drawn on top of another
    df = df.assign(**{m.LABEL_KEY: df[m.LABEL_KEY].astype(str).replace(LABEL_NAMES)})

    batches = sorted(df[m.BATCH_KEY].unique())
    patients = sorted(df[m.PATIENT_KEY].unique())
    labels = sorted(df[m.LABEL_KEY].unique())
    colours = {
        "batch": (m.BATCH_KEY, dict(zip(batches, plt.get_cmap("tab10").colors))),
        "patient": (m.PATIENT_KEY, dict(zip(patients, plt.get_cmap("nipy_spectral")(
            np.linspace(0, 1, len(patients)))))),
        "celltype": (m.LABEL_KEY, dict(zip(labels, list(plt.get_cmap("tab20").colors)
                                           + list(plt.get_cmap("tab20b").colors)))),
    }

    fig, axes = plt.subplots(len(rows), 2, figsize=(9, 4.3 * len(rows)), squeeze=False)
    for i, row in enumerate(rows):
        key, cmap = colours[row]
        c = df[key].map(cmap).tolist()
        for j, name in enumerate(["uncorrected", "corrected"]):
            ax = axes[i, j]
            ax.scatter(df[f"{name}_umap1"], df[f"{name}_umap2"], s=POINT_SIZE, c=c,
                       linewidths=0, rasterized=True)
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
            if i == 0:
                ax.set_title("Denoised" if name == "uncorrected" else "Denoised + CLAHE")
        ax = axes[i, 1]
        if row == "patient":
            ax.text(1.03, 0.5, f"Patient\n(n = {len(patients)})", transform=ax.transAxes,
                    va="center")
        else:
            title, small = ("Staining batch", False) if row == "batch" else ("Cell type", True)
            ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", color=col, label=str(k))
                               for k, col in cmap.items()],
                      title=title, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5),
                      fontsize=7 if small else None, markerscale=1.0 if small else 1.2)
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", type=Path, default=IN_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--cohort", choices=["pre", "revision", "all"], default="revision")
    ap.add_argument("--n-cells", type=int, default=m.N_GRAPH_CELLS)
    ap.add_argument("--replot-from", type=Path, default=None, metavar="PARQUET")
    ap.add_argument("--dpi", type=int, default=300,
                    help="for the 2B and S2-1A figures (300 keeps them under the "
                         "Google Slides 25-megapixel limit)")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.replot_from:
        df = pd.read_parquet(args.replot_from)
        tag = args.replot_from.stem.removeprefix("umap_")
    else:
        df = compute(args)
        tag = args.cohort
        df.to_parquet(args.out_dir / f"umap_{tag}.parquet", index=False)
    plot(df, args.out_dir / f"fig_umap_{tag}")
    for fig_name, rows in FIGURES.items():
        plot(df, args.out_dir / f"fig_umap_{tag}_{fig_name}", rows=rows, dpi=args.dpi)
    print(f"written {args.out_dir}/fig_umap_{tag}[_2B|_S2-1A].png/.pdf")


if __name__ == "__main__":
    main()
