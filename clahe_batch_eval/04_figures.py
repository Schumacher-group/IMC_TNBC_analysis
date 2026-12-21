#!/usr/bin/env python
"""Stage 4: marker intensity distributions and example regions.

Two deliverables, both requested by Reviewer 2:

1. Per-batch marker intensity distributions before and after CLAHE, on a
   common axis, plus a between-batch dispersion summary for EVERY marker (not
   only the plotted ones) so the choice of markers to display cannot be
   accused of cherry-picking.

2. Example regions showing that cell type spatial structure survives
   correction: uncorrected composite, corrected composite, and the cell type
   map side by side, for ROIs drawn from different batches.

    python 04_figures.py                       # pre-treatment cohort
    python 04_figures.py --rois Leap001_8 ...  # pick the example ROIs by hand

On the example regions: because segmentation and cell type labels are SHARED
between the two tables by construction, the point these panels make is that
the corrected image preserves the tissue architecture visible in the
uncorrected one. They are not evidence that two independent annotations agree,
and the caption says so.
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

IN_DIR = Path(__file__).resolve().parent / "output"
OUT_DIR = Path(__file__).resolve().parent / "output"

IMG_ROOT = Path("/mnt/data/Delta_Tissue/IMC/Img_Denoised/sept2024_release")
PROCESSED_DIR = IMG_ROOT / "processed"
NON_PROCESSED_DIR = IMG_ROOT / "non_processed"
MASK_DIR = Path("/mnt/data/Delta_Tissue/IMC/segmentation/sept2024_release/deepcell_output")
MASK_SUFFIX = "_whole_cell.tiff"

BATCH_KEY = "Stain_Batch"
LABEL_KEY = "Pixie"
ROI_KEY = "acquisition_ID"

# Chosen to span marker classes: a tumour lineage marker, a structural marker,
# a functional marker, and two immune lineage markers used for cell type
# annotation (Fig. 3A). PD-L2 was shown in an earlier version but is excluded
# by channel QC, so it was replaced by CD8a and CD68. The dispersion table
# covers all 37 regardless, so these are for display only and the full ranking
# is auditable.
DISPLAY_MARKERS = ["Pan-keratin", "Collage-Type_I", "Ki-67", "CD8a", "CD68"]

# Display names for marker channels whose var name is not reader-friendly.
MARKER_DISPLAY_NAMES = {"Collage-Type_I": "Collagen Type I"}

# Example ROIs, one per batch 1-4, used whenever all of them are present in the
# cohort and --rois is not given. Three come from the original seeded pick. The
# batch 3 pick (Leap034_1) was replaced by Leap024_7: Leap034_1 is sparse,
# stroma-dominated and about 60% CD8 T cells, so its cell type map showed little
# architecture. Leap024_7 has the highest cell density in batch 3, 35% tumour
# cells and clear tumour/stroma structure.
EXAMPLE_ROIS = ["Leap013_3", "Leap023_5", "Leap024_7", "Leap043_6"]

# Cell type names as shown in the manuscript (Fig. 3B). Display only: the
# underlying Pixie labels are not changed. "B cell" (without HLA) was folded
# into the Unassigned cluster in the final annotation.
CELLTYPE_DISPLAY_NAMES = {
    "B cell": "Unassigned",
    "Macrophage": "M1 Macrophage",
    "Macrophage M2": "M2 Macrophage",
    "Monocyte": "NonCl Monocyte",
    "NK/CD8": "NK/CD8 cell",
    "Antigen presenting cell": "Antigen-presenting cell",
    "Cancer cell Prol": "Cancer cell proliferative",
    "B7H4 Cancer cell Prol": "B7H4 Cancer cell prol.",
}

# Colours sampled from the Fig. 3C legend of the manuscript, keyed by display
# name and listed in Fig. 3B order (lymphoid, tumour, myeloid, stromal). The two
# proliferative cancer subsets do not appear in Fig. 3C; they get darker shades
# of their parent cluster's colour.
CELLTYPE_COLOURS = {
    "B cell + HLA": "#f4892b",
    "CD8 T cell": "#bf7bac",
    "Memory CD4 T cell": "#a5766c",
    "Memory CD8 T cell": "#ae8fca",
    "NK/CD8 cell": "#f06e6e",
    "Regulatory T cell": "#d18ca8",
    "Cancer cell": "#1d72ab",
    "Cancer cell proliferative": "#0b3a5c",
    "B7H4 Cancer cell": "#a2c0e4",
    "B7H4 Cancer cell prol.": "#5f88bd",
    "Cl Monocyte": "#939393",
    "NonCl Monocyte": "#d1a4b8",
    "Int Monocyte": "#c1c334",
    "M1 Macrophage": "#c1d796",
    "M2 Macrophage": "#24c1d2",
    "Macrophage + HLA": "#a1dbdc",
    "Neutrophil": "#e98ec7",
    "Antigen-presenting cell": "#c26347",
    "Endothelial cell": "#ffb065",
    "Fibroblast": "#7ace70",
    "Unassigned": "#fffc01",
}

# Cell type map: each pixel within this many pixels of a cell centroid takes
# the label of the nearest centroid, giving a filled map comparable to Fig. 3C
# without needing the segmentation masks.
LABEL_MAP_RADIUS_PX = 6

# RGB composite for the example regions.
COMPOSITE_CHANNELS = {"r": "Pan-keratin", "g": "Alpha-SMA", "b": "DNA1"}

N_EXAMPLE_ROIS = 4
COMPOSITE_PERCENTILE = 99.0   # display stretch only, applied identically to both
SEED = 0


def log(msg, t0):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# marker distributions
# --------------------------------------------------------------------------

def dispersion_table(cor, unc, batches, markers):
    """Between-batch dispersion per marker, before and after correction.

    Two summaries, because they answer slightly different questions:

    sd_of_batch_medians  -- how far apart the batches' typical intensities sit.
        Simple and directly interpretable, but blind to shape differences.
    mean_pairwise_emd    -- mean Earth Mover's distance between every pair of
        batch distributions. Catches differences in spread and shape that
        matching medians would hide.

    Lower is better for both. Reported for every marker so the display
    selection cannot bias the conclusion.
    """
    from scipy.stats import wasserstein_distance

    uniq = np.unique(batches)
    rows = []
    for j, marker in enumerate(markers):
        row = {"marker": marker}
        for name, X in [("uncorrected", unc), ("corrected", cor)]:
            per_batch = [X[batches == b, j] for b in uniq]
            medians = [np.median(v) for v in per_batch if len(v)]
            row[f"sd_of_batch_medians_{name}"] = float(np.std(medians))
            emds = [wasserstein_distance(per_batch[a], per_batch[b])
                    for a in range(len(uniq)) for b in range(a + 1, len(uniq))
                    if len(per_batch[a]) and len(per_batch[b])]
            row[f"mean_pairwise_emd_{name}"] = float(np.mean(emds)) if emds else np.nan
        row["sd_reduction"] = (row["sd_of_batch_medians_uncorrected"]
                               - row["sd_of_batch_medians_corrected"])
        row["emd_reduction"] = (row["mean_pairwise_emd_uncorrected"]
                                - row["mean_pairwise_emd_corrected"])
        rows.append(row)
    return pd.DataFrame(rows).sort_values("emd_reduction", ascending=False)


def plot_distributions(cor, unc, batches, markers, display, out_path):
    """Per-batch densities, uncorrected row above corrected row, one column per
    marker. Landscape so it stacks at page width with the other panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde

    uniq = np.unique(batches)
    colours = plt.cm.viridis(np.linspace(0, 0.9, len(uniq)))
    present = [m for m in display if m in markers]
    rows = [("uncorrected\n(denoised only)", unc), ("corrected\n(CLAHE)", cor)]
    fig, axes = plt.subplots(2, len(present), figsize=(10, 4.2), squeeze=False)

    for k, marker in enumerate(present):
        j = markers.index(marker)
        # One x-range per marker, shared by both rows, so the eye compares
        # spread rather than axis scaling.
        both = np.concatenate([unc[:, j], cor[:, j]])
        lo, hi = np.percentile(both, [0.5, 99.5])
        grid = np.linspace(lo, hi, 200)

        for r, (name, X) in enumerate(rows):
            ax = axes[r][k]
            for c, b in zip(colours, uniq):
                v = X[batches == b, j]
                if len(v) < 10 or np.allclose(v, v[0]):
                    continue
                ax.plot(grid, gaussian_kde(v)(grid), color=c, lw=1.3,
                        label=f"batch {b}" if r == 0 and k == 0 else None)
            ax.set_xlim(lo, hi)
            ax.set_yticks([])
            ax.tick_params(labelsize=9)
            ax.spines[["top", "right", "left"]].set_visible(False)
            if r == 0:
                ax.set_title(MARKER_DISPLAY_NAMES.get(marker, marker),
                             fontweight="bold", fontsize=11)
            else:
                ax.set_xlabel("intensity", fontsize=9)
            if k == 0:
                ax.set_ylabel(name, fontweight="bold", fontsize=10)
        # Common y-range for the pair, set after both are drawn so neither
        # row's peaks are clipped.
        top = max(axes[0][k].get_ylim()[1], axes[1][k].get_ylim()[1])
        for ax in axes[:, k]:
            ax.set_ylim(0, top)

    # No suptitle: the figure legend in the paper carries it.
    handles, labels = axes[0][0].get_legend_handles_labels()
    if labels:
        fig.legend(handles, labels, loc="lower center", ncol=len(labels),
                   fontsize=9, frameon=False, bbox_to_anchor=(0.5, 0.0),
                   handlelength=1.5, columnspacing=1.5)
    fig.tight_layout(rect=[0, 0.07, 1, 1], h_pad=1.0, w_pad=0.8)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------------
# example regions
# --------------------------------------------------------------------------

def composite(fov, img_dir, tifffile, shape=None):
    """RGB composite from three channels, percentile-stretched per channel."""
    planes = []
    for key in ("r", "g", "b"):
        path = img_dir / fov / f"{COMPOSITE_CHANNELS[key]}.tiff"
        img = tifffile.imread(path).astype(np.float32)
        top = np.percentile(img, COMPOSITE_PERCENTILE)
        planes.append(np.clip(img / top, 0, 1) if top > 0 else np.zeros_like(img))
    return np.dstack(planes)


def display_celltype(label):
    """Manuscript (Fig. 3B) name for a Pixie label; unknown labels pass through."""
    return CELLTYPE_DISPLAY_NAMES.get(label, label)


def celltype_palette(display_types):
    """Fig. 3C colours where known, tab20 fallback for anything unexpected.

    Returned in Fig. 3B order, then any unexpected types alphabetically.
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgb

    known = [t for t in CELLTYPE_COLOURS if t in display_types]
    extra = sorted(t for t in display_types if t not in CELLTYPE_COLOURS)
    palette = {t: to_rgb(CELLTYPE_COLOURS[t]) for t in known}
    for i, t in enumerate(extra):
        palette[t] = plt.cm.tab20(i % 20)[:3]
    return palette


def label_raster(sub, shape, palette, radius=LABEL_MAP_RADIUS_PX):
    """RGB image of the cell type map on the ROI's pixel grid.

    Each pixel within `radius` of a centroid takes the nearest centroid's
    colour; everything else is white. Rendered as an image rather than a
    scatter so the cell types stay legible at print size.
    """
    from scipy.spatial import cKDTree

    h, w = shape
    rgb = np.ones((h, w, 3), dtype=np.float32)
    if len(sub) == 0:
        return rgb
    pts = np.column_stack([sub["centroid-0"].to_numpy(), sub["centroid-1"].to_numpy()])
    colours = np.array([palette[display_celltype(t)]
                        for t in sub[LABEL_KEY].astype(str)], dtype=np.float32)
    rr, cc = np.mgrid[0:h, 0:w]
    dist, idx = cKDTree(pts).query(np.column_stack([rr.ravel(), cc.ravel()]),
                                   distance_upper_bound=radius)
    hit = np.isfinite(dist)
    flat = rgb.reshape(-1, 3)
    flat[hit] = colours[idx[hit]]
    return rgb


def plot_examples(rois, obs, tifffile, out_path):
    """One column per ROI; rows are uncorrected, corrected, cell type map.
    Landscape so it stacks at page width with the other panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    shown = obs[obs[ROI_KEY].isin(rois)]
    display_types = {display_celltype(t) for t in shown[LABEL_KEY].astype(str).unique()}
    palette = celltype_palette(display_types)
    rows = ["uncorrected\n(denoised only)", "corrected\n(CLAHE)",
            "cell types\n(shared by both)"]

    # Explicit geometry rather than tight_layout: square image cells, narrow
    # gutters, and a fixed band at the bottom for the legend.
    n = len(rois)
    fig_w, left, right, gap = 10.0, 0.75, 0.05, 0.06      # inches
    cell = (fig_w - left - right - (n - 1) * gap) / n
    top_band = 0.45
    legend_cols = 5
    legend_band = 0.2 + 0.2 * int(np.ceil(len(display_types) / legend_cols))
    fig_h = top_band + 3 * cell + 2 * gap + legend_band
    fig, axes = plt.subplots(3, n, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=left / fig_w, right=1 - right / fig_w,
                        top=1 - top_band / fig_h, bottom=legend_band / fig_h,
                        wspace=gap / cell, hspace=gap / cell)

    for k, fov in enumerate(rois):
        sub = obs[obs[ROI_KEY] == fov]
        batch = sub[BATCH_KEY].iloc[0]

        shape = None
        for r, img_dir in enumerate([NON_PROCESSED_DIR, PROCESSED_DIR]):
            img = composite(fov, img_dir, tifffile)
            shape = img.shape[:2]
            axes[r][k].imshow(img, interpolation="nearest")
        axes[2][k].imshow(label_raster(sub, shape, palette), interpolation="nearest")
        # Title placed against the grid cell, not the image: an ROI that is
        # wider than tall is drawn shorter, and an axes title would drop with it.
        cell_box = axes[0][k].get_subplotspec().get_position(fig)
        fig.text((cell_box.x0 + cell_box.x1) / 2, cell_box.y1 + 0.004,
                 f"{fov}, batch {batch}", ha="center", va="bottom",
                 fontweight="bold", fontsize=10)

    for r, name in enumerate(rows):
        axes[r][0].set_ylabel(name, fontweight="bold", fontsize=10)
    for ax in axes.ravel():
        ax.set_xticks([]); ax.set_yticks([])

    # No suptitle: the figure legend in the paper explains that segmentation
    # and labels are shared by construction.
    handles = [Patch(facecolor=palette[t], edgecolor="0.6", linewidth=0.4, label=t)
               for t in palette]
    fig.legend(handles=handles, loc="lower center", ncol=legend_cols, fontsize=8.5,
               frameon=False, bbox_to_anchor=(0.5, 0.0), handlelength=1.2,
               columnspacing=1.0, labelspacing=0.3)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def pick_rois(obs, n, rng):
    """One ROI from each of n different batches, preferring cell-rich ROIs.

    Different batches matter here: the figure is meant to show that correction
    preserves architecture across the batch range, not in one favourable field.
    """
    # observed=True matters: with a categorical grouper pandas otherwise emits a
    # zero-count row for every batch x ROI combination, and nlargest then pads
    # the candidate pool with ROIs that belong to a different batch entirely --
    # which produced an example figure labelled with the wrong batch.
    counts = (obs.groupby([BATCH_KEY, ROI_KEY], observed=True)
              .size().rename("n").reset_index())
    counts = counts[counts["n"] > 0]

    chosen = []
    for batch in sorted(counts[BATCH_KEY].unique())[:n]:
        pool = counts[counts[BATCH_KEY] == batch].nlargest(10, "n")
        pick = pool.iloc[rng.integers(len(pool))]
        assert pick[BATCH_KEY] == batch, "ROI selected from the wrong batch"
        chosen.append(pick[ROI_KEY])
    return chosen


# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", type=Path, default=IN_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--cohort", choices=["pre", "revision", "all"], default="pre")
    ap.add_argument("--markers", nargs="*", default=DISPLAY_MARKERS)
    ap.add_argument("--rois", nargs="*", default=None,
                    help="Example ROIs; default picks one per batch")
    ap.add_argument("--n-rois", type=int, default=N_EXAMPLE_ROIS)
    ap.add_argument("--skip-examples", action="store_true",
                    help="Distributions only; no image access needed")
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()

    import anndata as ad
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "reconcile", Path(__file__).resolve().parent / "01_reconcile.py")
    reconcile = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reconcile)

    t0 = time.time()
    tag = args.tag or args.cohort
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    rep = reconcile.Report()
    rep(f"# CLAHE batch-correction evaluation -- stage 4 figures ({tag})\n")

    cor = ad.read_h5ad(args.in_dir / "adata_corrected.h5ad")
    unc = ad.read_h5ad(args.in_dir / "adata_uncorrected.h5ad")

    keep = np.ones(cor.n_obs, dtype=bool)
    if args.cohort in ("pre", "revision"):
        keep &= cor.obs["in_revision_cohort"].to_numpy()
    if args.cohort == "pre":
        keep &= cor.obs["is_pre_treatment"].to_numpy()

    obs = cor.obs[keep].copy()
    obs["centroid-0"] = cor.obsm["spatial"][keep, 0]
    obs["centroid-1"] = cor.obsm["spatial"][keep, 1]
    markers = list(cor.var_names)
    batches = obs[BATCH_KEY].to_numpy()

    # Distributions use the transformed values -- the same ones the stage 3
    # metrics saw -- so the figure and the numbers describe the same data.
    Xc, Xu = cor.X[keep], unc.X[keep]

    rep.h("Cohort")
    rep(f"- `{args.cohort}`: {int(keep.sum()):,} cells, "
        f"{obs[ROI_KEY].nunique()} ROIs, {len(np.unique(batches))} batches")
    rep("- distributions are of the transformed intensities (log1p, per-channel "
        "0.95-quantile cap), identical to what stage 3 measured")

    rep.h("Between-batch dispersion, all markers")
    disp = dispersion_table(Xc, Xu, batches, markers)
    disp.to_csv(out_dir / f"marker_dispersion_{tag}.csv", index=False)
    log("dispersion table done", t0)

    improved_emd = int((disp["emd_reduction"] > 0).sum())
    improved_sd = int((disp["sd_reduction"] > 0).sum())
    rep(f"- markers whose between-batch EMD FELL after CLAHE: "
        f"{improved_emd} of {len(disp)}")
    rep(f"- markers whose SD of per-batch medians fell: {improved_sd} of {len(disp)}")
    rep("\nLower dispersion is better. Computed for every marker, so the choice of "
        "which to plot cannot bias the conclusion.\n")
    rep("Five most improved:\n")
    rep.table(disp.head(5).round(4))
    rep("\nFive least improved (negative = CLAHE made between-batch agreement worse):\n")
    rep.table(disp.tail(5).round(4))
    if improved_emd < len(disp):
        rep(f"\n**{len(disp) - improved_emd} marker(s) got worse, not better.** "
            "Listed above; this belongs in the rebuttal rather than being dropped.")

    plot_distributions(Xc, Xu, batches, markers, args.markers,
                       out_dir / f"marker_distributions_{tag}.png")
    rep(f"\nPlotted: {[m for m in args.markers if m in markers]}")
    absent = [m for m in args.markers if m not in markers]
    if absent:
        rep.fail(f"Display markers not in the table: {absent}")
    log("distribution figure done", t0)

    if not args.skip_examples:
        import tifffile

        present = set(obs[ROI_KEY].astype(str).unique())
        if args.rois:
            rois = args.rois
        elif (args.n_rois == len(EXAMPLE_ROIS)
              and all(r in present for r in EXAMPLE_ROIS)):
            rois = list(EXAMPLE_ROIS)
        else:
            rois = pick_rois(obs, args.n_rois, rng)
        rep.h("Example regions")
        for fov in rois:
            sub = obs[obs[ROI_KEY] == fov]
            rep(f"- `{fov}` -- batch {sub[BATCH_KEY].iloc[0]}, {len(sub):,} cells")
        missing = [f for f in rois if not (NON_PROCESSED_DIR / f).exists()]
        if missing:
            rep.fail(f"ROIs with no image directory: {missing}")
        else:
            plot_examples(rois, obs, tifffile,
                          out_dir / f"example_regions_{tag}.png")
            rep(f"\nComposite channels: R={COMPOSITE_CHANNELS['r']}, "
                f"G={COMPOSITE_CHANNELS['g']}, B={COMPOSITE_CHANNELS['b']}, each "
                f"stretched to its {COMPOSITE_PERCENTILE}th percentile. The stretch "
                f"is a display choice applied identically to both columns; it does "
                f"not equalise them, since CLAHE is local and a percentile stretch "
                f"is global.")
            log("example figure done", t0)

    rep.write(out_dir / f"figures_report_{tag}.md")
    return 1 if rep.failures else 0


if __name__ == "__main__":
    sys.exit(main())
