#!/usr/bin/env python
"""Image panels of Fig. 2A, 2C and 6A.

    2A  one channel of one ROI: raw, after IMC-Denoise, after CLAHE
    2C  segmentation input (DNA blue; E-Cadherin + Beta-Catenin + Pan-keratin
        green) without and with nuclear and whole-cell boundaries, zoomed region
    6A  collagen channel, Otsu threshold, Canny edges

Replaces explorative_analysis/image_contrast_enhancement.ipynb (2A),
segmentation_QC/visualise_segmentation.ipynb (2C) and the collagen notebooks
(results_analysis/collagen/, 6A). Defaults reproduce the ROIs and settings found
there: 2A Leap066_14, CD4; 2C Leap042_6, x 400-600, y 150-350 (pixels = um);
6A uses the collagen feature pipeline of collagen_changes.ipynb (CLAHE image,
Otsu foreground threshold, Canny with sigma 3 on the thresholded image). 6A uses
Leap001_8, identified by matching the published Otsu panel against every ROI
(correlation 0.94; next best 0.29).

Images are the sept2024 release used for the cell table:
  raw        <data>/split_channels_nohpf/<roi>/<channel>.tiff
  denoised   <data>/Img_Denoised/sept2024_release/non_processed/<roi>/<channel>.tiff
  CLAHE      <data>/Img_Denoised/sept2024_release/processed/<roi>/<channel>.tiff
  segmentation input and masks
             <data>/segmentation/sept2024_release/deepcell_input/<roi>.tiff
             <data>/segmentation/sept2024_release/deepcell_output/<roi>_{nuclear,whole_cell}.tiff
The image data live on the workstation (default --data /mnt/data/Delta_Tissue/IMC).
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from skimage.feature import canny
from skimage.filters import threshold_otsu
from skimage.io import imread
from skimage.segmentation import find_boundaries

import revision_cohort as rc


def norm(x, hi=99.5):
    x = x.astype(float)
    return np.clip(x / max(np.percentile(x, hi), 1e-9), 0, 1)


def scalebar(ax, length_px, label, img_w, img_h, colour="white"):
    x0 = img_w - length_px - 0.05 * img_w
    y0 = img_h - 0.06 * img_h
    ax.plot([x0, x0 + length_px], [y0, y0], c=colour, lw=3, solid_capstyle="butt")
    ax.text(x0 + length_px / 2, y0 - 0.02 * img_h, label, c=colour, ha="center", va="bottom",
            fontsize=8)


def fig2a(data: Path, roi: str, channel: str) -> None:
    raw = imread(data / "split_channels_nohpf" / roi / f"{channel}.tiff")
    den = imread(data / "Img_Denoised" / "sept2024_release" / "non_processed" / roi / f"{channel}.tiff")
    cla = imread(data / "Img_Denoised" / "sept2024_release" / "processed" / roi / f"{channel}.tiff")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3))
    for ax, img, title in zip(axes, [np.log1p(raw), np.log1p(den), cla],
                              ["Raw image", "IMC Denoise", "IMC Denoise + CLAHE"]):
        ax.imshow(img, cmap="viridis", interpolation="nearest")
        ax.set_title(title)
        ax.axis("off")
    axes[0].set_title(f"Raw image\n{channel}, {roi}")
    scalebar(axes[-1], 200, "200 µm", cla.shape[1], cla.shape[0])
    fig.tight_layout()
    rc.save(fig, "fig2A_denoise_clahe")
    plt.close(fig)


def fig2c(data: Path, roi: str, box) -> None:
    seg = data / "segmentation" / "sept2024_release"
    inp = imread(seg / "deepcell_input" / f"{roi}.tiff")   # H x W x 2: DNA, membrane
    nuc = imread(seg / "deepcell_output" / f"{roi}_nuclear.tiff")
    cell = imread(seg / "deepcell_output" / f"{roi}_whole_cell.tiff")
    x0, x1, y0, y1 = box
    rgb = np.zeros(inp.shape[:2] + (3,))
    rgb[..., 1] = norm(inp[..., 1])
    rgb[..., 2] = norm(inp[..., 0])
    crop = rgb[y0:y1, x0:x1]
    over = crop.copy()
    b = find_boundaries(cell[y0:y1, x0:x1], mode="inner") | \
        find_boundaries(nuc[y0:y1, x0:x1], mode="inner")
    over[b] = 0
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    axes[0].imshow(rgb, interpolation="nearest")
    axes[0].add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="white", lw=1.5))
    axes[0].set_title(f"{roi}")
    scalebar(axes[0], 200, "200 µm", rgb.shape[1], rgb.shape[0])
    axes[1].imshow(crop, interpolation="nearest")
    axes[1].set_title("Raw image")
    axes[2].imshow(over, interpolation="nearest")
    axes[2].set_title("Segmentation")
    for ax in axes[1:]:
        scalebar(ax, 25, "25 µm", x1 - x0, y1 - y0)
    for ax in axes:
        ax.axis("off")
    fig.tight_layout()
    rc.save(fig, "fig2C_segmentation")
    plt.close(fig)


def fig6a(data: Path, roi: str) -> None:
    img = imread(data / "Img_Denoised" / "sept2024_release" / "processed" / roi / "Collage-Type_I.tiff")
    fg = img > threshold_otsu(img)
    edges = canny(fg, sigma=3)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3))
    for ax, im, title in zip(axes, [img, fg, edges],
                             ["Collagen channel", "Otsu threshold", "Edge detection"]):
        ax.imshow(im, cmap="viridis", interpolation="nearest")
        ax.set_title(title)
        ax.set_xlabel("x [µm]")
        ax.set_ylabel("y [µm]")
    axes[0].set_title(f"Collagen channel ({roi})")
    fig.tight_layout()
    rc.save(fig, "fig6A_collagen_segmentation")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=Path("/mnt/data/Delta_Tissue/IMC"))
    ap.add_argument("--only", nargs="*", default=["2A", "2C", "6A"])
    ap.add_argument("--roi-2a", default="Leap066_14")
    ap.add_argument("--channel-2a", default="CD4")
    ap.add_argument("--roi-2c", default="Leap042_6")
    ap.add_argument("--box-2c", type=int, nargs=4, default=[400, 600, 150, 350],
                    metavar=("X0", "X1", "Y0", "Y1"))
    ap.add_argument("--roi-6a", default="Leap001_8")
    a = ap.parse_args()
    if "2A" in a.only:
        fig2a(a.data, a.roi_2a, a.channel_2a)
    if "2C" in a.only:
        fig2c(a.data, a.roi_2c, a.box_2c)
    if "6A" in a.only:
        fig6a(a.data, a.roi_6a)
    print(f"written to {rc.OUT}")


if __name__ == "__main__":
    main()
