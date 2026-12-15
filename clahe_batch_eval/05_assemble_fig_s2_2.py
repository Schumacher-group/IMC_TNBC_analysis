#!/usr/bin/env python
"""Assemble supplementary Fig. S2-2 from the stage 3 and stage 4 panels.

    python 05_assemble_fig_s2_2.py

Layout:
    A  metric panel, balanced batches (stage 3, final; not regenerated here)
    B  marker distributions by staining batch (stage 4)
    C  example regions with cell type maps (stage 4)

The three panels are stacked vertically at a common width (all three are
landscape), then scaled to the printed width. Writes Fig_S2-2.png (300 dpi) and Fig_S2-2.pdf to ./fig_s2_2/,
and copies the three source panels alongside so the figure can be rebuilt or
re-laid out by hand.

Panel A's own suptitle ("CLAHE batch correction: balanced_batches") is a
working label from 03_metrics.py; it is cropped off here because the figure
legend in the paper carries the title. Nothing else is altered.
"""

import argparse
import shutil
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
PANEL_A = HERE / "stage3_output" / "metric_panel_balanced_batches.png"
PANEL_B = HERE / "stage4_output" / "marker_distributions_pre.png"
PANEL_C = HERE / "stage4_output" / "example_regions_pre.png"
OUT_DIR = HERE / "fig_s2_2"

DPI = 300
FINAL_WIDTH_IN = 7.5           # printed width; the assembled figure is scaled to this
PANEL_A_TITLE_CROP = 0.065     # fraction of panel A's height holding its suptitle
GUTTER_PX = 60                 # space between panels, at source resolution
LETTER_BAND_PX = 110           # room above each panel for its letter
LETTER_SIZE_PX = 110


def bold_font(size):
    """DejaVu Sans Bold from matplotlib, so the letters match the panel text."""
    import matplotlib
    path = Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans-Bold.ttf"
    return ImageFont.truetype(str(path), size)


def flatten(img):
    """RGBA or palette PNG -> RGB on white."""
    if img.mode == "RGB":
        return img
    bg = Image.new("RGB", img.size, "white")
    rgba = img.convert("RGBA")
    bg.paste(rgba, mask=rgba.split()[-1])
    return bg


def scale_to_height(img, h):
    return img.resize((round(img.width * h / img.height), h), Image.LANCZOS)


def scale_to_width(img, w):
    return img.resize((w, round(img.height * w / img.width)), Image.LANCZOS)


def assemble(a, b, c):
    """Stack A, B and C vertically at a common width, each with its letter."""
    a = a.crop((0, round(a.height * PANEL_A_TITLE_CROP), a.width, a.height))
    w = max(p.width for p in (a, b, c))
    panels = [scale_to_width(p, w) for p in (a, b, c)]

    W = w + 2 * GUTTER_PX
    H = sum(LETTER_BAND_PX + p.height + GUTTER_PX for p in panels)
    fig = Image.new("RGB", (W, H), "white")
    draw = ImageDraw.Draw(fig)
    font = bold_font(LETTER_SIZE_PX)

    y = 0
    for letter, p in zip("ABC", panels):
        draw.text((GUTTER_PX // 2, y), letter, font=font, fill="black")
        y += LETTER_BAND_PX
        fig.paste(p, (GUTTER_PX, y))
        y += p.height + GUTTER_PX
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel-a", type=Path, default=PANEL_A)
    ap.add_argument("--panel-b", type=Path, default=PANEL_B)
    ap.add_argument("--panel-c", type=Path, default=PANEL_C)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--width-in", type=float, default=FINAL_WIDTH_IN,
                    help="Printed width of the assembled figure, inches")
    args = ap.parse_args()

    panels = [args.panel_a, args.panel_b, args.panel_c]
    missing = [str(p) for p in panels if not p.exists()]
    if missing:
        print(f"missing panel(s): {missing}", file=sys.stderr)
        return 1

    a, b, c = (flatten(Image.open(p)) for p in panels)
    fig = assemble(a, b, c)

    # Resample to the printed width at 300 dpi; never upsample.
    target_w = round(args.width_in * DPI)
    if fig.width > target_w:
        fig = scale_to_width(fig, target_w)

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fig.save(out / "Fig_S2-2.png", dpi=(DPI, DPI))
    fig.save(out / "Fig_S2-2.pdf", resolution=DPI)
    for letter, p in zip("ABC", panels):
        shutil.copy2(p, out / f"Fig_S2-2{letter}_{p.name}")

    print(f"wrote {out / 'Fig_S2-2.png'} ({fig.width} x {fig.height} px, "
          f"{fig.width / DPI:.2f} x {fig.height / DPI:.2f} in at {DPI} dpi)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
