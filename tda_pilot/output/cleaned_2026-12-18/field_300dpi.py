#!/usr/bin/env python
"""Cleaned-label (lab_rmS, B=99) Fig. 4B field panel at 300 dpi PNG + PDF.
Calls fig_b7h4_main.field_panel() unchanged; only its save call is redirected."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure

HERE = Path(__file__).resolve().parent
TDA = HERE.parents[1]
sys.path.insert(0, str(TDA))
sys.path.insert(0, str(TDA / "output" / "label_sensitivity_2026-12-17"))
import analyse as A  # noqa: E402
import day2_b7h4_roi_level as roi  # noqa: E402
import fig_b7h4_main as fbm  # noqa: E402

STEM = HERE / "fig_b7h4_field_cleaned_rmS_2026-12-18_300dpi"
d = A.scores("rmS_B99", A.base_table())
roi.load = lambda: d
fbm.OUT = HERE
_orig = Figure.savefig


def _save(self, fname, *a, **k):
    k.pop("dpi", None)
    _orig(self, STEM.with_suffix(".png"), dpi=300, **k)
    _orig(self, STEM.with_suffix(".pdf"), **k)


Figure.savefig = _save
fbm.field_panel()
