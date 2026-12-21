#!/usr/bin/env python
"""v2: same as fig_s4_3.py with less vertical whitespace between panel rows (figure height
8.6 -> H_NEW in, gridspec hspace 0.55 -> HSPACE_NEW), set by wrapping plt.figure and
Figure.add_gridspec around fig_s3x.main; fig_s3x.py unedited.

Fig. S4-3 (formerly Fig. S3-X, output/ne_regen/fig_s3x_2026-12-18.*), updated 20 Dec 2026.

Panels A, B and D unchanged (fig_s3x.main, unedited). Panel C: the NE rows are now the six
Fig. 4A pairs (fig4a_six_pairs.PAIRS, M2 pairs dropped) plus B7H4 Cancer cell : Cancer cell,
each from the regenerated matrices (published labels; flagged cells removed), using
ne_regen.per_patient / test_rvsnr as for fig_s3x_2026-12-18. No "(prespecified)" labels,
no Macrophage M2 or Macrophage + HLA rows. Other rows as in fig_s3x.
Writes output/ne_regen/fig_s4-3_2026-12-20.{png,pdf} and _ne_rows.csv. Changes no existing file."""
import pickle
import shutil

import pandas as pd

import fig_s3x as fx
import ne_regen as nr
from fig4a_six_pairs import PAIRS

STEM = "fig_s4-3_2026-12-20b"
H_OLD, H_NEW = 8.6, 7.7
HSPACE_NEW = 0.36
EXTRA = {"B7H4-Cancer": ("B7H4 Cancer cell", "Cancer cell")}


def ne_rows():
    pre = nr.c.pre_cohort("primary")
    order = ["Cancer cell Prol : CD8 T cell", "Memory CD4 T cell : CD8 T cell", "CD8 T cell : Cancer cell",
             "Macrophage M1 : CD8 T cell", "Fibroblast : CD8 T cell", "NK/CD8 : Cancer cell"]
    pairs = {f"{a} : {b}": (a, b) for a, b in PAIRS.values()}
    assert sorted(pairs) == sorted(order), sorted(pairs)
    pairs = {k: pairs[k] for k in order}
    pairs.update({f"{a} : {b}": (a, b) for a, b in EXTRA.values()})
    rows = []
    for scen in ("orig", "rmS"):
        ne = pickle.load(open(nr.pkl_path(scen), "rb"))
        for key, (a, b) in pairs.items():
            r = nr.test_rvsnr(nr.per_patient(ne, pre, a, b, ("patient_id", "response")))
            rows.append(dict(scenario=scen, pair=key, cliffs_delta=r["delta"], ci_low=r["lo"],
                             ci_high=r["hi"], p=r["p"], n_nr=r["n_a"], n_r=r["n_b"]))
    return pd.DataFrame(rows), list(pairs)


def main():
    new, keys = ne_rows()
    new.to_csv(nr.OUTD / f"{STEM}_ne_rows.csv", index=False)
    orig_rows = fx.forest_rows

    def forest_rows():
        spec = orig_rows()
        out = []
        for name, d in spec:
            if name.startswith("NE"):
                continue
            out.append((name, d))
            if "cross-PCF" in name:
                for k in keys:
                    suffix = "\n(Fig. 4A)" if k in keys[:6] else ""
                    out.append((f"NE {k}{suffix}", new[new.pair == k]))
        assert not any("Macrophage + HLA" in n or "M2" in n or "prespecified" in n for n, _ in out)
        return out

    fx.forest_rows = forest_rows
    import matplotlib.pyplot as plt
    from matplotlib.figure import Figure
    _fig, _gs = plt.figure, Figure.add_gridspec

    def figure(*a, **k):
        if k.get("figsize") == (7.5, H_OLD):
            k["figsize"] = (7.5, H_NEW)
        return _fig(*a, **k)

    def add_gridspec(self, *a, **k):
        if k.get("hspace") == 0.55:
            k["hspace"] = HSPACE_NEW
        return _gs(self, *a, **k)

    fx.plt.figure = figure
    Figure.add_gridspec = add_gridspec
    keep = {ext: nr.OUTD / f"_fig_s3x_current.{ext}" for ext in ("png", "pdf")}
    for ext, tmp in keep.items():   # fig_s3x.main writes output/fig_s3x.*: protect the current files
        shutil.copy2(nr.c.OUT / f"fig_s3x.{ext}", tmp)
    try:
        fx.main()
        for ext in keep:
            (nr.c.OUT / f"fig_s3x.{ext}").replace(nr.OUTD / f"{STEM}.{ext}")
    finally:
        for ext, tmp in keep.items():
            tmp.replace(nr.c.OUT / f"fig_s3x.{ext}")
    with pd.option_context("display.width", 200):
        print(new.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
