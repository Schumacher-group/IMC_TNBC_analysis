#!/usr/bin/env python
"""v5 (23 Dec 2026): as v4 with "published labels" worded "original labels" in the panel C legend.
fig_s3x.py stays unedited: its legend labels and output path are changed from here, so
output/fig_s3x.* is no longer touched. Values unchanged. Needs data/cells.parquet, the CSVs in output/
and output/ne_regen/neighbours_matrix_{orig,rmS}_2026-12-18.pkl.

v4 (22 Dec 2026): as fig_s4_3_v3.py but panel C also drops the "NK/CD8 near B7H4+ vs
B7H4- tumour (NR vs R)" row, now reported in Fig. S4-4.

v3 (21 Dec 2026): as fig_s4_3_v2.py (fig_s4-3_2026-12-20b) but panel C drops the cross-PCF row,
which is cut from the paper. Earlier docstring follows.

v2: same as fig_s4_3.py with less vertical whitespace between panel rows (figure height
8.6 -> H_NEW in, gridspec hspace 0.55 -> HSPACE_NEW), set by wrapping plt.figure and
Figure.add_gridspec around fig_s3x.main; fig_s3x.py unedited.

Fig. S4-3 (formerly Fig. S3-X, output/ne_regen/fig_s3x_2026-12-18.*), updated 20 Dec 2026.

Panels A, B and D unchanged (fig_s3x.main, unedited). Panel C: the NE rows are now the six
Fig. 4A pairs (fig4a_six_pairs.PAIRS, M2 pairs dropped) plus B7H4 Cancer cell : Cancer cell,
each from the regenerated matrices (published labels; flagged cells removed), using
ne_regen.per_patient / test_rvsnr as for fig_s3x_2026-12-18. No "(prespecified)" labels,
no Macrophage M2 or Macrophage + HLA rows. Other rows as in fig_s3x.
Writes output/ne_regen/fig_s4-3_2026-12-23.{png,pdf} and _ne_rows.csv. Changes no existing file."""
import pickle

import pandas as pd

import fig_s3x as fx
import ne_regen as nr
from fig4a_six_pairs import PAIRS

STEM = "fig_s4-3_2026-12-23"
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
            if "cross-PCF" not in name and not name.startswith("NK/CD8 near B7H4"):
                out.append((name, d))
            if "cross-PCF" in name:
                for k in keys:
                    suffix = "\n(Fig. 4A)" if k in keys[:6] else ""
                    out.append((f"NE {k}{suffix}", new[new.pair == k]))
        assert not any("cross-PCF" in n for n, _ in out)
        assert not any(n.startswith("NK/CD8 near B7H4") for n, _ in out)
        assert len(out) == 9, [n for n, _ in out]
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
    _line, _save = fx.Line2D, Figure.savefig
    WORDING = {"Published labels": "Original labels", "(published labels)": "(original labels)"}
    replaced = []

    def line2d(*a, **k):
        for old, new_text in WORDING.items():
            if old in str(k.get("label", "")):
                k["label"] = k["label"].replace(old, new_text)
                replaced.append(old)
        return _line(*a, **k)

    def savefig(self, path, *a, **k):   # fig_s3x.main names its output fig_s3x.{pdf,png}
        ext = str(path).rsplit(".", 1)[1]
        out = nr.OUTD / f"{STEM}.{ext}"
        assert not out.exists(), out
        return _save(self, out, *a, **k)

    fx.Line2D = line2d
    Figure.savefig = savefig
    fx.main()
    assert sorted(replaced) == sorted(WORDING), replaced
    with pd.option_context("display.width", 200):
        print(new.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
