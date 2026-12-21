#!/usr/bin/env python
"""Step 3d: cell type abundance, responder vs non-responder (Fig. S4-1A,B), and
Treg abundance with Treg restricted to CD3+ CD4+ FOXP3+ cells.

As in figures/manuscript/Notebooks/Cell Counts.ipynb: per-ROI fractions of
each cell type among all cells except Unassigned (`B cell`). Per patient: mean
of the ROI fractions (the published panel compared ROIs; patients are the unit
here). NR vs R: Mann-Whitney U and Cliff's delta (NR minus R) with patient
bootstrap CI.

Scenarios as elsewhere, plus `tregStrict`: published labels, but Treg counted
only if not flagged by criterion (b) (CD3+, CD4+ and B7-H4 <= 0.70); flagged
Tregs are removed from numerator and denominator.
"""
import sys

import pandas as pd

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
import statsutil  # noqa: E402

DISPLAY = {"Macrophage": "Macrophage M1", "Monocyte": "NonCl Monocyte"}


def fractions(labels, fov):
    d = pd.DataFrame({"fov": fov, "label": labels}).dropna()
    d = d[d.label != c.UNASSIGNED]
    ct = d.groupby(["fov", "label"]).size().unstack(fill_value=0)
    return ct.div(ct.sum(axis=1), axis=0)


def main():
    pre = c.pre_cohort("primary")
    lab = c.build_scenario_labels()
    lab = lab[lab.fov.isin(pre.fov)].reset_index(drop=True)
    cells = c.load_cells(["fov", "label", "CD3", "CD4", "B7-H4", "Pan-keratin", "E-Cadherin",
                          "CD20", "FOXP3", "Ki-67"])
    cuts = c.add_flags(cells)
    cells = cells[cells.fov.isin(pre.fov)].reset_index(drop=True)
    assert (cells.fov.to_numpy() == lab.fov.to_numpy()).all()
    strict = cells.label.to_numpy().astype(object)
    strict[cells.flag_b.to_numpy()] = None
    lab["lab_tregStrict"] = strict

    rows, pats = [], []
    for scen in c.SCENARIOS + ["tregStrict"]:
        fr = fractions(lab[f"lab_{scen}"], lab.fov).reset_index().merge(
            pre[["fov", "patient_id", "response"]], on="fov")
        types = [t for t in fr.columns if t not in ("fov", "patient_id", "response")]
        pat = fr.groupby(["patient_id", "response"])[types].mean().reset_index()
        pats.append(pat.assign(scenario=scen))
        for t in types:
            res = statsutil.compare_groups(pat, t)
            rows.append(dict(scenario=scen, cell_type=DISPLAY.get(t, t),
                             median_nr=res["median_Non-Responder"], median_r=res["median_Responder"],
                             p=res["p"], cliffs_delta=res["cliffs_delta"],
                             ci_low=res["ci_low"], ci_high=res["ci_high"]))
    st = pd.DataFrame(rows)
    st.to_csv(c.OUT / "abundance_stats.csv", index=False)
    pd.concat(pats).to_csv(c.OUT / "abundance_per_patient.csv", index=False)
    wide = st.pivot(index="cell_type", columns="scenario", values="cliffs_delta")
    print(wide[["orig", "rmS", "rlS", "rm40", "rl40", "rm30", "rl30", "tregStrict"]].round(2).to_string())
    print(st[st.cell_type == "Regulatory T cell"].round(4).to_string(index=False))
    print(st[st.scenario == "orig"].sort_values("p").head(8).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
