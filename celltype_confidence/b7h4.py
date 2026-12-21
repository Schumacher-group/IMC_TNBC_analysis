#!/usr/bin/env python
"""Step 3b: B7-H4+ vs B7-H4- tumour, paired within patient, under every scenario.

The TDA version of this contrast (tda_pilot/day2_b7h4_paired.py) was not
re-run: it needs persistent homology on 556 ROIs x 5 subsamples x 7 scenarios.
The brief's fallback is used instead: the contact / cross-PCF contrast of
cd8_mixing/b7h4_contact.py (run on the published labels on 2026-12-17), with
its code and parameters unchanged, applied to each scenario's labels:
  - O/E at r = 20 um under relabelling of B7H4+/- among cancer cells (primary)
  - cross-PCF ratio g(B7H4+)/g(B7H4-) over 10-30 um
Per patient: log2(B7H4+ / B7H4-). Pooled Wilcoxon signed-rank with
rank-biserial r and patient bootstrap CI; NR vs R interaction as Cliff's delta.
"""
import sys

import numpy as np
import pandas as pd

import common as c

sys.path.insert(0, str(c.ROOT / "cd8_mixing"))
import b7h4_contact as bc  # noqa: E402


def main():
    pre = c.pre_cohort("primary")
    meta = pre[["fov", "patient_id", "response"]]
    lab = c.build_scenario_labels()
    lab = lab[lab.fov.isin(pre.fov)]
    rows = []
    for scen in c.SCENARIOS:
        cells = lab[["fov", "x", "y"]].assign(celltype=lab[f"lab_{scen}"])
        cells = cells[cells.celltype.notna()]
        for eff, eff_set in bc.EFFECTORS.items():
            rng = np.random.default_rng(bc.SEED)
            roi = bc.roi_counts(cells, eff_set)
            roi_ok, pat = bc.per_patient(roi, meta)
            pat.assign(scenario=scen, effector=eff).to_csv(
                c.OUT / f"b7h4_per_patient_{scen}_{eff.replace('/', '_')}.csv", index=False)
            for stat, label in (("d_oe", "O/E 20 um"), ("d_g", "cross-PCF 10-30 um")):
                pt = bc.paired_test(pat[stat], rng)
                it = bc.interaction(pat, stat)
                rows.append(dict(scenario=scen, effector=eff, statistic=label, n_roi=len(roi_ok),
                                 n_patients=pt["n"], median_log2_ratio=pt["median"], p_pooled=pt["p"],
                                 rank_biserial=pt["rbc"], rb_lo=pt["lo"], rb_hi=pt["hi"],
                                 interaction_delta=it["delta"], int_lo=it["lo"], int_hi=it["hi"],
                                 p_interaction=it["p"]))
            print(scen, eff, flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(c.OUT / "b7h4_stats.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
