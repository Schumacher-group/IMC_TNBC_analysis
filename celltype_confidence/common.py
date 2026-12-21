"""Shared definitions for the cell-type confidence sensitivity check.

Flags (fixed before any downstream result was looked at)
--------------------------------------------------------
All on whole-cell marker intensities, the scale on which Table S1 reproduces.

(a) Epithelial signal in a non-cancer label: any label other than the four
    cancer labels with Pan-keratin > t or E-Cadherin > t, for the two Table S1
    E-Cadherin cut-offs t = 0.30 (APC -> Cancer cell) and t = 0.40
    (Memory CD8 -> Cancer cell). Reported for both t.
(a-spec) Added after seeing that the Table S1 cut-offs flag 24-36% of
    endothelial cells and fibroblasts (cells that should be epithelial-negative):
    the same rule with marker-specific cut-offs at the 95th percentile of
    Pan-keratin and of E-Cadherin in Fibroblast + Endothelial cells of the
    revision cohort, so that at most ~5% of stromal cells exceed each.
    This is the specificity-calibrated version of (a).
(b) Regulatory T cell that is not CD3+ and CD4+, or that carries the B7-H4
    cancer parent's signal (B7-H4 > 0.70, the Table S1 B7-H4 cancer cut-off).
    No per-cell pre-refinement label is stored, so "derived from the B7-H4
    cancer cluster" can only be inferred from B7-H4 itself.
    CD3 / CD4 positivity has no Table S1 cut-off. Positive is defined as above
    the 90th percentile of that marker in non-immune reference cells (the four
    cancer labels, Fibroblast, Endothelial cell) of the revision cohort, i.e.
    brighter than 90% of cells that should be negative. p75 and p95 are
    reported as a sensitivity range for the flag rate.
(c) CD8 T cell with CD20 > 0.98 (Table S1). Zero by construction, because
    Table S1 already moved every such cell to `B cell + HLA`; reported anyway.

Scenarios
---------
orig    labels as published
rm40    cells flagged by (a, t=0.40), (b) or (c) removed
rm30    as rm40 with t = 0.30
rl40    (a, t=0.40) cells relabelled as cancer cells with the Table S1 cancer
        rules (B7-H4 > 0.70 -> B7H4 Cancer cell; then Ki-67 > 0.40 -> Prol);
        nothing removed
rl30    as rl40 with t = 0.30
rmS/rlS as rm40/rl40 with the (a-spec) cut-offs
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "cd8_mixing"))
import cohort_pre  # noqa: E402

CELLS = HERE / "data" / "cells.parquet"
OUT = HERE / "output"

CANCER = ["Cancer cell", "Cancer cell Prol", "B7H4 Cancer cell", "B7H4 Cancer cell Prol"]
UNASSIGNED = "B cell"            # the manuscript's "Unassigned"
REFERENCE = CANCER + ["Fibroblast", "Endothelial cell"]
T_A = (0.30, 0.40)
T_B7H4 = 0.70
T_KI67 = 0.40
T_CD20 = 0.98
POS_Q = 0.90
SCENARIOS = ["orig", "rmS", "rlS", "rm40", "rl40", "rm30", "rl30"]
STROMA = ["Fibroblast", "Endothelial cell"]
SPEC_Q = 0.95


def load_cells(cols=None):
    df = pd.read_parquet(CELLS, columns=cols)
    df["fov"] = df["fov"].astype(str)
    df["label"] = df["label"].astype(str)
    return df


def roi_table():
    """All 808 revision-cohort ROIs with patient, response, sample type, batch."""
    meta = pd.read_csv(cohort_pre.METADATA).set_index("LEAP_ID")
    fovs = sorted(pd.read_parquet(CELLS, columns=["fov"]).fov.astype(str).unique())
    df = pd.DataFrame({"fov": fovs})
    df["leap_id"] = df.fov.map(cohort_pre.leap_id)
    df["patient_id"] = df.leap_id.map(meta["Patient_ID"])
    df["response"] = df.leap_id.map(meta["Response"])
    df["sample_type"] = df.leap_id.map(meta["Sample_Type_(pre/post treatment)"])
    df["stain_batch"] = df.leap_id.map(meta["Stain_Batch"])
    df["is_leap084a"] = df.fov.str.lower().str.startswith("leap084a")
    assert df.patient_id.notna().all()
    return df


def pre_cohort(which="primary"):
    """593 pre-treatment ROIs / 62 patients (primary) or 582 (no Leap084a)."""
    rt = roi_table()
    sel = rt[rt.sample_type == "pre"]
    if which == "sensitivity":
        sel = sel[~sel.is_leap084a]
    exp = cohort_pre.EXPECTED[which]
    got = {"n_roi": len(sel), "n_patient": sel.patient_id.nunique()}
    assert got == exp, (which, got, exp)
    return sel.reset_index(drop=True)


def positivity_cuts(df, q=POS_Q):
    ref = df[df.label.isin(REFERENCE)]
    out = {m: float(ref[m].quantile(q)) for m in ("CD3", "CD4")}
    st = df[df.label.isin(STROMA)]
    out.update({f"spec_{m}": float(st[m].quantile(SPEC_Q)) for m in ("Pan-keratin", "E-Cadherin")})
    return out


def add_flags(df, cuts=None):
    """Adds boolean flag columns in place and returns the positivity cuts used."""
    if cuts is None:
        cuts = positivity_cuts(df)
    noncancer = ~df.label.isin(CANCER)
    epi = np.maximum(df["Pan-keratin"].to_numpy(), df["E-Cadherin"].to_numpy())
    for t in T_A:
        df[f"flag_a{int(t * 100)}"] = noncancer & (epi > t)
    df["flag_aS"] = noncancer & ((df["Pan-keratin"] > cuts["spec_Pan-keratin"])
                                 | (df["E-Cadherin"] > cuts["spec_E-Cadherin"]))
    # which marker drives (a): useful for the purity table
    df["flag_a40_keratin_only"] = df.flag_a40 & (df["E-Cadherin"] <= 0.40)
    treg = df.label == "Regulatory T cell"
    cd3p = df["CD3"] > cuts["CD3"]
    cd4p = df["CD4"] > cuts["CD4"]
    df["flag_b_notcd3cd4"] = treg & ~(cd3p & cd4p)
    df["flag_b_b7h4"] = treg & (df["B7-H4"] > T_B7H4)
    df["flag_b"] = df.flag_b_notcd3cd4 | df.flag_b_b7h4
    df["flag_c"] = (df.label == "CD8 T cell") & (df["CD20"] > T_CD20)
    for k in ("30", "40", "S"):
        df[f"flag_any{k}"] = df[f"flag_a{k}"] | df.flag_b | df.flag_c
    return cuts


def cancer_relabel(sub):
    """Table S1 cancer rules for cells moved into the cancer lineage."""
    b7 = sub["B7-H4"].to_numpy() > T_B7H4
    ki = sub["Ki-67"].to_numpy() > T_KI67
    lab = np.where(b7, "B7H4 Cancer cell", "Cancer cell").astype(object)
    lab[ki] = lab[ki] + " Prol"
    return lab


def scenario(df, name):
    """Return a frame (fov, x, y, label, ...) for the named scenario."""
    if name == "orig":
        return df
    k = name[2:]
    if name.startswith("rm"):
        return df[~df[f"flag_any{k}"]]
    if name.startswith("rl"):
        out = df.copy()
        m = out[f"flag_a{k}"].to_numpy()
        lab = out["label"].to_numpy().astype(object)
        lab[m] = cancer_relabel(out.loc[m])
        out["label"] = lab
        return out
    raise ValueError(name)


def is_nr(resp):
    return pd.Series(resp).astype(str).str.lower().str.startswith("non").to_numpy()


SCEN_FILE = HERE / "data" / "scenario_labels.parquet"


def build_scenario_labels(force=False):
    """Per-cell labels under every scenario (None = removed); cached on disk."""
    if SCEN_FILE.exists() and not force:
        return pd.read_parquet(SCEN_FILE)
    df = load_cells()
    add_flags(df)
    out = df[["fov", "x", "y", "label"]].copy()
    for s in SCENARIOS:
        if s == "orig":
            out["lab_orig"] = df["label"].to_numpy()
            continue
        k = s[2:]
        lab = df["label"].to_numpy().astype(object)
        if s.startswith("rm"):
            lab[df[f"flag_any{k}"].to_numpy()] = None
        else:
            m = df[f"flag_a{k}"].to_numpy()
            lab[m] = cancer_relabel(df.loc[m])
        out[f"lab_{s}"] = lab
    out.drop(columns="label").to_parquet(SCEN_FILE)
    return out.drop(columns="label")
