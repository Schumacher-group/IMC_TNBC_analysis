"""Cell type label sets for the CD8-tumour intermixing analysis.

Labels are exact `cell_meta_cluster` strings from
CellTable_CleanCohort/updated_cell_table_Ki67.csv -- the only cell table that
carries the `Prol` labels the merged tumour set needs.

Every set is validated against the labels actually present before use;
an unmatched name is a hard error, never a silent empty set.
"""

# Merged across proliferation status, per spec.
TUMOUR = frozenset({
    "Cancer cell",
    "Cancer cell Prol",
    "B7H4 Cancer cell",
    "B7H4 Cancer cell Prol",
})

# Run separately, never pooled. Only CD8_primary is pre-specified; the rest are
# exploratory and are labelled as such in every output.
CD8_SETS: dict[str, frozenset[str]] = {
    "CD8_primary": frozenset({"CD8 T cell"}),
    "CD8_broad": frozenset({"CD8 T cell", "NK/CD8"}),
    "NK_CD8": frozenset({"NK/CD8"}),
    "CD8_with_memory": frozenset({"CD8 T cell", "Memory CD8 T cell"}),
}

PRIMARY_CD8_SET = "CD8_primary"
EXPLORATORY_CD8_SETS = tuple(k for k in CD8_SETS if k != PRIMARY_CD8_SET)

# Non-immune, non-tumour. Excluded from the immune denominator.
STROMAL = frozenset({"Endothelial cell", "Fibroblast"})

# `B cell` is relabelled to `Unassigned` and dropped by the manuscript
# composition figures (Cell Counts.ipynb, Protein_Expression_Dotplot.ipynb,
# KmeansNeighbourhoodsAnalysis.ipynb), so it is dropped here for consistency
# with the rest of the paper. Note the cross-PCF export kept it; `B cell` is
# ~7.9% of immune cells, so this affects only the mix_cd8_immune denominator.
# There is no literal `Unassigned` label in the cell table.
DROPPED_FROM_IMMUNE = frozenset({"B cell"})

# The 21 labels present in updated_cell_table_Ki67.csv.
ALL_LABELS = frozenset({
    "Antigen presenting cell", "B cell", "B cell + HLA", "B7H4 Cancer cell",
    "B7H4 Cancer cell Prol", "CD8 T cell", "Cancer cell", "Cancer cell Prol",
    "Cl Monocyte", "Endothelial cell", "Fibroblast", "Int Monocyte",
    "Macrophage", "Macrophage + HLA", "Macrophage M2", "Memory CD4 T cell",
    "Memory CD8 T cell", "Monocyte", "NK/CD8", "Neutrophil",
    "Regulatory T cell",
})

# 14 labels: everything that is not tumour, stroma, or `B cell`.
IMMUNE = frozenset(ALL_LABELS - TUMOUR - STROMAL - DROPPED_FROM_IMMUNE)


def validate(labels_present) -> None:
    """Raise if any label we reference is absent from the data.

    Guards against a silent empty set when a cluster is renamed upstream --
    which would make every count zero and every score NaN without an error.
    """
    present = set(labels_present)
    named = {"TUMOUR": TUMOUR, "IMMUNE": IMMUNE, **CD8_SETS}
    problems = {
        name: sorted(labels - present)
        for name, labels in named.items()
        if labels - present
    }
    if problems:
        detail = "; ".join(f"{n}: missing {m}" for n, m in problems.items())
        raise ValueError(
            f"Cell type labels referenced but absent from the data -- {detail}. "
            f"Labels present: {sorted(present)}"
        )
    unknown = present - ALL_LABELS
    if unknown:
        raise ValueError(
            f"Data contains labels not in ALL_LABELS: {sorted(unknown)}. "
            "The label inventory changed; review the set definitions."
        )


def describe() -> str:
    """Human-readable inventory, printed before any computation."""
    lines = [
        f"TUMOUR ({len(TUMOUR)}): {sorted(TUMOUR)}",
        f"IMMUNE ({len(IMMUNE)}): {sorted(IMMUNE)}",
        f"  dropped from immune: {sorted(DROPPED_FROM_IMMUNE)} "
        f"(matches manuscript composition figures, differs from cross-PCF)",
        f"  stromal, excluded:   {sorted(STROMAL)}",
    ]
    for name, labels in CD8_SETS.items():
        tag = "PRIMARY (pre-specified)" if name == PRIMARY_CD8_SET else "exploratory"
        lines.append(f"{name} ({tag}): {sorted(labels)}")
    return "\n".join(lines)
