"""Small-cell suppression for aggregate tables (see DATA_POLICY.md)."""
import pandas as pd

MIN_CELL = 11  # counts 1-10 are suppressed; zero is shown as 0


def suppress_small_cells(table: pd.DataFrame, count_cols, dependent_cols=(), min_cell: int = MIN_CELL,
                         label: str = "<11") -> pd.DataFrame:
    """Return a copy with small counts masked.

    count_cols: columns holding counts of people. A value in 1..min_cell-1 is replaced by `label`.
    dependent_cols: statistics computed from those people (rates, medians, CIs). They are blanked on any row
        where a count was suppressed, so the hidden count cannot be back-calculated.
    """
    out = table.copy()
    count_cols = list(count_cols)
    small = pd.Series(False, index=out.index)
    for c in count_cols:
        v = pd.to_numeric(out[c], errors="coerce")
        hit = v.between(1, min_cell - 1)
        small |= hit
        out[c] = out[c].astype(object)
        out.loc[hit, c] = label
    for c in dependent_cols:
        out[c] = out[c].astype(object)
        out.loc[small, c] = ""
    return out
