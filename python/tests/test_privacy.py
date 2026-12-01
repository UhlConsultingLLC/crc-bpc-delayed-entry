import pandas as pd
from crcbpc import suppress_small_cells


def test_small_counts_are_masked_and_dependents_blanked():
    t = pd.DataFrame({"group": ["A", "B", "C"], "n": [250, 7, 0], "median_os": [21.4, 9.0, None]})
    out = suppress_small_cells(t, count_cols=["n"], dependent_cols=["median_os"])
    assert out.loc[0, "n"] == 250 and out.loc[0, "median_os"] == 21.4
    assert out.loc[1, "n"] == "<11" and out.loc[1, "median_os"] == ""
    assert out.loc[2, "n"] == 0          # zero is not a small cell


def test_boundary_is_eleven():
    t = pd.DataFrame({"n": [10, 11]})
    out = suppress_small_cells(t, count_cols=["n"])
    assert list(out["n"]) == ["<11", 11]


def test_original_table_is_not_modified():
    t = pd.DataFrame({"n": [3]})
    suppress_small_cells(t, count_cols=["n"])
    assert t.loc[0, "n"] == 3
