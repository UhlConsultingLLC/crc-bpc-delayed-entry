"""Checks on the tools for other cohorts (python/src/crcbpc/reanalyze.py). Made-up patients only."""
import numpy as np
import pandas as pd
import pytest

from crcbpc import passes, reanalyze

DX = pd.Timestamp("2016-01-01")
Y = passes.DAYS_PER_YEAR


def patients(rows):
    """(id, group, years to first report, years to death or last contact, died), dates from DX."""
    d = pd.DataFrame(rows, columns=["id", "group", "report", "end", "died"])
    return d.assign(diagnosis_date=DX,
                    first_report_date=DX + pd.to_timedelta(d["report"] * Y, unit="D"),
                    last_followup_date=DX + pd.to_timedelta(d["end"] * Y, unit="D"))


def made_up(n_per_group=40, seed=7):
    """Two made-up groups: B waits longer for its report and dies sooner."""
    rng = np.random.default_rng(seed)
    rows = []
    for g, wait, life in (("A", 0.3, 3.0), ("B", 0.8, 2.0)):
        for i in range(n_per_group):
            report = rng.exponential(wait)
            end = report + rng.exponential(life)
            died = int(rng.random() < 0.8)
            rows.append((f"{g}{i}", g, round(report, 3), round(end, 3), died))
    return patients(rows)


def test_same_estimates_as_passes_1_and_2():
    p = made_up()
    out = reanalyze.compare_clocks(p).set_index("group")
    cohort = reanalyze.clock_days(p, "diagnosis_date", "first_report_date", "last_followup_date")
    cohort = cohort.assign(event=cohort["died"], genotype=passes.ALL_PATIENTS, in_analysis=True)
    for pass_, name in (("naive", "from_diagnosis"), ("corrected", "from_first_report")):
        s = passes.km_summaries(cohort, pass_)
        s = s[s["group"] == passes.ALL_PATIENTS].set_index("quantity")["value"]
        assert out.loc[passes.ALL_PATIENTS, f"rmst_{name}"] == pytest.approx(s["rmst_3y"])
        assert out.loc[passes.ALL_PATIENTS, f"median_{name}"] == pytest.approx(s["median"], nan_ok=True)


def test_counting_from_diagnosis_adds_months_when_reports_come_late():
    out = reanalyze.compare_clocks(made_up()).set_index("group")
    assert (out.loc[["A", "B"], "rmst_added"] > 0).all()
    added = out["rmst_from_diagnosis"] - out["rmst_from_first_report"]
    assert np.allclose(added, out["rmst_added"])


def test_report_after_follow_up_is_left_out_and_report_before_diagnosis_enters_at_day_0():
    p = patients([("x", "A", 2.0, 1.0, 1), ("y", "A", -0.5, 1.0, 1)])
    d = reanalyze.clock_days(p, "diagnosis_date", "first_report_date", "last_followup_date")
    assert list(d["id"]) == ["y"]
    assert d["entry_day"].iloc[0] == 0


def test_small_groups_are_shown_without_estimates_and_the_total_count_is_hidden():
    small = patients([(f"s{i}", "C", 0.2, 1.5, 1) for i in range(5)])
    out = reanalyze.compare_clocks(pd.concat([made_up(), small], ignore_index=True)).set_index("group")
    assert out.loc["C", "patients"] == reanalyze.HIDDEN
    assert out.loc["C", ["median_added", "rmst_added"]].isna().all()
    assert out.loc[passes.ALL_PATIENTS, "patients"] == "not shown"
    assert out.loc["A", "patients"] == 40


def test_the_bootstrap_is_paired_reproducible_and_brackets_the_estimate():
    p = made_up()
    a = reanalyze.compare_clocks(p, n_boot=60, seed=3).set_index("group")
    b = reanalyze.compare_clocks(p, n_boot=60, seed=3).set_index("group")
    pd.testing.assert_frame_equal(a, b)
    row = a.loc[passes.ALL_PATIENTS]
    assert row["rmst_added_lower"] <= row["rmst_added"] <= row["rmst_added_upper"]


def test_no_interval_when_a_resample_has_no_median():
    # Everyone alive at the end: no median in any resample, so no interval either.
    p = patients([(f"a{i}", "A", 0.1 * (i % 5), 4.0, 0) for i in range(30)])
    out = reanalyze.compare_clocks(p, n_boot=20, seed=1).set_index("group")
    assert np.isnan(out.loc["A", "median_added_lower"])


def test_expected_overstatement_is_the_share_weighted_sum():
    made_up_added = {"A": 2.0, "B": 6.0}
    assert reanalyze.expected_overstatement({"A": 0.5, "B": 0.5}, made_up_added) == pytest.approx(4.0)
    assert reanalyze.expected_overstatement({"A": 30, "B": 10}, made_up_added) == pytest.approx(3.0)
    assert reanalyze.expected_overstatement({"B": 1}, made_up_added) == pytest.approx(6.0)
    with pytest.raises(ValueError, match="no published result"):
        reanalyze.expected_overstatement({"Z": 1}, made_up_added)


def test_bias_split_adds_back_up_to_the_all_patient_figure():
    split = reanalyze.bias_split({"A": 30, "B": 10}, {"A": 2.0, "B": 6.0}, all_patients=3.5)
    assert split["contribution"].sum() == pytest.approx(3.5)
    assert split.set_index("group").loc["left over", "contribution"] == pytest.approx(0.5)
    assert split["share_of_total"].sum() == pytest.approx(1.0)


def test_published_months_added_reads_the_bias_table(tmp_path):
    f = tmp_path / "bias.csv"
    pd.DataFrame({"analysis": ["primary", "primary", "SA1"], "quantity": ["rmst_diff"] * 3,
                  "group": ["All patients", "A", "A"], "estimate": [9.9, 1.5, 0.5]}).to_csv(f, index=False)
    assert reanalyze.published_months_added(f) == {"A": 1.5}
