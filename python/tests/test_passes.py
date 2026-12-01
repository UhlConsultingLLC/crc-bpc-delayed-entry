"""Checks on passes 1 and 2 in Python (python/src/crcbpc/passes.py)."""
import numpy as np
import pandas as pd
import pytest

from crcbpc import design, passes
from crcbpc import synthetic as syn

FIXTURE = syn.DEFAULT_OUT
Y = passes.DAYS_PER_YEAR


def cohort(rows):
    """A hand-made analysis cohort: (record_id, genotype, entry, exit, event), times in days."""
    d = pd.DataFrame(rows, columns=["record_id", "genotype", "entry_day", "exit_day", "event"])
    return d.assign(in_analysis=True)


# Four patients, times in years. A dies at year 1. B enters at year 1, the day A dies, and dies at year 2.
# C is followed to year 3. D dies at year 2.5.
TIE = cohort([("A", "Wild type", 0.0, 1 * Y, 1), ("B", "RAS-mutant", 1 * Y, 2 * Y, 1),
              ("C", "Wild type", 0.0, 3 * Y, 0), ("D", "RAS-mutant", 0.0, 2.5 * Y, 1)])


def survival(est, group=passes.ALL_PATIENTS):
    return est[est["group"] == group].set_index("years")["value"].to_dict()


def test_naive_km_counts_everyone_from_day_0():
    # Year 1: 4 at risk, 1 death. Year 2: 3 at risk (B counted from day 0), 1 death.
    s = survival(passes.km_survival(TIE, "naive", years=(1, 2)))
    assert s == pytest.approx({1.0: 3 / 4, 2.0: 3 / 4 * 2 / 3})


def test_corrected_km_counts_a_patient_only_after_entry():
    # Year 1: B enters that day, so only A, C and D are at risk: 1 death of 3.
    # Year 2: B, C and D are at risk: 1 death of 3. This is R's (entry, exit] rule.
    s = survival(passes.km_survival(TIE, "corrected", years=(1, 2)))
    assert s == pytest.approx({1.0: 2 / 3, 2.0: 2 / 3 * 2 / 3})


def test_cox_matches_r_on_the_hand_made_patients():
    """R gave these with coxph(Surv(entry, exit, event) ~ ras, ties = "efron") and without entry
    (survival 3.8.12)."""
    for pass_, r_log_hr in (("corrected", 0.7462582), ("naive", 0.4812118)):
        est = passes.cox_hr(TIE, pass_).set_index(["quantity", "group"])["value"]
        assert est[("log_hr", "RAS-mutant vs wild type")] == pytest.approx(r_log_hr, abs=1e-6), pass_


def test_a_group_with_no_patients_is_left_out():
    est = passes.pass_estimates(TIE)
    assert "BRAF V600E" not in set(est["group"])
    assert "BRAF V600E vs wild type" not in set(est["group"])


def test_only_patients_in_the_analysis_are_used():
    left_out = cohort([("E", "Wild type", 0.0, 0.5 * Y, 1)]).assign(in_analysis=False)
    with_e = pd.concat([TIE, left_out], ignore_index=True)
    pd.testing.assert_frame_equal(passes.pass_estimates(with_e), passes.pass_estimates(TIE))


def test_an_unknown_pass_is_refused():
    with pytest.raises(ValueError):
        passes.km_survival(TIE, "adjusted")


# ---- The reconciliation log ----
def est(rows):
    return pd.DataFrame(rows, columns=passes.KEY + ["value"])


def test_reconcile_gives_every_estimate_a_status():
    python = est([("naive", "survival", "All patients", 1.0, 0.80),
                  ("naive", "survival", "Wild type", 1.0, 0.70),
                  ("naive", "log_hr", "RAS-mutant vs wild type", np.nan, 0.10),
                  ("naive", "model_se", "RAS-mutant vs wild type", np.nan, 0.05)])
    r = est([("naive", "survival", "All patients", 1.0, 0.80 + 1e-12),
             ("naive", "survival", "Wild type", 1.0, 0.71),
             ("naive", "log_hr", "RAS-mutant vs wild type", np.nan, 0.10 + 1e-9),
             ("naive", "robust_se", "RAS-mutant vs wild type", np.nan, 0.06),
             ("naive", "survival", "RAS-mutant", 1.0, 0.75)])
    log = passes.reconcile(python, r).set_index(["quantity", "group"])
    assert log.loc[("survival", "All patients"), "status"] == "agree"
    assert log.loc[("survival", "Wild type"), "status"] == "differ"
    assert log.loc[("log_hr", "RAS-mutant vs wild type"), "status"] == "agree"   # a hazard ratio has no time
    assert log.loc[("robust_se", "RAS-mutant vs wild type"), "status"] == "R only"
    assert log.loc[("robust_se", "RAS-mutant vs wild type"), "note"] != ""
    assert log.loc[("model_se", "RAS-mutant vs wild type"), "status"] == "missing in R"
    assert log.loc[("survival", "RAS-mutant"), "status"] == "missing in Python"
    assert np.isnan(log.loc[("log_hr", "RAS-mutant vs wild type"), "years"])


def test_the_tolerances_stay_tight():
    """A loosened tolerance would hide real disagreements: a hazard ratio 1e-6 apart must differ."""
    python = est([("naive", "log_hr", "RAS-mutant vs wild type", np.nan, 0.1),
                  ("naive", "model_se", "RAS-mutant vs wild type", np.nan, 0.05),
                  ("naive", "survival", "All patients", 1.0, 0.8)])
    r = python.assign(value=python["value"] + 1e-6)
    assert (passes.reconcile(python, r)["status"] == "differ").all()


# ---- On the made-up data ----
@pytest.fixture(scope="module")
def fixture_cohort():
    con, _ = design.prepare(FIXTURE)
    return con.execute("SELECT * FROM analysis_cohort").df()


def test_naive_survival_is_higher_than_corrected_in_every_group(fixture_cohort):
    """The bias the study measures: counted from diagnosis, patients look as if they live longer."""
    km = passes.pass_estimates(fixture_cohort).query("quantity == 'survival'")
    wide = km.pivot_table(index=["group", "years"], columns="pass", values="value")
    assert (wide["naive"] > wide["corrected"]).all()
    assert len(wide) == 4 * len(passes.YEARS)


def test_every_estimate_is_made_on_the_fixture(fixture_cohort):
    e = passes.pass_estimates(fixture_cohort)
    summaries = {"median": 4, "median_lower": 4, "median_upper": 4, "rmst_3y": 4}
    expected = {}
    for p in passes.PASSES:
        expected |= {(p, "log_hr"): 2, (p, "model_se"): 2, (p, "survival"): 4 * len(passes.YEARS)}
        expected |= {(p, q): n for q, n in summaries.items()}
    assert e.groupby(["pass", "quantity"]).size().to_dict() == expected
    b = passes.bias_estimates(e)
    assert b.groupby("quantity").size().to_dict() == {"median_diff": 4, "rmst_diff": 4, "hr_ratio": 2,
                                                       "rmst_contrast_change": 2}
    assert b["value"].notna().all()


# R's estimates on the made-up data (survival 3.8.12, scripts/r_passes.R, 2026-11-08). If the fixture
# changes, these change with it.
R_ON_THE_FIXTURE = {
    ("naive", "log_hr", "RAS-mutant vs wild type"): 0.077826316270,
    ("naive", "log_hr", "BRAF V600E vs wild type"): 1.079871002808,
    ("corrected", "log_hr", "RAS-mutant vs wild type"): 0.089789351835,
    ("corrected", "log_hr", "BRAF V600E vs wild type"): 1.021299025125,
    ("naive", "model_se", "RAS-mutant vs wild type"): 0.09949047,
    ("naive", "model_se", "BRAF V600E vs wild type"): 0.19596308,
    ("corrected", "model_se", "RAS-mutant vs wild type"): 0.09949415,
    ("corrected", "model_se", "BRAF V600E vs wild type"): 0.19623569,
    ("naive", "median", "Wild type"): 33.01848049281314,     # months
    ("corrected", "median", "Wild type"): 29.700205338809035,
    ("corrected", "median_lower", "BRAF V600E"): 9.757700205338809,
    ("corrected", "rmst_3y", "Wild type"): 25.13657138100406,
}


def test_the_cox_fits_match_r_on_the_fixture(fixture_cohort):
    """lifelines' default stopping rule left the BRAF V600E coefficient about 2e-5 short of R's;
    COX_FIT_OPTIONS brings it within 1e-7."""
    est = passes.pass_estimates(fixture_cohort).query("quantity != 'survival'")
    got = est.set_index(["pass", "quantity", "group"])["value"]
    for key, r_value in R_ON_THE_FIXTURE.items():
        assert got[key] == pytest.approx(r_value, abs=1e-7), key


# ---- Medians and RMST ----
@pytest.mark.parametrize("surv, expected", [
    ([1.0, 0.75, 0.40, 0.20], 30.0),             # the first time at or below 0.5
    ([1.0, 0.75, 0.50, 0.25], 35.0),             # exactly 0.5 from day 30 to day 40: the midpoint
    ([1.0, 0.75, 0.50, 0.50], 30.0),             # 0.5 to the end of follow-up: the start, as R gives
    ([1.0, 0.75, 0.5 + 1e-10, 0.25], 35.0),      # within R's tolerance of 0.5: still "exactly"
    ([1.0, 0.75, 0.5 + 1e-6, 0.25], 40.0),       # beyond it: above 0.5, so the next time
    ([1.0, 0.90, 0.80, 0.60], np.nan),           # never reached
])
def test_the_median_rule(surv, expected):
    got = passes.median_rule([0.0, 20.0, 30.0, 40.0], surv)
    assert got == pytest.approx(expected, nan_ok=True)


def test_the_median_matches_r_on_hand_made_curves():
    """R gave 30 days (0.5 from day 20 to day 40, then a drop) and 20 days (0.5 to the end)."""
    for exits, events, r_days in (([10, 20, 30, 40], [1, 1, 0, 1], 30.0), ([10, 20, 30, 40], [1, 1, 0, 0], 20.0)):
        d = cohort([(f"p{i}", "Wild type", 0.0, float(t), e) for i, (t, e) in enumerate(zip(exits, events))])
        m = passes.km_summaries(d, "naive").set_index(["quantity", "group"])["value"]
        assert m[("median", "All patients")] * passes.DAYS_PER_MONTH == pytest.approx(r_days)


def test_rmst_is_the_area_under_the_curve_from_day_0():
    # The four hand-made patients, corrected: 1 to year 1, 2/3 to year 2, 4/9 to year 2.5, then 2/9.
    s = passes.km_summaries(TIE, "corrected").set_index(["quantity", "group"])["value"]
    area = (1 + 2 / 3 + 0.5 * 4 / 9 + 0.5 * 2 / 9) * Y
    assert s[("rmst_3y", "All patients")] * passes.DAYS_PER_MONTH == pytest.approx(area)
    # Nobody enters at day 0 here; the area still starts at day 0 (R gave 257.5 days to day 365).
    late = cohort([("a", "Wild type", 50.0, 100.0, 1), ("b", "Wild type", 60.0, 200.0, 1),
                   ("c", "Wild type", 70.0, 300.0, 0), ("d", "Wild type", 80.0, 400.0, 1)])
    kmf = passes.KaplanMeierFitter().fit(late["exit_day"], late["event"], entry=late["entry_day"])
    assert passes.rmst_days(kmf.survival_function_.index, kmf.survival_function_.iloc[:, 0], 365) == pytest.approx(257.5)


def test_a_median_after_5_years_is_not_reached():
    d = cohort([("a", "Wild type", 0.0, 100.0, 1), ("b", "Wild type", 0.0, 2000.0, 1),
                ("c", "Wild type", 0.0, 2100.0, 1), ("d", "Wild type", 0.0, 2200.0, 0)])
    m = passes.km_summaries(d, "naive").set_index(["quantity", "group"])["value"]
    assert np.isnan(m[("median", "All patients")])          # the midpoint, day 2,050, is past 5 years


def test_the_contrasts_are_naive_minus_corrected():
    e = est([("naive", "median", "Wild type", np.nan, 30.0), ("corrected", "median", "Wild type", np.nan, 26.0),
             ("naive", "rmst_3y", "Wild type", np.nan, 27.0), ("corrected", "rmst_3y", "Wild type", np.nan, 25.0),
             ("naive", "rmst_3y", "RAS-mutant", np.nan, 28.0), ("corrected", "rmst_3y", "RAS-mutant", np.nan, 27.0),
             ("naive", "log_hr", "RAS-mutant vs wild type", np.nan, np.log(1.2)),
             ("corrected", "log_hr", "RAS-mutant vs wild type", np.nan, 0.0)])
    b = passes.bias_estimates(e).set_index(["quantity", "group"])["value"]
    assert b[("median_diff", "Wild type")] == 4.0
    assert b[("rmst_diff", "RAS-mutant")] == 1.0
    assert b[("hr_ratio", "RAS-mutant vs wild type")] == pytest.approx(1.2)
    assert b[("rmst_contrast_change", "RAS-mutant vs wild type")] == (28 - 27) - (27 - 25)
    assert np.isnan(b[("median_diff", "BRAF V600E")])


def test_a_median_neither_language_reaches_agrees():
    blank = est([("naive", "median", "Wild type", np.nan, np.nan)])
    assert passes.reconcile(blank, blank)["status"].tolist() == ["agree"]


def test_a_median_at_4_5_years_is_still_reached():
    d = cohort([("a", "Wild type", 0.0, 100.0, 1), ("b", "Wild type", 0.0, 1640.0, 1),
                ("c", "Wild type", 0.0, 1650.0, 1), ("d", "Wild type", 0.0, 1700.0, 0)])
    m = passes.km_summaries(d, "naive").set_index(["quantity", "group"])["value"]
    assert m[("median", "All patients")] * passes.DAYS_PER_MONTH == pytest.approx(1645.0)   # the midpoint


def test_the_plans_numbers_are_the_ones_in_the_code():
    assert (passes.RMST_DAYS, passes.MEDIAN_CAP_DAYS) == (3 * 365.25, 5 * 365.25)
    assert passes.MEDIAN_TOL == pytest.approx(1.4901161193847656e-08)   # R's sqrt(.Machine$double.eps)


# ---- The stability rule ----
def entering_one_a_day(exit=None, event=None):
    """25 hand-made patients, one entering on each of days 1 to 25, followed to day 1,000 unless given."""
    exit = exit or [1000.0] * 25
    event = event or [0] * 25
    return cohort([(f"p{i:02d}", "Wild type", float(i), float(x), e) for i, x, e in zip(range(1, 26), exit, event)])


def test_the_risk_set_uses_rs_entry_rule():
    d = entering_one_a_day()
    assert passes.risk_set(d, 20) == 19          # the patient entering on day 20 isn't at risk on day 20
    assert passes.risk_set(d, 20.5) == 20


@pytest.mark.parametrize("exit0, event0, t_star, early", [
    (1000.0, 0, 20.0, 0),      # nobody leaves: the 20th at risk comes after day 20's entry
    (5.0, 1, 21.0, 1),         # one dies on day 5: a day later, and that death comes before t*
    (20.0, 1, 21.0, 1),        # dies the day the 20th enters: still before the risk set reaches 20
])
def test_t_star_on_hand_made_patients(exit0, event0, t_star, early):
    d = entering_one_a_day([exit0] + [1000.0] * 24, [event0] + [0] * 24)
    s = passes.stability(d).set_index("group").loc["Wild type"]
    assert (s["t_star_days"], s["deaths_by_t_star"], s["co_primary"]) == (t_star, early, early > 0)


def test_a_group_of_19_never_reaches_t_star():
    assert np.isnan(passes.t_star(entering_one_a_day().iloc[:19]))


def test_t_star_on_the_fixture_matches_r(fixture_cohort):
    s = passes.stability(fixture_cohort).set_index("group")
    assert s["t_star_days"].to_dict() == {"Wild type": 24.0, "RAS-mutant": 22.0, "BRAF V600E": 132.0}
    assert s["deaths_by_t_star"].to_dict() == {"Wild type": 0, "RAS-mutant": 0, "BRAF V600E": 2}
    assert s.loc["BRAF V600E", "co_primary"] and not s.loc["Wild type", "co_primary"]


def test_with_no_death_before_t_star_the_conditional_curves_are_the_ordinary_ones(fixture_cohort):
    stab = passes.stability(fixture_cohort)
    cond = passes.conditional_estimates(fixture_cohort, stab).set_index(["pass", "quantity", "group"])["value"]
    plain = passes.pass_estimates(fixture_cohort).query("years != years").set_index(["pass", "quantity", "group"])["value"]
    for p in passes.PASSES:
        for q in ("median", "rmst_3y"):
            assert cond[(f"conditional {p}", q, "Wild type")] == pytest.approx(plain[(p, q, "Wild type")])


def test_a_conditional_curve_is_the_curve_divided_by_its_value_at_t_star(fixture_cohort):
    v = passes.analysis_frame(fixture_cohort).query("genotype == 'BRAF V600E'")
    full = passes.KaplanMeierFitter().fit(v["exit_day"], v["event"], entry=v["entry_day"])
    d = passes.condition_on(v, 132.0, "corrected")
    cond = passes.KaplanMeierFitter().fit(d["exit_day"], d["event"], entry=d["entry_day"])
    at = [200.0, 400.0, 700.0]
    ratio = full.survival_function_at_times(at).to_numpy() / full.survival_function_at_times(132.0).iloc[0]
    assert cond.survival_function_at_times(at).to_numpy() == pytest.approx(ratio)


def test_a_death_on_t_star_itself_counts():
    """Two patients enter on day 20, so 20 are at risk just after it although the first dies that day."""
    entries = list(range(1, 20)) + [20, 20, 21, 22, 23]
    d = cohort([(f"p{i:02d}", "Wild type", float(e), 20.0 if i == 0 else 1000.0, 1 if i == 0 else 0)
                for i, e in enumerate(entries)])
    s = passes.stability(d).set_index("group").loc["Wild type"]
    assert (s["t_star_days"], s["risk_set_at_first_death"], s["deaths_by_t_star"]) == (20.0, 19, 1)
