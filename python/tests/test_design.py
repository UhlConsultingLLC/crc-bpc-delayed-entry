"""Checks on design checks D1, D2 and D4 (python/src/crcbpc/design.py, sql/05_analysis_cohort.sql)."""
import pandas as pd
import pytest

from crcbpc import cohort, db, design, msi
from crcbpc import synthetic as syn
from test_cohort import cancer, hand_made_db, report

FIXTURE = syn.DEFAULT_OUT
COMPARE, DESCRIBE = "compare", "descriptive only"


def built(con, shift=None):
    """Run the MSI/MMR SQL and D2, then make analysis_cohort (with D2's shift unless one is given)."""
    msi.build_msi_mmr(con)
    entry = design.d2(con)
    design.build_analysis_cohort(con, entry["entry_shift_days"] if shift is None else shift)
    return con


@pytest.fixture(scope="module")
def con():
    c = db.load(FIXTURE)
    cohort.build_cohort(c)
    return built(c)


def early_death_ids(c):
    return [r for r, in c.execute("""
        SELECT c.record_id FROM cohort AS c
        JOIN first_report AS f ON f.record_id = c.record_id
        JOIN follow_up AS u ON u.record_id = c.record_id
        WHERE c.excluded_at IS NULL AND u.event = 1 AND u.exit_day - f.dx_cpt_rep_days < 730""").fetchall()]


@pytest.fixture(scope="module")
def two_year_con():
    """The made-up data as if BPC had required two years' survival: every patient who died within
    730 days of their first report is removed."""
    c = db.load(FIXTURE)
    cohort.build_cohort(c)
    c.execute("DELETE FROM raw_patient WHERE list_contains(?, record_id)", [early_death_ids(c)])
    cohort.build_cohort(c)
    return built(c)


# ---- Hand-made patients for D2 and the entry rule ----
# Each has one stage IV cancer and passes every cohort rule. Days are from diagnosis.
D2_CASES = {  # record_id: (first report day, exit day, died?, counted by D2?, in the analysis with a 730-day shift?)
    "died_729_after":   (100.0, 829.0, 1, True, False),
    "died_730_after":   (100.0, 830.0, 1, False, False),  # "less than 730": not counted; exit = entry: no time at risk
    "died_731_after":   (100.0, 831.0, 1, False, True),   # one day at risk after the shift
    "censored_early":   (100.0, 600.0, 0, False, False),  # censored, not a death; no time at risk after the shift
    "died_late":        (100.0, 1500.0, 1, False, True),
    "report_before_dx": (-20.0, 715.0, 1, False, True),   # 735 days after the report; entry would be 710
}


@pytest.fixture(scope="module")
def d2_db():
    cases = {rid: ([cancer(rid, os_days=exit_day, os_status=died)], [report(rid, 1, day)])
             for rid, (day, exit_day, died, _, _) in D2_CASES.items()}
    cases["not_eligible"] = ([cancer("not_eligible", stage="Stage II", os_days=300.0)], [report("not_eligible", 1, 100.0)])
    return hand_made_db(cases)


def test_d2_counts_only_eligible_deaths_less_than_730_days_after_the_report(d2_db):
    assert design.early_deaths(d2_db) == sum(counted for *_, counted, _ in D2_CASES.values())


@pytest.mark.parametrize("record_id", list(D2_CASES))
def test_with_no_shift_everyone_enters_at_the_report(d2_db, record_id):
    design.build_analysis_cohort(d2_db, 0)
    day = D2_CASES[record_id][0]
    got = d2_db.execute("SELECT entry_day, in_analysis FROM analysis_cohort WHERE record_id = ?", [record_id]).fetchall()
    assert got == [(max(day, 0.0), True)]


@pytest.mark.parametrize("record_id", list(D2_CASES))
def test_with_the_shift_entry_is_730_days_after_the_report(d2_db, record_id):
    design.build_analysis_cohort(d2_db, 730)
    day, *_, in_analysis = D2_CASES[record_id]
    got = d2_db.execute("SELECT entry_day, in_analysis FROM analysis_cohort WHERE record_id = ?", [record_id]).fetchall()
    assert got == [(day + 730, in_analysis)]


def test_only_eligible_patients_get_a_row(d2_db):
    design.build_analysis_cohort(d2_db, 0)
    assert {r for r, in d2_db.execute("SELECT record_id FROM analysis_cohort").fetchall()} == set(D2_CASES)


def test_only_the_two_planned_entry_rules_are_allowed(d2_db):
    with pytest.raises(ValueError):
        design.build_analysis_cohort(d2_db, 365)


@pytest.mark.parametrize("deaths, shift", [(0, 730), (10, 730), (11, 0), (12, 0)])
def test_d2_moves_entry_only_below_11_early_deaths(deaths, shift):
    """`deaths` patients die 100 days after their report; 20 more live 2,000 days."""
    cases = {f"early{i}": ([cancer(f"early{i}", os_days=200.0)], [report(f"early{i}", 1, 100.0)]) for i in range(deaths)}
    cases |= {f"late{i}": ([cancer(f"late{i}", os_days=2100.0)], [report(f"late{i}", 1, 100.0)]) for i in range(20)}
    result = design.d2(hand_made_db(cases))
    assert result["entry_shift_days"] == shift
    assert result["reported_as"] == ("<11" if deaths < 11 else str(deaths))


# ---- D1, from counts alone ----
FULL = {"RAS-mutant": 324, "BRAF V600E": 38, "Wild type": 296}
S1_FULL = {"MSI-H/dMMR": 40, "MSS/pMMR": 441}


@pytest.mark.parametrize("genotype, s1, expected", [
    (FULL, S1_FULL, (COMPARE, COMPARE, COMPARE)),
    (FULL | {"BRAF V600E": 30}, S1_FULL, (COMPARE, COMPARE, COMPARE)),           # 30 is enough
    (FULL | {"BRAF V600E": 29}, S1_FULL, (COMPARE, DESCRIBE, COMPARE)),          # 29 isn't
    (FULL, S1_FULL | {"MSI-H/dMMR": 29}, (COMPARE, COMPARE, DESCRIBE)),
    (FULL, S1_FULL | {"MSS/pMMR": 29}, (COMPARE, COMPARE, DESCRIBE)),
])
def test_d1_decides_from_counts(genotype, s1, expected):
    assert tuple(design.d1(genotype, s1).values()) == expected


@pytest.mark.parametrize("group", ["RAS-mutant", "Wild type"])
def test_d1_stops_if_ras_mutant_or_wild_type_is_short(group):
    with pytest.raises(ValueError):
        design.d1(FULL | {group: 29}, S1_FULL)


# ---- On the made-up data ----
def test_d2_on_the_fixture(con):
    assert design.d2(con) == {"early_deaths": 292, "reported_as": "292", "two_years_required": False,
                              "entry_shift_days": 0}


def test_d2_count_matches_a_separate_derivation_in_pandas(con):
    ca = pd.read_csv(FIXTURE / "cancer_level_dataset_index.csv").set_index("record_id")
    cpt = pd.read_csv(FIXTURE / "cancer_panel_test_level_dataset.csv")
    first = con.execute("SELECT record_id, ca_seq, cpt_number FROM first_report").df()
    rep = first.merge(cpt, on=["record_id", "ca_seq", "cpt_number"]).set_index("record_id")
    eligible = [r for r, in con.execute("SELECT record_id FROM cohort WHERE excluded_at IS NULL").fetchall()]
    d = ca.loc[eligible].join(rep["dx_cpt_rep_days"])
    early = (d["os_dx_status"] == 1) & (d["tt_os_dx_days"] - d["dx_cpt_rep_days"] < 730)
    assert early.sum() == design.early_deaths(con)


def test_with_no_shift_the_analysis_holds_every_eligible_patient(con):
    rows = con.execute("""SELECT count(*), count(*) FILTER (WHERE a.in_analysis),
                                 count(*) FILTER (WHERE a.entry_day IS DISTINCT FROM u.entry_day)
                          FROM analysis_cohort AS a JOIN follow_up AS u USING (record_id)""").fetchall()[0]
    assert rows == (658, 658, 0)
    assert design.left_out(con) == 0


def test_d1_on_the_fixture(con):
    assert design.genotype_counts(con) == FULL
    assert design.s1_counts(con) == S1_FULL
    assert set(design.d1(design.genotype_counts(con), design.s1_counts(con)).values()) == {COMPARE}


def test_if_bpc_had_required_two_years(two_year_con):
    """D2 then finds no early deaths and moves entry; the 94 censored before day 730 have no time at
    risk, and D1 on the patients left drops the BRAF V600E and S1 comparisons."""
    assert design.d2(two_year_con)["entry_shift_days"] == 730
    assert design.left_out(two_year_con) == 94
    genotype, s1 = design.genotype_counts(two_year_con), design.s1_counts(two_year_con)
    assert genotype == {"RAS-mutant": 137, "BRAF V600E": 6, "Wild type": 129}
    assert design.d1(genotype, s1) == {"RAS-mutant vs wild type": COMPARE, "BRAF V600E vs wild type": DESCRIBE,
                                       "S1: MSI-H/dMMR vs MSS/pMMR": DESCRIBE}
    assert design.d4(two_year_con).loc[1, "status"] == "pass"


# ---- D4 ----
def test_d4_on_the_fixture_waits_for_r(con):
    audit = design.d4(con)
    assert audit["status"].tolist() == ["not run", "pass", "not run"]
    assert design.audit_result(audit) == "incomplete"


def as_r_build(c):
    """This build's analysis cohort, in the shape the R build hands over."""
    return c.execute(f"SELECT {', '.join(design.BUILD_COLUMNS)} FROM analysis_cohort ORDER BY record_id").df()


def sql_picks(c):
    """What genieBPC would hand over if it agreed with the SQL on every patient."""
    return c.execute("""SELECT record_id, ca_seq, cpt_genie_sample_id, FALSE AS picked_at_random FROM cohort
                        WHERE excluded_at IS NULL OR NOT list_contains(?, excluded_at)""",
                     [list(design.GENIEBPC_STEPS)]).df()


def test_d4_passes_when_both_r_results_agree(con):
    audit = design.d4(con, sql_picks(con), as_r_build(con))
    assert audit["status"].tolist() == ["pass", "pass", "pass"]
    assert design.audit_result(audit) == "passed"
    assert audit.loc[0, "detail"].startswith("after the stage and histology steps: SQL 755, genieBPC 755")


R_BUILD_CHANGES = {  # what goes wrong in the R build; each hits the first patient only
    "exit a hair later": lambda r: r.assign(exit_day=r["exit_day"].where(r.index > 0, r["exit_day"] + 1e-9)),
    "entry a day earlier": lambda r: r.assign(entry_day=r["entry_day"].where(r.index > 0, r["entry_day"] - 1)),
    "another group": lambda r: r.assign(genotype=r["genotype"].where(r.index > 0, "BRAF V600E" if r.loc[0, "genotype"] != "BRAF V600E" else "Wild type")),
    "outcome blank": lambda r: r.assign(event=r["event"].astype("Float64").where(r.index > 0, pd.NA)),
    "patient missing": lambda r: r.iloc[1:],
}


@pytest.mark.parametrize("change", list(R_BUILD_CHANGES))
def test_d4_catches_an_r_build_that_differs_on_one_patient(con, change):
    r_build = R_BUILD_CHANGES[change](as_r_build(con))
    first = as_r_build(con).loc[0, "record_id"]
    assert design.compare_builds(con, r_build)["record_id"].tolist() == [first]
    assert design.d4(con, sql_picks(con), r_build).loc[2, "status"] == "fail"


def test_d4_catches_a_patient_only_the_r_build_has(con):
    extra = pd.concat([as_r_build(con), as_r_build(con).iloc[:1].assign(record_id="GENIE-XX-EXTRA")])
    assert design.compare_builds(con, extra)["record_id"].tolist() == ["GENIE-XX-EXTRA"]


# ---- D4's genieBPC check, on hand-made patients ----
# Each has one stage IV cancer (ca_seq 0) unless given. A report is (cpt_number, day, panel); None for a day
# means the time is withheld. "picked" is what genieBPC hands back: the report it chose (None = none) and
# whether it chose at random; DROPPED means genieBPC didn't keep the patient at all.
DROPPED = "dropped"
GENIEBPC_CASES = {  # record_id: (cancer fields, reports, picked, result)
    "agrees":          ({}, [(1, 50), (2, 400)], ("T01", False), "same"),
    "no_report":       ({}, [], (None, False), "same"),
    "young":           ({"age": 17.0}, [(1, 50)], ("T01", False), "same"),   # leaves at step 4, after the compared steps
    "withheld_only":   ({}, [(1, None)], ("T01", False), "same"),            # one report: genieBPC keeps it
    "withheld":        ({}, [(1, None), (2, 400)], (None, False), "not compared: a report time is withheld"),
    "tied":            ({}, [(1, 50, "P10"), (2, 50, "P8")], (None, False), "not compared: two reports share the first time"),
    "tied_other_pick": ({}, [(1, 50, "P10"), (2, 50, "P8")], ("T02", False), "not compared: two reports share the first time"),
    "random":          ({}, [(1, 50), (2, 50)], ("T02", True), "not compared: genieBPC picked at random"),
    "other_report":    ({}, [(1, 50), (2, 400)], ("T02", False), "differs: report"),
    "dropped":         ({}, [(1, 50)], DROPPED, "differs: SQL build only"),
    "stage_ii_kept":   ({"stage": "Stage II"}, [(1, 50)], ("T01", False), "differs: genieBPC build only"),
    "stage_ii":        ({"stage": "Stage II"}, [(1, 50)], DROPPED, None),   # in neither build: no row
    # Plan section 5, D4: two things genieBPC can't build as the plan does are counted, not compared.
    "blank_histology": ({"histology": None}, [(1, 50)], DROPPED, "not compared: blank histology"),
    "empty_histology": ({"histology": "  "}, [(1, 50)], DROPPED, "not compared: blank histology"),
    # Cancers as (ca_seq, ...) in file order; genieBPC's pick may name its cancer as a third item.
    "out_of_order":    ([{"ca_seq": 1}, {"ca_seq": 0}], [(1, 50), (2, 60, "P8", 1)], ("T02", False, 1),
                        "not compared: cancers not in ca_seq order"),
    "out_of_order_same": ([{"ca_seq": 1}, {"ca_seq": 0}], [(1, 50)], ("T01", False, 0), "same"),
    "other_cancer":    ([{"ca_seq": 0}, {"ca_seq": 1}], [(1, 50), (2, 60, "P8", 1)], ("T02", False, 1),
                        "differs: index cancer"),
}


@pytest.fixture(scope="module")
def geniebpc_check():
    def cancers(rid, fields):
        return [cancer(rid, **f) for f in (fields if isinstance(fields, list) else [fields])]
    c = hand_made_db({rid: (cancers(rid, fields), [report(rid, *r) for r in reports])
                      for rid, (fields, reports, _, _) in GENIEBPC_CASES.items()})
    handed_over = pd.DataFrame(
        [(rid, picked[2] if len(picked) > 2 else 0, None if picked[0] is None else f"{rid}-{picked[0]}", picked[1])
         for rid, (_, _, picked, _) in GENIEBPC_CASES.items() if picked != DROPPED],
        columns=design.GENIEBPC_COLUMNS)
    return design.compare_geniebpc(c, handed_over).set_index("record_id")["result"]


@pytest.mark.parametrize("record_id", list(GENIEBPC_CASES))
def test_geniebpc_check_on_hand_made_patients(geniebpc_check, record_id):
    expected = GENIEBPC_CASES[record_id][3]
    assert geniebpc_check.get(record_id) == expected


@pytest.mark.parametrize("change", [
    "UPDATE analysis_cohort SET exit_day = entry_day WHERE record_id = (SELECT min(record_id) FROM analysis_cohort)",
    "UPDATE analysis_cohort SET event = NULL WHERE record_id = (SELECT min(record_id) FROM analysis_cohort)",
    "UPDATE analysis_cohort SET in_analysis = NULL WHERE record_id = (SELECT min(record_id) FROM analysis_cohort)",
])
def test_d4_catches_a_broken_row(change):
    c = db.load(FIXTURE)
    cohort.build_cohort(c)
    built(c)
    c.execute(change)
    assert design.d4(c).loc[1, "status"] == "fail"


# ---- D4's third check, with the covariates pass 3a reads ----
def as_r_covariates(c):
    return c.execute(f"SELECT {', '.join(design.COVARIATE_COLUMNS)} FROM covariates ORDER BY record_id").df()


@pytest.fixture(scope="module")
def cov_con():
    c, _ = design.prepare(FIXTURE)
    return c


COVARIATE_CHANGES = {  # what goes wrong in the R build's covariates; each hits the first patient only
    "age a year older": lambda r: r.assign(age_dx=r["age_dx"].where(r.index > 0, r["age_dx"] + 1)),
    "sex blank": lambda r: r.assign(sex=r["sex"].where(r.index > 0, None)),
    "another band": lambda r: r.assign(year_band=r["year_band"].where(r.index > 0, "2012 or earlier"
                                       if r.loc[0, "year_band"] != "2012 or earlier" else "2016-2018")),
    "patient missing": lambda r: r.iloc[1:],
}


def test_d4_passes_when_the_r_covariates_agree(cov_con):
    audit = design.d4(cov_con, sql_picks(cov_con), as_r_build(cov_con), as_r_covariates(cov_con))
    assert audit["status"].tolist() == ["pass", "pass", "pass"]
    assert audit.loc[2, "detail"].endswith("covariates: 0 differ")


@pytest.mark.parametrize("change", list(COVARIATE_CHANGES))
def test_d4_catches_r_covariates_that_differ_on_one_patient(cov_con, change):
    r_cov = COVARIATE_CHANGES[change](as_r_covariates(cov_con))
    first = as_r_covariates(cov_con).loc[0, "record_id"]
    assert design.compare_covariates(cov_con, r_cov)["record_id"].tolist() == [first]
    assert design.d4(cov_con, sql_picks(cov_con), as_r_build(cov_con), r_cov).loc[2, "status"] == "fail"
