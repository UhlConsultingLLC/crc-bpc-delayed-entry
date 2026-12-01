"""Checks on the cohort rebuilt from the OMOP tables (sql/08_omop_cohort.sql, crcbpc/omop.py)."""
import pytest

from crcbpc import design, omop, passes
from crcbpc import synthetic as syn
from test_cohort import cancer, report
from test_omop import omop_db

FIXTURE = syn.DEFAULT_OUT
AGREE = {f"{w}: {k}": 0 for w, cols in (("cohort", ["genotype", "entry_day", "exit_day", "event"]),
                                        ("S2", ["start_day", "entry_day", "exit_day", "event"]))
         for k in ["only in the OMOP build", "only in the SQL build"] + [f"{c} differs" for c in cols]}


@pytest.fixture(scope="module")
def con():
    c, _ = design.prepare(FIXTURE)
    omop.build_omop(c)
    omop.build_omop_cohort(c)
    return c


# ---- The made-up data ----
def test_the_omop_cohort_is_the_analysis_cohort_patient_for_patient(con):
    assert omop.cohort_agreement(con) == AGREE
    assert con.execute("SELECT count(*) FROM results.cohort").fetchall() == [(658,)]
    assert omop.rounded(con) == 3                     # the three patients censored at age 89


def test_passes_1_and_2_give_the_same_estimates_from_both_cohorts(con):
    est = omop.estimates_agreement(con)
    # Per pass: 2 log HRs, 2 model SEs, and for each of 4 groups 4 summaries and a survival at each year
    per_pass = 2 + 2 + 4 * (4 + len(passes.YEARS))
    assert (est["_merge"] == "both").all() and len(est) == 2 * per_pass
    assert est["difference"].max() < 1e-9


def test_the_cohort_reads_only_omop_tables_and_the_concept_map():
    sql = omop.COHORT_SQL.read_text(encoding="utf-8")
    tables = {t.lower() for t in __import__("re").findall(r"(?:FROM|JOIN)\s+([A-Za-z_][\w.]*)", sql)}
    allowed = {"cdm.observation_period", "cdm.condition_occurrence", "cdm.measurement", "cdm.person",
               "cdm.death", "cdm.drug_exposure", "omop_concept_map", "results.concept_set", "results.cohort",
               "results.analysis_cohort", "diagnosis", "tests", "genotype", "first_line"}
    assert tables <= allowed, tables - allowed


# ---- Hand-made patients ----
@pytest.fixture(scope="module")
def hand():
    cases = {rid: ([cancer(rid, **({"age": 85.5, "os_days": None} if rid == "censored_89" else {}))],
                   [report(rid, 1, -5.0 if rid == "before_dx" else 100.0)])
             for rid in ("ras", "co_mutant", "v600e", "wild", "before_dx", "censored_89", "reordered")}
    cases["unlisted_site"] = ([cancer("unlisted_site", site="C26.9")], [report("unlisted_site", 1, 100.0)])
    calls = [("ras-T01", "NRAS", "Missense_Mutation", "p.Q61K"),
             ("co_mutant-T01", "KRAS", "Missense_Mutation", "p.G12D"), ("co_mutant-T01", "BRAF", "Missense_Mutation", "p.V600E"),
             ("v600e-T01", "BRAF", "Missense_Mutation", "p.V600E")]
    regimens = [("ras", 1, 30.0, "Fluorouracil"), ("before_dx", 1, -10.0, "Capecitabine"), ("before_dx", 2, 50.0, "Oxaliplatin"),
                ("reordered", 1, 300.0, "Cetuximab"), ("reordered", 2, 200.0, "Bevacizumab")]
    c = omop_db(cases, calls, regimens, redacted={"censored_89"}, patients={"censored_89": {"birth_year": None}})
    omop.build_omop_cohort(c)
    return c


def genotype(c, rid):
    return c.execute("SELECT genotype FROM results.analysis_cohort WHERE record_id = ?", [rid]).fetchall()[0][0]


@pytest.mark.parametrize("rid, expected", [("ras", "RAS-mutant"), ("co_mutant", "RAS-mutant"),
                                           ("v600e", "BRAF V600E"), ("wild", "Wild type")])
def test_genotype_from_the_three_tests_in_section_4as_order(hand, rid, expected):
    assert genotype(hand, rid) == expected


def test_the_hand_made_cohorts_agree_except_where_regimen_numbers_and_dates_disagree(hand):
    got = omop.cohort_agreement(hand)
    # "reordered": regimen 1 starts on day 300 and regimen 2 on day 200. The SQL build takes regimen 1, by
    # its number; OMOP keeps no regimen number, so the OMOP build takes the earliest start, day 200. Both
    # enter at 0 (the report came first), so only the start and the exit differ.
    assert got == AGREE | {"S2: start_day differs": 1, "S2: exit_day differs": 1}
    assert omop.rounded(hand) == 1
    row = hand.execute("SELECT start_day FROM results.s2_cohort WHERE record_id = 'reordered'").fetchall()
    assert row == [(200,)]


def test_a_site_outside_the_map_is_still_a_colorectal_cancer(hand):
    """An unlisted site is coded "Malignant colorectal neoplasm", which is in the concept set."""
    assert genotype(hand, "unlisted_site") == "Wild type"


def test_the_estimates_comparison_sees_a_cohort_that_differs(hand):
    """Take the RAS-mutant patient's NRAS result out: the OMOP cohort calls them wild type, and the
    estimates from the two cohorts must then differ."""
    assert omop.estimates_agreement(hand)["difference"].max() < 1e-9
    hand.execute("CREATE OR REPLACE TABLE m_backup AS SELECT * FROM cdm.measurement")
    try:
        hand.execute("""UPDATE cdm.measurement SET value_as_concept_id = 45880296 WHERE measurement_source_value = 'NRAS'
                        AND person_id = (SELECT person_id FROM cdm.person WHERE person_source_value = 'ras')""")
        omop.build_omop_cohort(hand)
        assert genotype(hand, "ras") == "Wild type"
        assert omop.estimates_agreement(hand)["difference"].max() > 0.01
    finally:
        hand.execute("CREATE OR REPLACE TABLE cdm.measurement AS SELECT * FROM m_backup")
        omop.build_omop_cohort(hand)


def test_a_report_before_diagnosis_and_an_early_regimen_in_s2(hand):
    row = hand.execute("SELECT entry_day FROM results.analysis_cohort WHERE record_id = 'before_dx'").fetchall()
    assert row == [(0,)]
    s2 = hand.execute("SELECT start_day, entry_day FROM results.s2_cohort WHERE record_id = 'before_dx'").fetchall()
    assert s2 == [(50, 0)]                            # the regimen before diagnosis is skipped; the report came first


def test_a_missing_test_leaves_the_genotype_unassigned(hand):
    hand.execute("CREATE OR REPLACE TABLE m_backup AS SELECT * FROM cdm.measurement")
    try:
        hand.execute("""DELETE FROM cdm.measurement WHERE measurement_source_value = 'KRAS' AND person_id =
                        (SELECT person_id FROM cdm.person WHERE person_source_value = 'wild')""")
        omop.build_omop_cohort(hand)
        assert genotype(hand, "wild") is None
        assert omop.cohort_agreement(hand)["cohort: genotype differs"] == 1
    finally:
        hand.execute("CREATE OR REPLACE TABLE cdm.measurement AS SELECT * FROM m_backup")
        omop.build_omop_cohort(hand)


def test_a_diagnosis_outside_the_concept_set_leaves_the_patient_out(hand):
    hand.execute("UPDATE cdm.condition_occurrence SET condition_concept_id = 4112853 WHERE person_id = "
                 "(SELECT person_id FROM cdm.person WHERE person_source_value = 'wild')")
    try:
        omop.build_omop_cohort(hand)
        assert omop.cohort_agreement(hand)["cohort: only in the SQL build"] == 1
    finally:
        hand.execute("UPDATE cdm.condition_occurrence SET condition_concept_id = 436635 WHERE person_id = "
                     "(SELECT person_id FROM cdm.person WHERE person_source_value = 'wild')")
        omop.build_omop_cohort(hand)


def test_no_time_at_risk_means_no_place_in_either_cohort():
    cases = {"early_death": ([cancer("early_death", os_days=600.0)], [report("early_death", 1, 100.0)]),
             "long": ([cancer("long", os_days=2000.0)], [report("long", 1, 100.0)])}
    c = omop_db(cases, shift=design.TWO_YEARS)
    omop.build_omop_cohort(c)
    assert c.execute("SELECT record_id, entry_day FROM results.analysis_cohort").fetchall() == [("long", 830)]
    assert omop.cohort_agreement(c) == AGREE
