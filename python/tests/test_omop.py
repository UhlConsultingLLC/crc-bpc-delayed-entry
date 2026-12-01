"""Checks on the OMOP tables (sql/07_omop.sql, sql/omop_concepts.yml, crcbpc/omop.py)."""
import datetime as dt
import re
from types import SimpleNamespace

import pytest

from crcbpc import covariates, design, msi, omop, secondary
from crcbpc import synthetic as syn
from test_cohort import DOB_DX, cancer, hand_made_db, report
from test_msi import PMMR, add_msi_tables, path

FIXTURE = syn.DEFAULT_OUT
D = dt.date


@pytest.fixture(scope="module")
def con():
    c, _ = design.prepare(FIXTURE)
    omop.build_omop(c)
    return c


# ---- The concept map ----
def test_every_concept_in_the_map_is_a_real_entry():
    m = omop.concept_map()
    assert (m.concept_id > 0).all() and m.concept_name.str.len().gt(0).all() and m.vocabulary.str.len().gt(0).all()
    assert not m.duplicated(["domain", "source_value"]).any()
    assert all(re.fullmatch(r"C\d\d\.\d", s) for s in m[(m.domain == "condition") & (m.source_value != "other")].source_value)
    assert (m[m.domain == "drug"].source_value == m[m.domain == "drug"].source_value.str.lower()).all()


def test_the_msi_and_mmr_answers_are_the_labels_the_msi_sql_knows(con):
    labels = {r[0] for r in con.execute("SELECT label FROM msi_mmr_label").fetchall()}
    m = omop.concept_map()
    values = set(m[m.domain == "value"].source_value) - {"Detected", "Not detected"}
    assert values == labels


# ---- Hand-made patients ----
# Diagnosed at 60 (DOB_DX), born 1955, so diagnosed in 2015: diagnosis is placed on July 1, 2015.
DX = D(2015, 7, 1)


def omop_db(cases, calls=(), regimens=(), msi_reports=(), redacted=frozenset(), patients=None, shift=0):
    """A hand-made database built through sql/07_omop.sql. regimens: (record_id, number, start day, drugs).
    Each regimen's survival from its start is BPC's: the default death on day 1,000, minus the start."""
    c = hand_made_db(cases, redacted=redacted, calls=calls, patients=patients)
    add_msi_tables(c, list(msi_reports), [])
    msi.build_msi_mmr(c)
    covariates.build_covariates(c)
    design.build_analysis_cohort(c, shift)
    c.execute("CREATE TABLE raw_regimen (record_id VARCHAR, ca_seq INTEGER, regimen_number_within_cancer INTEGER, "
              "redcap_ca_index VARCHAR, dx_reg_start_int DOUBLE, os_g_status INTEGER, tt_os_g_days DOUBLE, "
              "regimen_drugs VARCHAR)")
    if regimens:
        c.executemany("INSERT INTO raw_regimen VALUES (?, 0, ?, 'Yes', ?, 1, ?, ?)",
                      [(rid, n, start, None if start is None else 1000.0 - start, drugs) for rid, n, start, drugs in regimens])
    secondary.build_secondary(c)
    omop.build_omop(c)
    return c


def person(c, rid):
    """One person's row, with their observation period, as plain Python values."""
    cur = c.execute("SELECT p.*, o.observation_period_start_date, o.observation_period_end_date FROM cdm.person p "
                    "LEFT JOIN cdm.observation_period o USING (person_id) WHERE person_source_value = ?", [rid])
    names = [d[0] for d in cur.description]
    return SimpleNamespace(**dict(zip(names, cur.fetchall()[0])))


@pytest.fixture(scope="module")
def hand():
    cases = {
        "dated": ([cancer("dated")], [report("dated", 1, 100.0)]),                      # died on day 1,000
        "before_dx": ([cancer("before_dx")], [report("before_dx", 1, -5.0)]),
        "censored_89": ([cancer("censored_89", age=85.5, os_days=None)], [report("censored_89", 1, 100.0)]),
        "black": ([cancer("black", site="C187")], [report("black", 1, 100.0)]),
        "hispanic": ([cancer("hispanic", site="C18.7 Sigmoid colon")], [report("hispanic", 1, 100.0)]),
        "aaapi": ([cancer("aaapi", site="C26.9")], [report("aaapi", 1, 100.0)]),
        "rectum": ([cancer("rectum", site="C20.9")], [report("rectum", 1, 100.0)]),
    }
    patients = {"censored_89": {"birth_year": None},
                "black": {"race_ethnicity": "Non-Hispanic Black", "naaccr_sex_code": "Female"},
                "hispanic": {"race_ethnicity": "Hispanic/Latinx", "naaccr_sex_code": "Unknown"},
                "aaapi": {"race_ethnicity": "AAAPI (Asian, Asian American, and Pacific Islander)"}}
    calls = [("dated-T01", "KRAS", "Missense_Mutation", "p.G12D"), ("dated-T01", "BRAF", "Missense_Mutation", "p.V600E"),
             ("black-T01", "KRAS", "Missense_Mutation", "p.L19F"),          # not a listed codon: not qualifying
             ("hispanic-T01", "NRAS", "Missense_Mutation", "p.Q61K")]
    regimens = [("dated", 1, 30.0, "Fluorouracil, Irinotecan Hydrochloride, Leucovorin Calcium"),
                ("dated", 2, 400.0, "Investigational Drug, Trifluridine and Tipiracil"),
                ("dated", 3, None, "Oxaliplatin")]                           # start withheld
    reports = [("dated", 1, path(mmr=[(PMMR, 20)])), ("dated", 2, path(msi=[(syn.MSI_LABEL["MSS"], None)]))]
    return omop_db(cases, calls, regimens, reports, redacted={"censored_89"}, patients=patients)


def test_dates_are_the_diagnosis_anchor_plus_each_interval(hand):
    p = person(hand, "dated")
    assert p.year_of_birth == 1955
    assert p.observation_period_start_date == D(2015, 10, 9)               # July 1 + 100 days: the report
    assert p.observation_period_end_date == DX + dt.timedelta(days=1000)
    pid = int(p.person_id)
    assert hand.execute("SELECT death_date FROM cdm.death WHERE person_id = ?", [pid]).fetchall() == [(DX + dt.timedelta(days=1000),)]
    assert hand.execute("SELECT condition_start_date FROM cdm.condition_occurrence WHERE person_id = ?", [pid]).fetchall() == [(DX,)]


def test_a_report_before_diagnosis_starts_observation_at_diagnosis(hand):
    p = person(hand, "before_dx")
    assert p.observation_period_start_date == DX
    kras = hand.execute("SELECT measurement_date FROM cdm.measurement WHERE person_id = ? AND measurement_source_value = 'KRAS'",
                        [int(p.person_id)]).fetchall()
    assert kras == [(DX - dt.timedelta(days=5),)]                          # the test itself is dated where it happened


def test_censored_at_89_is_rounded_down_with_an_estimated_birth_year(hand):
    p = person(hand, "censored_89")
    assert p.year_of_birth == 1930                                         # 2015 + 0.5 - 85.5, rounded down
    assert p.observation_period_end_date == DX + dt.timedelta(days=1278)   # (89 - 85.5) x 365.25 = 1,278.4 days
    assert hand.execute("SELECT count(*) FROM cdm.death WHERE person_id = ?", [int(p.person_id)]).fetchall() == [(0,)]


@pytest.mark.parametrize("rid, gender, race, ethnicity, site", [
    ("dated", 8507, 8527, 38003564, 436635),       # Male, Non-Hispanic White; C18.7 (the default site)
    ("black", 8532, 8516, 38003564, 436635),       # "C187" without the dot
    ("hispanic", 0, 0, 38003563, 436635),          # "C18.7 Sigmoid colon"; race unknown, ethnicity known
    ("aaapi", 8507, 0, 0, 37168850),               # no single OMOP race; C26.9 isn't colorectal: "other"
    ("rectum", 8507, 8527, 38003564, 74582),
])
def test_people_and_their_diagnoses(hand, rid, gender, race, ethnicity, site):
    p = person(hand, rid)
    assert (p.gender_concept_id, p.race_concept_id, p.ethnicity_concept_id) == (gender, race, ethnicity)
    got = hand.execute("SELECT condition_concept_id FROM cdm.condition_occurrence WHERE person_id = ?",
                       [int(p.person_id)]).fetchall()
    assert got == [(site,)]


def test_genotype_measurements_follow_section_4a(hand):
    rows = hand.execute("""
        SELECT p.person_source_value, m.measurement_source_value, m.value_as_concept_id, m.value_source_value
        FROM cdm.measurement m JOIN cdm.person p USING (person_id)
        WHERE m.measurement_source_value IN ('KRAS', 'NRAS', 'BRAF V600E')""").fetchall()
    got = {(r, t): (v, s) for r, t, v, s in rows}
    detected, not_detected = 45877985, 45880296
    assert got[("dated", "KRAS")] == (detected, "p.G12D")
    assert got[("dated", "BRAF V600E")] == (detected, "p.V600E")
    assert got[("black", "KRAS")] == (not_detected, None)                  # p.L19F doesn't qualify
    assert got[("hispanic", "NRAS")] == (detected, "p.Q61K")
    assert len(rows) == 3 * 7


def test_stage_points_at_the_diagnosis(hand):
    rows = hand.execute("""SELECT m.measurement_concept_id, m.measurement_event_id = c.condition_occurrence_id,
                                  m.meas_event_field_concept_id
                           FROM cdm.measurement m JOIN cdm.condition_occurrence c USING (person_id)
                           WHERE m.measurement_source_value = 'Stage IV'""").fetchall()
    assert rows == [(1633308, True, 1147127)] * 7


def test_drugs_become_rxnorm_ingredients(hand):
    rows = hand.execute("""SELECT drug_source_value, drug_concept_id, drug_exposure_start_date, drug_exposure_end_date
                           FROM cdm.drug_exposure ORDER BY drug_exposure_id""").fetchall()
    assert [(s, c) for s, c, _, _ in rows] == [("Fluorouracil", 955632), ("Irinotecan Hydrochloride", 1367268),
                                               ("Leucovorin Calcium", 1388796), ("Investigational Drug", 0),
                                               ("Trifluridine and Tipiracil", 0)]
    assert {(d, e) for _, _, d, e in rows[:3]} == {(DX + dt.timedelta(days=30),) * 2}
    assert omop.left_out(hand)["regimens with a withheld start"] == 1      # the oxaliplatin regimen


def test_msi_mmr_results_on_their_own_dates(hand):
    rows = hand.execute("""SELECT measurement_source_value, value_as_concept_id, measurement_date FROM cdm.measurement
                           WHERE measurement_source_value IN ('MSI', 'MMR')""").fetchall()
    assert rows == [("MMR", 4008705, DX + dt.timedelta(days=20))]           # proficient = MMR proteins intact
    assert omop.left_out(hand)["MSI/MMR results with no date"] == 1


def test_a_patient_with_no_time_at_risk_gets_no_observation_period():
    cases = {"early_death": ([cancer("early_death", os_days=600.0)], [report("early_death", 1, 100.0)]),
             "long": ([cancer("long", os_days=2000.0)], [report("long", 1, 100.0)])}
    c = omop_db(cases, shift=design.TWO_YEARS)
    assert person(c, "early_death").observation_period_start_date is None
    assert person(c, "long").observation_period_start_date == DX + dt.timedelta(days=830)
    assert c.execute("SELECT count(*) FROM cdm.death").fetchall() == [(2,)]     # both deaths are still recorded
    assert all(n == 0 for n in omop.conformance(c).values())


def test_the_hand_made_tables_pass_every_check(hand):
    assert omop.conformance(hand) == dict.fromkeys(omop.CHECKS, 0)


@pytest.mark.parametrize("change, check", [
    ("INSERT INTO cdm.person SELECT * FROM cdm.person LIMIT 1", "person_id_unique"),
    ("UPDATE cdm.observation_period SET observation_period_end_date = observation_period_start_date - 1 "
     "WHERE person_id = 1", "observation_start_before_end"),
    ("UPDATE cdm.death SET death_date = death_date - 1", "death_ends_observation"),
    ("UPDATE cdm.drug_exposure SET drug_concept_id = 999 WHERE drug_exposure_id = 1", "concepts_from_the_map"),
    ("UPDATE cdm.drug_exposure SET drug_exposure_end_date = drug_exposure_start_date - 1 WHERE drug_exposure_id = 1",
     "drug_end_not_before_start"),
    ("UPDATE cdm.measurement SET measurement_event_id = 999 WHERE measurement_event_id IS NOT NULL",
     "stage_points_at_a_diagnosis"),
    ("UPDATE cdm.person SET year_of_birth = 1850 WHERE person_id = 1", "year_of_birth_plausible"),
    ("UPDATE cdm.drug_exposure SET drug_exposure_start_date = DATE '2030-01-01' WHERE drug_exposure_id = 1",
     "nothing_after_death"),
])
def test_each_check_catches_its_own_problem(change, check):
    cases = {"dated": ([cancer("dated")], [report("dated", 1, 100.0)])}
    c = omop_db(cases, regimens=[("dated", 1, 30.0, "Fluorouracil")])
    assert omop.conformance(c)[check] == 0
    c.execute(change)
    assert omop.conformance(c)[check] > 0


# ---- The made-up data ----
def test_the_fixture_maps_every_patient_and_passes_every_check(con):
    assert omop.conformance(con) == dict.fromkeys(omop.CHECKS, 0)
    n = lambda t: con.execute(f"SELECT count(*) FROM cdm.{t}").fetchall()[0][0]
    assert (n("person"), n("observation_period"), n("condition_occurrence")) == (658, 658, 658)
    assert n("death") == con.execute("SELECT sum(event) FROM analysis_cohort").fetchall()[0][0]
    assert omop.left_out(con)["patients with no year of diagnosis"] == 0


def test_the_fixtures_dates_reproduce_entry_and_exit(con):
    bad = con.execute("""
        SELECT count(*) FROM omop_base b JOIN cdm.observation_period o USING (person_id)
        WHERE o.observation_period_start_date - b.dx_date <> floor(b.entry_day)
           OR o.observation_period_end_date - b.dx_date <> floor(b.exit_day)""").fetchall()[0][0]
    assert bad == 0


def test_the_fixtures_genotype_tests_match_the_genotype_groups(con):
    got = dict(con.execute("""
        SELECT measurement_source_value, count(*) FROM cdm.measurement
        WHERE value_as_concept_id = 45877985 GROUP BY 1""").fetchall())
    groups = design.genotype_counts(con)
    assert got["KRAS"] + got["NRAS"] == groups["RAS-mutant"]               # no tumor here has both
    assert got["BRAF V600E"] == groups["BRAF V600E"] + 4                   # plus the 4 co-mutants


def test_the_fixtures_unmapped_values_are_the_expected_ones(con):
    u = omop.unmapped(con)
    assert set(u[u.field == "drug"].value) == {"Investigational Drug"}
    assert set(u[u.field == "gender"].value) <= {"Other intersex, disorders of sexual development/DSD", "Unknown"}
    assert set(u.field) <= {"drug", "gender", "race", "ethnicity"}         # every site, stage and test value is mapped


def test_the_diagnosis_comes_before_observation_except_for_reports_before_diagnosis(con):
    o = omop.outside_observation(con).set_index("table_name")
    entered_at_dx = con.execute("SELECT count(*) FROM analysis_cohort WHERE entry_day = 0").fetchall()[0][0]
    assert o.loc["condition_occurrence", "before_start"] == 658 - entered_at_dx
    assert o.loc["death", "before_start"] == 0 and o.loc["death", "after_end"] == 0
