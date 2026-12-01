"""Checks on the covariates (sql/04_covariates.sql, python/src/crcbpc/covariates.py)."""
import pandas as pd
import pytest

from crcbpc import cohort, covariates, db, design
from crcbpc import synthetic as syn
from test_cohort import cancer, hand_made_db, report

FIXTURE = syn.DEFAULT_OUT
EARLY, MIDDLE, LATE = covariates.YEAR_BANDS


def built(c, entry_shift_days=0):
    cohort.build_cohort(c)
    covariates.build_covariates(c)
    design.build_analysis_cohort(c, entry_shift_days)   # the year bands count the patients in the analysis
    return c


@pytest.fixture(scope="module")
def con():
    return built(db.load(FIXTURE))


# ---- Hand-made patients ----
# Each has one stage IV cancer at age 60 (unless given) and passes every cohort rule. Patient columns not
# given are MSK, born 1955, Male, so the year of diagnosis is floor(1955 + 0.5 + 60) = 2015. Unless given,
# the first report comes 100 days after diagnosis, and its sample was sequenced in 2015.
COVARIATE_CASES = {  # record_id: (patient columns, cancer columns, expected (sex, center, location, year, band))
    "plain":               ({}, {}, ("Male", "MSK", "Left colon", 2015, MIDDLE)),
    "year_2012":           ({"birth_year": 1952}, {}, ("Male", "MSK", "Left colon", 2012, EARLY)),
    "year_2013":           ({"birth_year": 1953}, {}, ("Male", "MSK", "Left colon", 2013, MIDDLE)),
    "year_2016":           ({"birth_year": 1956}, {}, ("Male", "MSK", "Left colon", 2016, LATE)),
    "year_2018":           ({"birth_year": 1958}, {}, ("Male", "MSK", "Left colon", 2018, LATE)),
    "year_2019":           ({"birth_year": 1959}, {}, ("Male", "MSK", "Left colon", 2019, None)),   # no band
    "half_year_adds_up":   ({}, {"age": 60.6}, ("Male", "MSK", "Left colon", 2016, LATE)),          # 1955.5 + 60.6
    # Birth year withheld: the year of sequencing + 0.5, minus the wait to the first report.
    "birth_year_withheld": ({"birth_year": None}, {}, ("Male", "MSK", "Left colon", 2015, MIDDLE)), # 2015.5 - 0.27
    "seq_wait_crosses_a_year": ({"birth_year": None}, {}, ("Male", "MSK", "Left colon", 2015, MIDDLE)),  # 2016.5 - 1.10
    "seq_year_space":      ({"birth_year": None}, {}, ("Male", "MSK", "Left colon", 2016, LATE)),     # " 2016 "
    "seq_year_withheld_too": ({"birth_year": None}, {}, ("Male", "MSK", "Left colon", None, None)),
    "seq_year_not_a_year": ({"birth_year": None}, {}, ("Male", "MSK", "Left colon", None, None)),     # "2016-05"
    "birth_year_comes_first": ({}, {}, ("Male", "MSK", "Left colon", 2015, MIDDLE)),                # sequenced 2017
    "female":              ({"naaccr_sex_code": "Female"}, {}, ("Female", "MSK", "Left colon", 2015, MIDDLE)),
    "sex_space":           ({"naaccr_sex_code": "Male "}, {}, ("Male", "MSK", "Left colon", 2015, MIDDLE)),
    "sex_other":           ({"naaccr_sex_code": "Other intersex, disorders of sexual development/DSD"}, {},
                            (None, "MSK", "Left colon", 2015, MIDDLE)),
    "sex_transsexual_nos": ({"naaccr_sex_code": "Transsexual NOS"}, {}, (None, "MSK", "Left colon", 2015, MIDDLE)),
    "sex_missing":         ({"naaccr_sex_code": None}, {}, (None, "MSK", "Left colon", 2015, MIDDLE)),
    "center_space":        ({"institution": " DFCI"}, {}, ("Male", "DFCI", "Left colon", 2015, MIDDLE)),
    "center_not_in_release": ({"institution": "UHN"}, {}, ("Male", None, "Left colon", 2015, MIDDLE)),
    "right_colon":         ({}, {"crc_type": "Right colon"}, ("Male", "MSK", "Right colon", 2015, MIDDLE)),
    "location_space":      ({}, {"crc_type": "Rectal "}, ("Male", "MSK", "Rectal", 2015, MIDDLE)),
    "location_other":      ({}, {"crc_type": "Other"}, ("Male", "MSK", "Other", 2015, MIDDLE)),
    "location_missing":    ({}, {"crc_type": None}, ("Male", "MSK", None, 2015, MIDDLE)),
}
REPORT_COLUMNS = {  # first-report columns that differ from day 100, sequenced in "2015"
    "seq_wait_crosses_a_year": {"day": 400.0, "seq_year": "2016"},
    "seq_year_space": {"seq_year": " 2016 "},
    "seq_year_withheld_too": {"seq_year": None},
    "seq_year_not_a_year": {"seq_year": "2016-05"},
    "birth_year_comes_first": {"seq_year": "2017"},
}
YEAR_SOURCES = {"plain": "birth year", "birth_year_withheld": "sequencing year",
                "seq_year_withheld_too": None, "birth_year_comes_first": "birth year"}


@pytest.fixture(scope="module")
def covariate_db():
    cases = {rid: ([cancer(rid, **c)], [report(rid, 1, **{"day": 100.0, **REPORT_COLUMNS.get(rid, {})})])
             for rid, (_, c, _) in COVARIATE_CASES.items()}
    cases["not_eligible"] = ([cancer("not_eligible", stage="Stage II")], [report("not_eligible", 1, 100.0)])
    c = hand_made_db(cases, patients={rid: p for rid, (p, _, _) in COVARIATE_CASES.items()})
    covariates.build_covariates(c)
    return c


@pytest.mark.parametrize("record_id", list(COVARIATE_CASES))
def test_covariates_on_hand_made_patients(covariate_db, record_id):
    got = covariate_db.execute("SELECT sex, center, location, dx_year, year_band FROM covariates WHERE record_id = ?",
                               [record_id]).fetchall()
    assert got == [COVARIATE_CASES[record_id][2]]


@pytest.mark.parametrize("record_id, source", YEAR_SOURCES.items())
def test_the_table_says_how_each_year_was_worked_out(covariate_db, record_id, source):
    got = covariate_db.execute("SELECT dx_year_source FROM covariates WHERE record_id = ?", [record_id]).fetchall()
    assert got == [(source,)]


def test_only_eligible_patients_get_a_row(covariate_db):
    assert {r for r, in covariate_db.execute("SELECT record_id FROM covariates").fetchall()} == set(COVARIATE_CASES)


# ---- The merge rule for small year bands (counts only) ----
@pytest.mark.parametrize("counts, expected", [
    ((100, 200, 300), {EARLY: EARLY, MIDDLE: MIDDLE, LATE: LATE}),                      # nothing small
    ((1, 319, 335), {EARLY: "2015 or earlier", MIDDLE: "2015 or earlier", LATE: LATE}),  # the fixture
    ((100, 200, 29), {EARLY: EARLY, MIDDLE: "2013-2018", LATE: "2013-2018"}),            # 29 is small, 30 isn't
    ((100, 200, 30), {EARLY: EARLY, MIDDLE: MIDDLE, LATE: LATE}),
    ((100, 10, 50), {EARLY: EARLY, MIDDLE: "2013-2018", LATE: "2013-2018"}),             # middle joins the smaller
    ((40, 10, 50), {EARLY: "2015 or earlier", MIDDLE: "2015 or earlier", LATE: LATE}),
    ((50, 10, 50), {EARLY: "2015 or earlier", MIDDLE: "2015 or earlier", LATE: LATE}),   # a tie: the earlier
])
def test_small_year_bands_merge_as_the_plan_says(counts, expected):
    assert covariates.merge_year_bands(dict(zip(covariates.YEAR_BANDS, counts))) == expected


@pytest.mark.parametrize("counts", [(5, 200, 10), (5, 20, 300)])
def test_a_single_year_band_is_refused(counts):
    """Both ends small; or an end joins a middle that is still small and then joins the other end."""
    with pytest.raises(ValueError):
        covariates.merge_year_bands(dict(zip(covariates.YEAR_BANDS, counts)))


# ---- On the fixture ----
def test_one_row_per_eligible_patient_with_their_genotype(con):
    rows = con.execute("""SELECT count(*), count(*) FILTER (WHERE v.genotype IS DISTINCT FROM c.genotype)
                          FROM covariates AS v JOIN cohort AS c USING (record_id)""").fetchall()[0]
    assert rows == (658, 0)


def year_errors(c, source):
    """Worked-out year minus true year, for the patients dated from `source`. The generator knows each
    true diagnosis date."""
    people = syn.make_people(syn.N_PATIENTS, syn.SEED)
    truth = dict(zip(people["record_id"], (syn.WINDOW_START + pd.to_timedelta(people["dx_day"], unit="D")).dt.year))
    rows = c.execute("SELECT record_id, dx_year FROM covariates WHERE dx_year_source = ?", [source]).fetchall()
    return pd.Series([year - truth[rid] for rid, year in rows])


def test_year_from_the_birth_year_is_right_to_within_a_year(con):
    """With the 0.5, the error is -1, 0 or +1, and as often late as early."""
    errors = year_errors(con, "birth year")
    assert len(errors) == 655 and set(errors) <= {-1, 0, 1}
    assert (errors == 0).mean() > 0.7
    assert abs((errors == 1).sum() - (errors == -1).sum()) <= 20


def test_year_from_the_sequencing_year_is_right_to_within_a_year():
    """Tried on all 658, as if every birth year were withheld. It is late more often than early: the BPC
    window ends on April 30, 2018, so a sample sequenced in 2018 was never sequenced at mid-year."""
    c = db.load(FIXTURE)
    c.execute("UPDATE raw_patient SET birth_year = NULL")
    cohort.build_cohort(c)
    covariates.build_covariates(c)
    errors = year_errors(c, "sequencing year")
    assert len(errors) == 658 and set(errors) <= {-1, 0, 1}
    assert (errors == 0).mean() > 0.7


def test_the_patients_censored_at_89_are_dated_from_the_sequencing_year(con):
    """Their birth year is withheld under the privacy rule. Without the sequencing year they would have no
    year, and complete case would drop them."""
    by_sequencing = {r for r, in con.execute("SELECT record_id FROM covariates WHERE dx_year_source = 'sequencing year'").fetchall()}
    at_89 = {r for r, in con.execute("SELECT record_id FROM cohort WHERE excluded_at IS NULL AND f_censored_at_89").fetchall()}
    assert by_sequencing == at_89 and len(by_sequencing) == 3
    assert covariates.year_source_counts(con) == {"birth year": 655, "sequencing year": 3, "no year": 0}


def test_missing_covariates_and_the_rule_they_set(con):
    missing = covariates.missing_counts(con).set_index("covariate")["missing"].to_dict()
    assert missing == {"age_dx": 0, "sex": 1, "center": 0, "location": 0, "year_band": 0, "any": 1}
    assert covariates.missing_data_rule(con) == "complete case"                    # 1 of 658: 0.2%
    assert covariates.missing_data_rule(con, limit=0.001) == "multiple imputation"


def test_year_bands_on_the_fixture(con):
    counts = covariates.year_band_counts(con)
    assert counts == {EARLY: 1, MIDDLE: 319, LATE: 337}     # complete case: the patient with no sex isn't in the model
    assert covariates.year_band_counts(con, "multiple imputation") == {EARLY: 1, MIDDLE: 320, LATE: 337}
    assert covariates.merge_year_bands(counts)[EARLY] == "2015 or earlier"


def test_year_bands_count_only_the_patients_in_the_model():
    """Plan section 4c: the bands are merged from the patients in the primary pass 3a model, so a patient
    out of the analysis (after D2, say) isn't counted."""
    c = built(db.load(FIXTURE))
    one = c.execute("SELECT min(v.record_id) FROM covariates AS v WHERE v.year_band = ?", [LATE]).fetchone()[0]
    c.execute("UPDATE analysis_cohort SET in_analysis = FALSE WHERE record_id = ?", [one])
    assert covariates.year_band_counts(c) == {EARLY: 1, MIDDLE: 319, LATE: 336}


def test_covariates_match_a_separate_derivation_in_pandas(con):
    pt = pd.read_csv(FIXTURE / "patient_level_dataset.csv")
    ca = pd.read_csv(FIXTURE / "cancer_level_dataset_index.csv")
    cpt = pd.read_csv(FIXTURE / "cancer_panel_test_level_dataset.csv", dtype={"cpt_seq_date": str})
    first = con.execute("SELECT record_id, ca_seq, cpt_number FROM first_report").df()
    rep = first.merge(cpt, on=["record_id", "ca_seq", "cpt_number"]).set_index("record_id")
    eligible = [r for r, in con.execute("SELECT record_id FROM cohort WHERE excluded_at IS NULL").fetchall()]
    d = pt.merge(ca, on="record_id").set_index("record_id").loc[eligible]
    d = d.join(rep[["cpt_seq_date", "dx_cpt_rep_days"]])
    from_birth = d["birth_year"] + 0.5 + d["dob_ca_dx_days"] / 365.25
    from_sequencing = pd.to_numeric(d["cpt_seq_date"].str.strip(), errors="coerce") + 0.5 - d["dx_cpt_rep_days"] / 365.25
    exact = from_birth.where(d["birth_year"].notna(), from_sequencing)
    year = exact.apply(lambda y: None if pd.isna(y) else int(y // 1))
    band = year.map(lambda y: None if y is None else EARLY if y <= 2012 else MIDDLE if y <= 2015 else LATE if y <= 2018 else None)
    sex = d["naaccr_sex_code"].str.strip().where(d["naaccr_sex_code"].str.strip().isin(["Male", "Female"]))
    sql = con.execute("SELECT record_id, sex, location, dx_year, year_band FROM covariates").df().set_index("record_id").loc[eligible]
    assert sql["dx_year"].astype("Int64").tolist() == pd.array(year.tolist(), dtype="Int64").tolist()
    assert sql["year_band"].tolist() == band.tolist()
    assert sql["sex"].fillna("-").tolist() == sex.fillna("-").tolist()
    assert sql["location"].tolist() == d["crc_type"].str.strip().tolist()


def test_the_model_plan_holds_both_decisions(con):
    """What python -m crcbpc.design saves for the adjusted models in R: both made from counts alone."""
    assert covariates.model_plan(con) == {
        "missing_data_rule": "complete case",
        "year_bands": {"2012 or earlier": "2015 or earlier", "2013-2015": "2015 or earlier", "2016-2018": "2016-2018"}}


def test_the_model_plan_asks_for_imputation_when_more_than_5_percent_are_missing():
    c = db.load(FIXTURE)
    c.execute("UPDATE raw_patient SET naaccr_sex_code = NULL WHERE hash(record_id) % 10 = 0")   # about 10%
    assert covariates.model_plan(built(c))["missing_data_rule"] == "multiple imputation"
