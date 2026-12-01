"""Checks on the cohort rules (sql/02_cohort_rules.sql) and the flow counts (python/src/crcbpc/cohort.py)."""
import re

import duckdb
import pandas as pd
import pytest

from crcbpc import cohort, db
from crcbpc import synthetic as syn

FIXTURE = syn.DEFAULT_OUT


@pytest.fixture(scope="module")
def con():
    c = db.load(FIXTURE)
    cohort.build_cohort(c)
    return c


# ---- Hand-made patients: one per situation each rule must handle ----
DOB_DX = 60 * 365.25        # a hand-made report's days from birth assume diagnosis at age 60


def cancer(record_id, ca_seq=0, index="Yes", stage="Stage IV", histology="Adenocarcinoma", age=60.0, site="C18.7",
           os_days=1000.0, os_status=1, crc_type="Left colon"):
    """One cancer. Unless given, it passes every rule, and the patient died 1,000 days after diagnosis."""
    dob_dx = None if age is None else age * 365.25
    return (record_id, ca_seq, index, stage, histology, age, site, os_days, os_status, dob_dx, crc_type)


def report(record_id, cpt_number, day, panel="P8", ca_seq=0, n_ca_seq=1, post_death=0, post_last_alive=0,
           sample_type="Primary tumor", seq_year="2015"):
    """One sequencing report. Its sample ID is the patient's ID plus the test number. The year of
    sequencing is text, as in the release."""
    dob_report = None if day is None else DOB_DX + day
    months = None if day is None else day / (365.25 / 12)
    return (record_id, ca_seq, cpt_number, n_ca_seq, day, panel, f"{record_id}-T{cpt_number:02d}",
            post_death, post_last_alive, dob_report, months, sample_type, seq_year)


RAS_BRAF = ["KRAS", "NRAS", "BRAF"]
HAND_MADE_PANELS = {  # made-up panels: name, genes read
    "P8": RAS_BRAF + [f"GENE{i}" for i in range(4, 9)],      # 8 genes
    "P10": RAS_BRAF + [f"GENE{i}" for i in range(4, 11)],    # 10 genes
    "NO_NRAS": ["KRAS", "BRAF"],
    "NO_BRAF": ["KRAS", "NRAS"],
}


PATIENT_DEFAULTS = {"institution": "MSK", "birth_year": 1955, "naaccr_sex_code": "Male",
                    "race_ethnicity": "Non-Hispanic White"}


def hand_made_db(cases, redacted=frozenset(), calls=(), patients=None):
    """A tiny database holding only the columns the rules read.

    cases: {record_id: (cancer rows, report rows)}. redacted: the record_ids whose redacted flag is "Yes".
    calls: mutation calls as (sample ID, gene, variant class, protein change).
    patients: {record_id: {column: value}} for patient columns that differ from PATIENT_DEFAULTS."""
    c = duckdb.connect()
    c.execute("""CREATE TABLE raw_patient (record_id VARCHAR, redacted VARCHAR, institution VARCHAR, birth_year INTEGER,
                 naaccr_sex_code VARCHAR, race_ethnicity VARCHAR)""")
    c.executemany("INSERT INTO raw_patient VALUES (?, ?, ?, ?, ?, ?)",
                  [(rid, "Yes" if rid in redacted else "No", *({**PATIENT_DEFAULTS, **(patients or {}).get(rid, {})}).values())
                   for rid in cases])
    c.execute("""CREATE TABLE raw_cancer (record_id VARCHAR, ca_seq INTEGER, redcap_ca_index VARCHAR, stage_dx VARCHAR,
                 ca_hist_adeno_squamous VARCHAR, age_dx DOUBLE, ca_d_site VARCHAR, tt_os_dx_days DOUBLE,
                 os_dx_status INTEGER, dob_ca_dx_days DOUBLE, crc_type VARCHAR)""")
    c.executemany("INSERT INTO raw_cancer VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                  [r for cancers, _ in cases.values() for r in cancers])
    c.execute("""CREATE TABLE raw_report (record_id VARCHAR, ca_seq INTEGER, cpt_number INTEGER, cpt_n_ca_seq INTEGER,
                 dx_cpt_rep_days DOUBLE, cpt_seq_assay_id VARCHAR, cpt_genie_sample_id VARCHAR,
                 cpt_report_post_death INTEGER, cpt_report_post_last_alive INTEGER, dob_cpt_report_days DOUBLE,
                 dx_cpt_rep_mos DOUBLE, sample_type VARCHAR, cpt_seq_date VARCHAR)""")
    c.executemany("INSERT INTO raw_report VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                  [r for _, reports in cases.values() for r in reports])
    c.execute("CREATE TABLE raw_panel_gene (panel VARCHAR, gene VARCHAR)")
    c.executemany("INSERT INTO raw_panel_gene VALUES (?, ?)",
                  [(panel, gene) for panel, genes in HAND_MADE_PANELS.items() for gene in genes])
    c.execute("""CREATE TABLE raw_mutation (Tumor_Sample_Barcode VARCHAR, Hugo_Symbol VARCHAR,
                 Variant_Classification VARCHAR, HGVSp_Short VARCHAR)""")
    if calls:
        c.executemany("INSERT INTO raw_mutation VALUES (?, ?, ?, ?)", list(calls))
    cohort.build_cohort(c)
    return c


CASES = {  # record_id: (its cancer rows, the step it should be excluded at; None = eligible)
    "ok": ([cancer("ok")], None),
    "two_cancers": ([cancer("two_cancers", 1, stage="Stage II"), cancer("two_cancers", 2)], "stage_iv"),
    "not_index": ([cancer("not_index", index="No")], "index_cancer"),
    "no_cancer": ([], "index_cancer"),
    "stage_space": ([cancer("stage_space", stage="Stage IV ")], None),
    "stage_missing": ([cancer("stage_missing", stage=None)], "stage_iv"),
    "squamous_space": ([cancer("squamous_space", histology="Squamous cell ")], "histology"),
    "sarcoma": ([cancer("sarcoma", histology="Sarcoma")], "histology"),
    "histology_missing": ([cancer("histology_missing", histology=None)], None),
    "age_17": ([cancer("age_17", age=17.0)], "age_18"),
    "age_missing": ([cancer("age_missing", age=None)], "entry_known"),  # passes the age rule; the entry rule takes it
    "appendix_dot": ([cancer("appendix_dot", site="C18.1")], "not_appendix"),
    "appendix_no_dot": ([cancer("appendix_no_dot", site="C181")], "not_appendix"),
    "appendix_text": ([cancer("appendix_text", site="c18.1 Appendix")], "not_appendix"),
    "cecum": ([cancer("cecum", site="C18.0")], None),
    "site_missing": ([cancer("site_missing", site=None)], None),
    "two_failures": ([cancer("two_failures", stage="Stage II", histology="Squamous cell")], "stage_iv"),
}


@pytest.fixture(scope="module")
def hand_made():
    """Each cancer gets one ordinary report, so only the rule being tested can fail."""
    c = hand_made_db({rid: (cancers, [report(rid, i, 30.0, ca_seq=row[1]) for i, row in enumerate(cancers, start=1)])
                      for rid, (cancers, _) in CASES.items()})
    return dict(c.execute("SELECT record_id, excluded_at FROM cohort").fetchall())


@pytest.mark.parametrize("record_id", list(CASES))
def test_each_rule_on_hand_made_patients(hand_made, record_id):
    assert hand_made[record_id] == CASES[record_id][1]


# ---- Hand-made patients for the first-report rule ----
# Every cancer is stage IV and passes the rules above. A report is (cpt_number, day, panel, ca_seq, cpt_n_ca_seq),
# with panel "P8", ca_seq 0 and cpt_n_ca_seq 1 unless given. None for a day means the time is withheld.
REPORT_CASES = {  # record_id: (its cancers' ca_seq, its reports, the cpt_number chosen as first, the step excluded at)
    "one_report":            ([0], [(1, 50)], 1, None),
    "earlier_wins":          ([0], [(1, 400), (2, 50)], 2, None),               # the date decides, not the number
    "same_day_bigger_panel": ([0], [(1, 50, "P8"), (2, 50, "P10")], 2, None),
    "date_beats_panel":      ([0], [(1, 50, "P8"), (2, 60, "P10")], 1, None),
    "same_day_same_panel":   ([0], [(3, 50, "P10"), (2, 50, "P10")], 2, None),   # listed out of order on purpose
    "before_diagnosis":      ([0], [(1, 100), (2, -20)], 2, None),               # enters at day 0, flagged
    "time_withheld_and_known": ([0], [(1, None, "P10"), (2, 400)], 2, None),     # flagged: unranked_report
    "time_withheld_only":    ([0], [(1, None)], 1, "entry_known"),               # chosen, but its time is unknown
    "panel_without_file":    ([0], [(1, 50, "NO-FILE"), (2, 50, "P8")], 2, None),
    "other_cancer_earlier":  ([0, 1], [(1, 10, "P8", 1), (2, 300, "P8", 0)], 2, None),
    "no_report":             ([0], [], None, "has_report"),
    "other_cancer_only":     ([0, 1], [(1, 10, "P8", 1)], None, "has_report"),
    "two_cancer_test_two_rows": ([0, 1], [(1, 50, "P8", 0, 2), (1, 50, "P8", 1, 2)], 1, None),   # flagged
    "two_cancer_test_one_row":  ([0], [(1, 50, "P8", 0, 2)], 1, None),                          # flagged
}
FLAGGED = {"multi_cancer_test": {"two_cancer_test_two_rows", "two_cancer_test_one_row"},
           "unranked_report": {"time_withheld_and_known"}}


@pytest.fixture(scope="module")
def report_db():
    return hand_made_db({rid: ([cancer(rid, s) for s in seqs], [report(rid, *r) for r in reports])
                         for rid, (seqs, reports, _, _) in REPORT_CASES.items()})


@pytest.mark.parametrize("record_id", list(REPORT_CASES))
def test_first_report_on_hand_made_patients(report_db, record_id):
    _, _, first, excluded_at = REPORT_CASES[record_id]
    chosen = [n for n, in report_db.execute("SELECT cpt_number FROM first_report WHERE record_id = ?", [record_id]).fetchall()]
    assert chosen == ([] if first is None else [first])          # at most one first report, never two
    assert report_db.execute("SELECT excluded_at FROM cohort WHERE record_id = ?", [record_id]).fetchall()[0][0] == excluded_at


def test_flags_on_hand_made_patients(report_db):
    for name, expected in FLAGGED.items():
        assert {rid for rid, in report_db.execute(f"SELECT record_id FROM cohort WHERE f_{name}").fetchall()} == expected, name


# ---- Hand-made patients for entry and exit ----
# One stage IV cancer and one report each. Unless given: age 60, died on day 1,000, report on day 100,
# BPC's after-death flags 0, and redacted "No". None means withheld or missing.
FOLLOW_CASES = {  # record_id: (cancer fields, report fields, redacted?, step excluded at, (entry, exit, event) if kept)
    "plain":                    ({}, {}, False, None, (100, 1000, 1)),
    "report_before_dx":         ({}, {"day": -20}, False, None, (0, 1000, 1)),                  # flagged
    "report_on_dx_day":         ({}, {"day": 0}, False, None, (0, 1000, 1)),
    "report_time_withheld":     ({}, {"day": None}, False, "entry_known", None),
    "age_withheld":             ({"age": None, "os_days": None, "os_status": None}, {}, True, "entry_known", None),
    "censored_at_89":           ({"age": 85, "os_days": None, "os_status": None}, {}, True, None, (100, 4 * 365.25, 0)),
    "age_89_report_too_late":   ({"age": 89, "os_days": None, "os_status": None}, {"day": 282}, True,
                                 "entry_before_exit", None),                                      # censored at day 0
    "survival_missing_not_redacted": ({"os_days": None, "os_status": None}, {}, False, "exit_known", None),
    "status_missing":           ({"os_status": None}, {}, False, "exit_known", None),
    "redacted_survival_known":  ({"age": 70}, {}, True, None, (100, 1000, 1)),                  # no age-89 rule needed
    "report_after_death":       ({}, {"day": 1200, "post_death": 1, "post_last_alive": 1}, False, "entry_before_exit", None),
    "report_on_last_alive_day": ({"os_status": 0}, {"day": 1000, "post_last_alive": 1}, False, "entry_before_exit", None),
    "flag_alone_excludes":      ({}, {"day": 990, "post_death": 1}, False, "entry_before_exit", None),
    "flags_missing_times_decide": ({}, {"day": 1200, "post_death": None, "post_last_alive": None}, False,
                                   "entry_before_exit", None),
    "died_on_day_0":            ({"os_days": 0}, {"day": -5}, False, "entry_before_exit", None),  # entry 0 = exit 0
}
FOLLOW_FLAGGED = {"entry_before_dx": {"report_before_dx", "died_on_day_0"},
                  "censored_at_89": {"censored_at_89", "age_89_report_too_late"}}


@pytest.fixture(scope="module")
def follow_db():
    cases = {rid: ([cancer(rid, **c)], [report(rid, 1, **{"day": 100.0, **r})])
             for rid, (c, r, _, _, _) in FOLLOW_CASES.items()}
    return hand_made_db(cases, redacted={rid for rid, case in FOLLOW_CASES.items() if case[2]})


@pytest.mark.parametrize("record_id", list(FOLLOW_CASES))
def test_entry_and_exit_on_hand_made_patients(follow_db, record_id):
    *_, excluded_at, times = FOLLOW_CASES[record_id]
    assert follow_db.execute("SELECT excluded_at FROM cohort WHERE record_id = ?", [record_id]).fetchall()[0][0] == excluded_at
    if times is not None:
        got = follow_db.execute("SELECT entry_day, exit_day, event FROM follow_up WHERE record_id = ?", [record_id]).fetchall()
        assert got == [pytest.approx(times)]


def test_entry_flags_on_hand_made_patients(follow_db):
    for name, expected in FOLLOW_FLAGGED.items():
        assert {rid for rid, in follow_db.execute(f"SELECT record_id FROM cohort WHERE f_{name}").fetchall()} == expected, name


# ---- Hand-made patients for the genotype rule ----
# One stage IV cancer each, passing every earlier rule. A report is (cpt_number, day, panel); its sample ID is
# "<record_id>-T0<cpt_number>". A call is (cpt_number of the sample, gene, variant class, protein change).
ONE_P8 = [(1, 100.0, "P8")]
MISSENSE, DEL, INS = "Missense_Mutation", "In_Frame_Del", "In_Frame_Ins"
GENOTYPE_CASES = {  # record_id: (reports, calls, genotype expected; None = not assignable, so excluded)
    "no_calls":             (ONE_P8, [], "Wild type"),                        # kept by the LEFT joins
    "kras_g12d":            (ONE_P8, [(1, "KRAS", MISSENSE, "p.G12D")], "RAS-mutant"),
    "kras_g13d":            (ONE_P8, [(1, "KRAS", MISSENSE, "p.G13D")], "RAS-mutant"),
    "kras_a59t":            (ONE_P8, [(1, "KRAS", MISSENSE, "p.A59T")], "RAS-mutant"),
    "nras_q61k":            (ONE_P8, [(1, "NRAS", MISSENSE, "p.Q61K")], "RAS-mutant"),
    "kras_k117n":           (ONE_P8, [(1, "KRAS", MISSENSE, "p.K117N")], "RAS-mutant"),
    "kras_a146t":           (ONE_P8, [(1, "KRAS", MISSENSE, "p.A146T")], "RAS-mutant"),
    "kras_codon_19":        (ONE_P8, [(1, "KRAS", MISSENSE, "p.L19F")], "Wild type"),       # not a listed codon
    "kras_codon_135":       (ONE_P8, [(1, "KRAS", MISSENSE, "p.R135T")], "Wild type"),      # "135" contains "13"
    "kras_silent_codon_12": (ONE_P8, [(1, "KRAS", "Silent", "p.G12=")], "Wild type"),       # class not counted
    "deletion_spans_12":    (ONE_P8, [(1, "KRAS", DEL, "p.A11_G12del")], "RAS-mutant"),     # starts at 11, ends at 12
    "insertion_12_13":      (ONE_P8, [(1, "KRAS", INS, "p.G12_G13insA")], "RAS-mutant"),
    "deletion_next_to_61":  (ONE_P8, [(1, "KRAS", DEL, "p.E62_E63del")], "Wild type"),      # 62 to 63: misses 61
    "braf_v600e":           (ONE_P8, [(1, "BRAF", MISSENSE, "p.V600E")], "BRAF V600E"),
    "braf_v600e_space":     (ONE_P8, [(1, "BRAF", MISSENSE, "p.V600E ")], "BRAF V600E"),    # trailing space
    "braf_other":           (ONE_P8, [(1, "BRAF", MISSENSE, "p.K601E")], "Wild type"),      # stays wild type
    "co_mutant":            (ONE_P8, [(1, "KRAS", MISSENSE, "p.G12D"), (1, "BRAF", MISSENSE, "p.V600E")],
                             "RAS-mutant"),                                               # RAS first; flagged
    "no_nras_on_panel":     ([(1, 100.0, "NO_NRAS")], [], None),
    "no_nras_kras_found":   ([(1, 100.0, "NO_NRAS")], [(1, "KRAS", MISSENSE, "p.G12D")], None),  # the panel decides
    "no_braf_on_panel":     ([(1, 100.0, "NO_BRAF")], [], None),
    "panel_without_file":   ([(1, 100.0, "NO-FILE")], [], None),
    "kras_on_later_sample": ([(1, 100.0, "P8"), (2, 400.0, "P8")], [(2, "KRAS", MISSENSE, "p.G12D")],
                             "Wild type"),                                                # only the first sample counts
}


@pytest.fixture(scope="module")
def genotype_db():
    cases = {rid: ([cancer(rid)], [report(rid, n, day, panel) for n, day, panel in reports])
             for rid, (reports, _, _) in GENOTYPE_CASES.items()}
    calls = [(f"{rid}-T{n:02d}", *call) for rid, (_, rid_calls, _) in GENOTYPE_CASES.items() for n, *call in rid_calls]
    return hand_made_db(cases, calls=calls)


@pytest.mark.parametrize("record_id", list(GENOTYPE_CASES))
def test_genotype_on_hand_made_patients(genotype_db, record_id):
    expected = GENOTYPE_CASES[record_id][2]
    got = genotype_db.execute("SELECT genotype, excluded_at FROM cohort WHERE record_id = ?", [record_id]).fetchall()
    assert got == [(expected, None if expected else "genotype_assignable")]


def test_co_mutant_flag_on_hand_made_patients(genotype_db):
    assert {rid for rid, in genotype_db.execute("SELECT record_id FROM cohort WHERE f_co_mutant").fetchall()} == {"co_mutant"}


# ---- The rules on the fixture ----
def test_no_rule_or_flag_is_ever_null(con):
    rules = [c for c, _ in con.execute("SELECT column_name, column_type FROM (DESCRIBE cohort_rules)").fetchall()
             if c.startswith(("r_", "f_"))]
    nulls = con.execute("SELECT " + ", ".join(f"count(*) FILTER (WHERE {r} IS NULL)" for r in rules)
                        + " FROM cohort_rules").fetchall()[0]
    assert dict(zip(rules, nulls)) == dict.fromkeys(rules, 0)


def test_steps_table_and_case_list_name_the_same_rules_in_the_same_order(con):
    sql = cohort.COHORT_SQL.read_text(encoding="utf-8")
    in_case = re.findall(r"THEN '(\w+)'", sql)
    in_table = [n for n, in con.execute("SELECT name FROM cohort_steps ORDER BY step").fetchall()]
    assert in_case == in_table
    columns = {c for c, _ in con.execute("SELECT column_name, column_type FROM (DESCRIBE cohort_rules)").fetchall()}
    assert {f"r_{n}" for n in in_table} == {c for c in columns if c.startswith("r_")}


def test_flags_table_names_every_flag_column(con):
    in_table = {n for n, in con.execute("SELECT name FROM cohort_flags").fetchall()}
    columns = {c for c, _ in con.execute("SELECT column_name, column_type FROM (DESCRIBE cohort_rules)").fetchall()}
    assert {f"f_{n}" for n in in_table} == {c for c in columns if c.startswith("f_")}


def test_one_first_report_per_patient(con):
    rows, patients = con.execute("SELECT count(*), count(DISTINCT record_id) FROM first_report").fetchall()[0]
    assert rows == patients == 1500


def test_first_report_day_matches_the_truth(con):
    """The generator knows each patient's real first report day, so the rule must find it. Where another
    report's time is withheld, the rule can't tell which came first: those patients are flagged, and the
    report chosen is never earlier than the truth."""
    rows = con.execute("""
        SELECT f.dx_cpt_rep_days, t.true_first_report_day, c.f_unranked_report
        FROM first_report AS f
        JOIN raw_truth AS t USING (record_id)
        JOIN cohort AS c USING (record_id)
        WHERE f.dx_cpt_rep_days IS NOT NULL""").fetchall()
    assert all(day == truth for day, truth, flagged in rows if not flagged)
    assert all(day >= truth for day, truth, flagged in rows if flagged)
    assert any(day > truth for day, truth, flagged in rows if flagged)    # the case the flag exists for


# The same choices made again in pandas, straight from the files. Two separate versions agreeing is
# much stronger evidence than one version passing its own checks.
def pandas_index_cancers():
    ca = pd.read_csv(FIXTURE / "cancer_level_dataset_index.csv")
    return ca[ca["redcap_ca_index"].str.strip() == "Yes"].sort_values("ca_seq").drop_duplicates("record_id")


def pandas_first_reports():
    rep = pd.read_csv(FIXTURE / "cancer_panel_test_level_dataset.csv").merge(pandas_index_cancers()[["record_id", "ca_seq"]])
    sizes = {name: len(set(genes)) for name, genes in map(db.read_panel_file, FIXTURE.glob(db.PANEL_FILES))}
    rep["n_genes"] = rep["cpt_seq_assay_id"].map(sizes)
    return (rep.sort_values(["record_id", "dx_cpt_rep_days", "n_genes", "cpt_number"],
                            ascending=[True, True, False, True], na_position="last")
            .drop_duplicates("record_id"))


def test_first_report_matches_a_separate_choice_in_pandas(con):
    first = pandas_first_reports()
    sql = con.execute("SELECT record_id, cpt_genie_sample_id FROM first_report").fetchall()
    assert dict(zip(first["record_id"], first["cpt_genie_sample_id"])) == dict(sql)


def test_flag_counts_on_the_fixture(con):
    f = cohort.flags(con)
    assert dict(zip(f["name"], f["patients"])) == {"multi_cancer_test": 0, "unranked_report": 1,   # GENIE-DFCI-S00869
                                                   "entry_before_dx": 6, "censored_at_89": 3, "co_mutant": 4}


def test_a_withheld_report_time_never_becomes_an_entry_time(con):
    """The greatest(x, 0) trap: a blank report time must stay a blank entry, not become day 0."""
    assert con.execute("""SELECT count(*) FROM follow_up JOIN first_report USING (record_id)
                          WHERE dx_cpt_rep_days IS NULL AND entry_day IS NOT NULL""").fetchall()[0][0] == 0


def test_every_eligible_patient_enters_before_they_exit(con):
    """A first look at design check D4: complete follow-up, entry at day 0 or later, and entry before exit."""
    rows = con.execute("""SELECT u.entry_day, u.exit_day, u.event FROM cohort AS c JOIN follow_up AS u USING (record_id)
                          WHERE c.excluded_at IS NULL""").fetchall()
    assert len(rows) == 658
    assert all(entry is not None and exit_ is not None and event in (0, 1) for entry, exit_, event in rows)
    assert all(0 <= entry < exit_ for entry, exit_, _ in rows)


def test_exit_matches_the_truth(con):
    """The generator knows each patient's true death day. A death is at exactly that day; a censoring, including
    one at age 89, is always before it."""
    rows = con.execute("""SELECT u.exit_day, u.event, t.true_death_day FROM follow_up AS u JOIN raw_truth AS t USING (record_id)
                          WHERE u.exit_day IS NOT NULL""").fetchall()
    assert all(exit_ == death for exit_, event, death in rows if event == 1)
    assert all(exit_ < death for exit_, event, death in rows if event == 0)


def test_genotype_matches_the_truth(con):
    """The generator knows each tumor's true group. On a panel that reads KRAS, NRAS and BRAF every true
    mutation is called, so every assigned group must be right, including the samples with no calls."""
    rows = con.execute("""SELECT g.genotype, t.true_group FROM genotype AS g JOIN raw_truth AS t USING (record_id)
                          WHERE g.genotype IS NOT NULL""").fetchall()
    assert len(rows) > 0 and all(group == truth for group, truth in rows)


def test_samples_with_no_calls_are_kept_as_wild_type(con):
    """The inner-join trap: a first sample with no calls at all must stay in, as wild type."""
    rows = con.execute("""SELECT c.genotype FROM cohort AS c
                          WHERE c.excluded_at IS NULL
                            AND NOT EXISTS (SELECT 1 FROM raw_mutation AS m WHERE m.Tumor_Sample_Barcode = c.cpt_genie_sample_id)
                       """).fetchall()
    assert len(rows) == 14 and {g for g, in rows} == {"Wild type"}


def pandas_genotypes():
    """Plan section 4a again, in pandas, from the files: {record_id: group, or None if not assignable}."""
    first = pandas_first_reports()
    genes = dict(map(db.read_panel_file, FIXTURE.glob(db.PANEL_FILES)))
    full = {panel for panel, g in genes.items() if {"KRAS", "NRAS", "BRAF"} <= set(g)}
    maf = pd.read_csv(FIXTURE / "data_mutations_extended.txt", sep="\t")
    change = maf["HGVSp_Short"].str.strip()
    span = change.str.extract(r"^p\.[A-Z*](\d+)(?:_[A-Z*](\d+))?").astype(float)    # one pattern, optional end
    start, end = span[0], span[1].fillna(span[0])
    listed = pd.concat([(start <= k) & (k <= end) for k in (12, 13, 59, 61, 117, 146)], axis=1).any(axis=1)
    ras = (maf["Hugo_Symbol"].isin(["KRAS", "NRAS"]) & listed
           & maf["Variant_Classification"].isin(["Missense_Mutation", "In_Frame_Del", "In_Frame_Ins"]))
    v600e = (maf["Hugo_Symbol"] == "BRAF") & (change == "p.V600E")
    ras_samples, v600e_samples = set(maf.loc[ras, "Tumor_Sample_Barcode"]), set(maf.loc[v600e, "Tumor_Sample_Barcode"])

    def group(sample, panel):
        if panel not in full:
            return None
        if sample in ras_samples:
            return "RAS-mutant"
        return "BRAF V600E" if sample in v600e_samples else "Wild type"

    return {r.record_id: group(r.cpt_genie_sample_id, r.cpt_seq_assay_id) for r in first.itertuples()}


def test_genotype_matches_a_separate_assignment_in_pandas(con):
    sql = dict(con.execute("SELECT record_id, genotype FROM genotype").fetchall())
    assert sql == pandas_genotypes()


def test_flow_adds_up(con):
    f = cohort.flow(con)
    assert f.loc[0, "remaining"] == 1500
    assert f["excluded"].sum() + f["remaining"].iloc[-1] == 1500
    assert (f["remaining"].diff().dropna() <= 0).all()
    eligible = con.execute("SELECT count(*) FROM cohort WHERE excluded_at IS NULL").fetchall()[0][0]
    assert f["remaining"].iloc[-1] == eligible


def test_flow_matches_a_separate_count_in_pandas(con):
    """The same rules written again in pandas, from the files, must give the same counts."""
    first = pandas_first_reports()[["record_id", "dx_cpt_rep_days", "cpt_report_post_death", "cpt_report_post_last_alive"]]
    groups = pandas_genotypes()
    pt = (pd.read_csv(FIXTURE / "patient_level_dataset.csv")[["record_id", "redacted"]]
          .merge(pandas_index_cancers(), on="record_id", how="left")
          .merge(first.assign(has_report=True), on="record_id", how="left"))
    pt["genotype"] = pt["record_id"].map(groups)
    at_89 = (pt["redacted"].str.strip() == "Yes") & pt["tt_os_dx_days"].isna() & pt["age_dx"].notna()
    pt["entry"] = pt["dx_cpt_rep_days"].clip(lower=0)              # pandas' clip keeps a blank blank
    pt["exit"] = pt["tt_os_dx_days"].mask(at_89, (89 - pt["age_dx"]) * 365.25)
    pt["event"] = pt["os_dx_status"].mask(at_89, 0)
    remaining, counts = pt, []
    for keep in [
        lambda d: d["ca_seq"].notna(),
        lambda d: d["stage_dx"].str.strip() == "Stage IV",
        lambda d: ~d["ca_hist_adeno_squamous"].str.strip().isin(["Squamous cell", "Small cell carcinoma", "Sarcoma"]),
        lambda d: d["age_dx"].isna() | (d["age_dx"] >= 18),
        lambda d: ~d["ca_d_site"].fillna("").str.upper().str.replace(r"[^A-Z0-9]", "", regex=True).str.startswith("C181"),
        lambda d: d["has_report"].notna(),
        lambda d: d["dx_cpt_rep_days"].notna() & d["age_dx"].notna(),
        lambda d: d["exit"].notna() & d["event"].notna(),
        lambda d: ~((d["cpt_report_post_death"] == 1) | (d["cpt_report_post_last_alive"] == 1)) & (d["entry"] < d["exit"]),
        lambda d: d["genotype"].notna(),
    ]:
        passed = keep(remaining).fillna(False).astype(bool)
        counts.append(int((~passed).sum()))
        remaining = remaining[passed]
    assert counts == cohort.flow(con)["excluded"].iloc[1:].tolist()


# ---- Publishing the flow safely ----
def toy_flow(start, excluded):
    rows = [{"step": 0, "name": "start", "label": "start", "excluded": 0, "remaining": start}]
    left = start
    for i, n in enumerate(excluded, start=1):
        left -= n
        rows.append({"step": i, "name": f"s{i}", "label": f"step {i}", "excluded": n, "remaining": left})
    return pd.DataFrame(rows)


def nothing_small_shown_or_recoverable(out):
    shown = list(out["excluded"]) + list(out["remaining"]) + list(-out["remaining"].diff().dropna())
    return not any(cohort.is_small(int(n)) for n in shown)


def test_small_steps_merge_with_the_next_step():
    out = cohort.public_flow(toy_flow(1500, [0, 740, 5, 0, 10]))
    assert out["excluded"].tolist() == [0, 0, 740, 15]
    assert out["label"].iloc[-1] == "step 3; step 4; step 5"
    assert nothing_small_shown_or_recoverable(out)


def test_a_small_last_step_merges_into_the_one_before():
    out = cohort.public_flow(toy_flow(500, [100, 3]))
    assert out["excluded"].tolist() == [0, 103]
    assert out["label"].iloc[-1] == "step 1; step 2"


def test_zero_steps_stay_separate():
    out = cohort.public_flow(toy_flow(500, [0, 50, 0]))
    assert out["excluded"].tolist() == [0, 0, 50, 0]


def test_a_flow_that_cannot_be_made_safe_is_refused():
    with pytest.raises(ValueError):
        cohort.public_flow(toy_flow(20, [3, 4]))        # 7 excluded in all: too small however it's merged
    with pytest.raises(ValueError):
        cohort.public_flow(toy_flow(100, [95]))         # only 5 would remain


def test_the_fixture_flow_is_safe_to_publish(con):
    assert nothing_small_shown_or_recoverable(cohort.public_flow(cohort.flow(con)))
