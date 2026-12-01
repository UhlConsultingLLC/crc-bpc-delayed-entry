"""Checks on what the secondary and sensitivity analyses need (sql/06_secondary.sql, crcbpc/secondary.py)."""
import pandas as pd
import pytest

from crcbpc import design, msi, secondary
from crcbpc import synthetic as syn
from test_cohort import cancer, hand_made_db, report
from test_msi import DMMR, PMMR, add_msi_tables, path

FIXTURE = syn.DEFAULT_OUT


@pytest.fixture(scope="module")
def con():
    c, _ = design.prepare(FIXTURE)
    return c


# ---- Hand-made patients ----
# Each passes every cohort rule unless said otherwise: one stage IV adenocarcinoma, diagnosed at 60,
# dead 1,000 days after diagnosis, first report on day 100 on a panel that reads KRAS, NRAS and BRAF.
def regimen(record_id, number, start, os_days="from_dx", status=1):
    """One regimen for the index cancer. Survival from its start is, unless given, 1,000 days minus the start."""
    if os_days == "from_dx":
        os_days = None if start is None else 1000.0 - start
    return (record_id, 0, number, "Yes", start, status, os_days)


def secondary_db(cases, calls=(), regimens=(), msi_reports=(), redacted=frozenset(), shift=0):
    """A hand-made database built as far as sql/06_secondary.sql. msi_reports: (record_id, number, path(...))."""
    c = hand_made_db(cases, redacted=redacted, calls=calls)
    add_msi_tables(c, list(msi_reports), [])
    msi.build_msi_mmr(c)
    design.build_analysis_cohort(c, shift)
    c.execute("CREATE TABLE raw_regimen (record_id VARCHAR, ca_seq INTEGER, regimen_number_within_cancer INTEGER, "
              "redcap_ca_index VARCHAR, dx_reg_start_int DOUBLE, os_g_status INTEGER, tt_os_g_days DOUBLE)")
    if regimens:
        c.executemany("INSERT INTO raw_regimen VALUES (?, ?, ?, ?, ?, ?, ?)", list(regimens))
    secondary.build_secondary(c)
    return c


def one(rid, day=100.0, **cancer_fields):
    return [cancer(rid, **cancer_fields)], [report(rid, 1, day)]


# SA4: (protein change, variant class, gene) on the first sample, and whether it is "another BRAF variant"
BRAF_CASES = {
    "codon_438":      ("p.A438T", "Missense_Mutation", "BRAF", False),
    "codon_439":      ("p.T439M", "Missense_Mutation", "BRAF", True),     # exon 11 starts
    "g469a":          ("p.G469A", "Missense_Mutation", "BRAF", True),
    "codon_478":      ("p.Q478K", "Missense_Mutation", "BRAF", True),     # split codon: counts
    "codon_479":      ("p.L479P", "Missense_Mutation", "BRAF", False),
    "codon_580":      ("p.T580S", "Missense_Mutation", "BRAF", False),
    "codon_581":      ("p.N581S", "Missense_Mutation", "BRAF", True),     # split codon: counts
    "codon_620":      ("p.L620P", "Missense_Mutation", "BRAF", True),     # exon 15 ends
    "codon_621":      ("p.S621F", "Missense_Mutation", "BRAF", False),
    "v600k":          ("p.V600K", "Missense_Mutation", "BRAF", True),     # not V600E: stays wild type, SA4 removes it
    "v600e":          ("p.V600E", "Missense_Mutation", "BRAF", False),    # the primary group, not "another" variant
    "deletion_in":    ("p.L477_N481del", "In_Frame_Del", "BRAF", True),   # spans codon 478
    "deletion_into":  ("p.A436_T440del", "In_Frame_Del", "BRAF", True),   # starts before exon 11, ends in it
    "deletion_out":   ("p.L485_Q490del", "In_Frame_Del", "BRAF", False),
    "nonsense":       ("p.R444*", "Nonsense_Mutation", "BRAF", False),    # a class section 4a doesn't count
    "other_gene":     ("p.G469A", "Missense_Mutation", "ARAF", False),
    "unreadable":     ("p.?", "Missense_Mutation", "BRAF", False),
}


@pytest.fixture(scope="module")
def braf_db():
    cases = {rid: one(rid) for rid in BRAF_CASES}
    cases["second_sample"] = ([cancer("second_sample")], [report("second_sample", 1, 100.0), report("second_sample", 2, 300.0)])
    cases["v600e_and_k601e"] = one("v600e_and_k601e")
    calls = [(f"{rid}-T01", gene, cls, change) for rid, (change, cls, gene, _) in BRAF_CASES.items()]
    calls += [("second_sample-T02", "BRAF", "Missense_Mutation", "p.G469A"),     # not the first sample
              ("v600e_and_k601e-T01", "BRAF", "Missense_Mutation", "p.V600E"),
              ("v600e_and_k601e-T01", "BRAF", "Missense_Mutation", "p.K601E")]
    return secondary_db(cases, calls=calls)


@pytest.mark.parametrize("record_id", sorted(BRAF_CASES))
def test_other_braf_variants_on_hand_made_patients(braf_db, record_id):
    got = braf_db.execute("SELECT braf_other FROM secondary WHERE record_id = ?", [record_id]).fetchall()[0][0]
    assert got == BRAF_CASES[record_id][3]


def test_sa4_reads_only_the_first_sample_and_leaves_braf_v600e_alone(braf_db):
    rows = dict(braf_db.execute("SELECT record_id, braf_other FROM secondary").fetchall())
    assert rows["second_sample"] is False
    assert rows["v600e_and_k601e"] is True       # flagged, but SA4 removes only wild type
    sa4 = braf_db.execute(f"SELECT record_id FROM secondary WHERE {secondary.SUBSETS['SA4'][0]}").fetchall()
    kept = {r[0] for r in sa4}
    assert "v600e_and_k601e" in kept and "v600k" not in kept and "g469a" not in kept
    assert braf_db.execute("SELECT genotype FROM secondary WHERE record_id = 'v600k'").fetchall()[0][0] == "Wild type"


# S2: (regimens, report day, redacted?, (start, entry, exit, event) if kept, else the step excluded at)
S2_CASES = {
    "no_regimen":          ([], 100.0, False, "first_line"),
    "skips_before_dx":     ([(1, -10.0), (2, 50.0)], 100.0, False, (50.0, 50.0, 950.0, 1)),
    "starts_on_dx_day":    ([(1, 0.0)], 100.0, False, (0.0, 100.0, 1000.0, 1)),
    "skips_withheld":      ([(1, None), (2, 70.0)], 100.0, False, (70.0, 30.0, 930.0, 1)),
    "by_number_not_day":   ([(1, 300.0), (2, 200.0)], 100.0, False, (300.0, 0.0, 700.0, 1)),
    "report_before_start": ([(1, 150.0)], 100.0, False, (150.0, 0.0, 850.0, 1)),
    "only_before_dx":      ([(1, -5.0)], 100.0, False, "first_line"),
    "censored_at_89":      ([(1, 30.0, None, None)], 100.0, True, (30.0, 70.0, 4 * 365.25 - 30.0, 0)),
    "survival_unknown":    ([(1, 30.0, None, None)], 100.0, False, "survival_known"),
}


@pytest.fixture(scope="module")
def s2_db():
    cases = {}
    for rid, (_, day, redacted, _) in S2_CASES.items():
        cases[rid] = ([cancer(rid, age=85.0, os_days=None)], [report(rid, 1, day)]) if redacted else one(rid, day)
    regimens = [regimen(rid, *r) for rid, (rs, *_) in S2_CASES.items() for r in rs]
    regimens.append(regimen("mismatch", 1, 40.0, os_days=900.0))       # BPC says 900; 1,000 - 40 = 960
    cases["mismatch"] = one("mismatch")
    return secondary_db(cases, regimens=regimens, redacted={r for r, c in S2_CASES.items() if c[2]})


@pytest.mark.parametrize("record_id", sorted(S2_CASES))
def test_s2_on_hand_made_patients(s2_db, record_id):
    row = s2_db.execute("SELECT start_day, entry_day, exit_day, event, excluded_at, in_analysis FROM s2_cohort "
                        "WHERE record_id = ?", [record_id]).fetchall()[0]
    expected = S2_CASES[record_id][3]
    if isinstance(expected, str):
        assert (row[4], row[5]) == (expected, False)
    else:
        assert row[:4] == pytest.approx(expected) and row[4] is None and row[5] is True


def test_s2_flags_survival_that_doesnt_match_survival_from_diagnosis(s2_db):
    flagged = {r[0] for r in s2_db.execute("SELECT record_id FROM s2_cohort WHERE f_os_mismatch").fetchall()}
    assert flagged == {"mismatch"}


def test_s2_entry_follows_d2s_shift():
    cases = {"shifted": one("shifted")}
    c = secondary_db(cases, regimens=[regimen("shifted", 1, 50.0)], shift=design.TWO_YEARS)
    row = c.execute("SELECT entry_day, exit_day FROM s2_cohort WHERE record_id = 'shifted'").fetchall()[0]
    assert row == pytest.approx((100.0 + 730 - 50, 950.0))      # the report + 730 days, counted from the start


def test_s2_steps_table_and_case_list_name_the_same_steps(s2_db):
    steps = [r[0] for r in s2_db.execute("SELECT name FROM s2_steps ORDER BY step").fetchall()]
    sql = secondary.SECONDARY_SQL.read_text(encoding="utf-8")
    case = sql[sql.index("CREATE OR REPLACE TABLE s2_cohort"):sql.index("CREATE OR REPLACE TABLE s2_steps")]
    assert [s for s in steps if f"THEN '{s}'" in case] == steps
    assert case.count("THEN '") == len(steps)


# The other analyses' flags: (report day, cancer fields, calls, whether kept by SA1, SA3, SA7)
FLAG_CASES = {
    "report_day_182":   (182.0, {}, [], (True, True, True)),
    "report_day_183":   (183.0, {}, [], (False, True, True)),       # 6 months is 182.625 days
    "report_before_dx": (-5.0, {}, [], (True, True, True)),
    "co_mutant":        (100.0, {}, [("KRAS", "p.G12D"), ("BRAF", "p.V600E")], (True, False, True)),
    "adeno_space":      (100.0, {"histology": "Adenocarcinoma "}, [], (True, True, True)),
    "other_histology":  (100.0, {"histology": "Other histologies"}, [], (True, True, False)),
    "blank_histology":  (100.0, {"histology": None}, [], (True, True, False)),
}


@pytest.fixture(scope="module")
def flag_db():
    cases = {rid: one(rid, day, **fields) for rid, (day, fields, _, _) in FLAG_CASES.items()}
    calls = [(f"{rid}-T01", gene, "Missense_Mutation", change)
             for rid, (_, _, cs, _) in FLAG_CASES.items() for gene, change in cs]
    # S1: one tested patient in each group, one untested, one with two BPC cancers (set aside), one discordant.
    cases |= {"high": one("high"), "stable": one("stable"), "untested": one("untested"), "both": one("both"),
              "two_cancers": ([cancer("two_cancers"), cancer("two_cancers", 1)], [report("two_cancers", 1, 100.0)])}
    reports = [("high", 1, path(mmr=[(DMMR, 20)])), ("stable", 1, path(mmr=[(PMMR, 20)])),
               ("both", 1, path(mmr=[(DMMR, 20)], msi=[])), ("both", 2, path(mmr=[(PMMR, 30)])),
               ("two_cancers", 1, path(mmr=[(PMMR, 20)]))]
    return secondary_db(cases, calls=calls, msi_reports=reports)


@pytest.mark.parametrize("record_id", sorted(FLAG_CASES))
def test_sensitivity_flags_on_hand_made_patients(flag_db, record_id):
    kept = tuple(flag_db.execute(f"SELECT {secondary.SUBSETS[a][0]} FROM secondary WHERE record_id = ?",
                                 [record_id]).fetchall()[0][0] for a in ("SA1", "SA3", "SA7"))
    assert kept == FLAG_CASES[record_id][3]


def test_s1_columns_on_hand_made_patients(flag_db):
    rows = {r[0]: r[1:] for r in flag_db.execute("SELECT record_id, msi_mmr, discordant FROM secondary").fetchall()}
    assert rows["high"] == ("MSI-H/dMMR", False)
    assert rows["stable"] == ("MSS/pMMR", False)
    assert rows["untested"] == ("Unknown", False)
    assert rows["both"] == ("MSI-H/dMMR", True)
    assert rows["two_cancers"] == (None, None)                  # set aside by S1: in no S1 analysis
    s1 = {r[0] for r in flag_db.execute(f"SELECT record_id FROM secondary WHERE {secondary.SUBSETS['S1'][0]}").fetchall()}
    sa8 = {r[0] for r in flag_db.execute(f"SELECT record_id FROM secondary WHERE {secondary.SUBSETS['SA8'][0]}").fetchall()}
    assert s1 == {"high", "stable", "both"} and sa8 == {"high", "stable"}


def test_d1_for_secondary_analyses_from_counts():
    """A comparison is described, not fitted, when either of its groups has fewer than the minimum."""
    cases = {f"p{i}": one(f"p{i}") for i in range(4)}
    calls = [("p3-T01", "BRAF", "Missense_Mutation", "p.V600E")]
    c = secondary_db(cases, calls=calls, regimens=[regimen(f"p{i}", 1, 10.0) for i in range(4)])
    d1 = secondary.d1_secondary(c, min_n=1)
    sa3 = d1[d1.analysis == "SA3"].set_index("comparison")
    assert sa3.loc["RAS-mutant vs wild type", "decision"] == "descriptive only"     # no RAS-mutant patient
    assert sa3.loc["BRAF V600E vs wild type", "decision"] == "compare"
    assert sa3.loc["BRAF V600E vs wild type", ["n_reference", "n_group"]].tolist() == [3, 1]
    assert set(d1.analysis) == {"S1", "SA8", "SA9", "S2", "SA1", "SA3", "SA4", "SA7"}


# ---- The made-up data ----
def test_d1_for_secondary_analyses_on_the_fixture(con):
    d1 = secondary.d1_secondary(con, design.MIN_GROUP)
    got = {(r.analysis, r.comparison): (r.n_reference, r.n_group, r.decision) for r in d1.itertuples()}
    assert got[("S1", "MSI-H/dMMR vs MSS/pMMR")] == (441, 40, "compare")
    assert got[("SA8", "MSI-H/dMMR vs MSS/pMMR")] == (441, 38, "compare")      # the 2 discordant left out
    assert got[("SA9", "MSI-H/dMMR vs MSS/pMMR")] == (487, 41, "compare")
    assert got[("S2", "BRAF V600E vs wild type")] == (259, 29, "descriptive only")
    assert got[("SA1", "BRAF V600E vs wild type")] == (183, 28, "descriptive only")
    assert got[("SA3", "RAS-mutant vs wild type")] == (296, 320, "compare")    # the 4 co-mutants left out
    assert got[("SA4", "RAS-mutant vs wild type")] == (289, 324, "compare")    # 7 wild type left out
    assert got[("SA7", "BRAF V600E vs wild type")] == (283, 37, "compare")


def test_s1_in_the_secondary_table_is_d1s_s1(con):
    d1 = secondary.d1_secondary(con, design.MIN_GROUP)
    s1 = d1[d1.analysis == "S1"].iloc[0]
    assert {"MSS/pMMR": s1.n_reference, "MSI-H/dMMR": s1.n_group} == design.s1_counts(con)
    assert design.d1(design.genotype_counts(con), design.s1_counts(con))["S1: MSI-H/dMMR vs MSS/pMMR"] == s1.decision


def test_s2_on_the_fixture(con):
    s2 = con.execute("SELECT * FROM s2_cohort").df()
    assert len(s2) == 658 and s2.in_analysis.sum() == 552
    assert set(s2.excluded_at.dropna()) == {"first_line"}
    assert not s2.f_os_mismatch.any()
    kept = s2[s2.in_analysis]
    assert (kept.entry_day >= 0).all() and (kept.entry_day < kept.exit_day).all() and (kept.start_day >= 0).all()


def test_other_braf_variants_on_the_fixture_are_the_generators(con):
    rows = con.execute("SELECT braf_other_variants FROM secondary WHERE braf_other").fetchall()
    assert len(rows) == 23
    assert {r[0] for r in rows} <= set(syn.BRAF_NOT_V600E)


def test_s3_quartiles_match_pandas(con):
    t = secondary.s3_delays(con)
    x = con.execute("SELECT a.genotype, a.report_day / (365.25 / 12) AS months FROM analysis_cohort a WHERE in_analysis").df()
    q = x.groupby("genotype")["months"].quantile([0.25, 0.5, 0.75]).unstack()
    got = t[t.by == "Genotype group"].set_index("level")[["q1", "median", "q3"]]
    assert got.to_numpy() == pytest.approx(q.loc[got.index].to_numpy())
    for by in ("Genotype group", "Center", "Year band"):
        assert t[t.by == by].n.sum() == 658                       # every patient once in each set of groups
    assert list(t[t.by == "Year band"].level) == ["2015 or earlier", "2016-2018"]   # the merged bands


def test_public_s3_gives_the_quartiles_in_months_to_one_decimal(con):
    t = secondary.public_s3(con)
    for c in ("q1", "median", "q3"):
        shown = [x for x in t[c] if x not in ("", None) and not pd.isna(x)]
        assert shown and all(len(str(x).split(".")[-1]) <= 1 for x in shown)


def test_public_s3_stops_when_a_hidden_count_could_be_subtracted(con):
    raw_bands = {b: b for b in ("2012 or earlier", "2013-2015", "2016-2018")}
    t = secondary.public_s3(con)
    assert (t.n != "<11").all()
    with pytest.raises(ValueError, match="worked out from the total"):
        secondary.public_s3(con, raw_bands)        # 1 patient in 2012 or earlier: 658 - 320 - 337
