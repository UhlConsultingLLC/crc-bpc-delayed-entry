"""Checks on MSI/MMR status for secondary analysis S1 (sql/03_msi_mmr.sql, python/src/crcbpc/msi.py)."""
import pandas as pd
import pytest

from crcbpc import cohort, db, msi
from crcbpc import synthetic as syn
from test_cohort import DOB_DX, cancer, hand_made_db, pandas_first_reports, report

FIXTURE = syn.DEFAULT_OUT
MSS, MSI_L, MSI_H, UNCLEAR = (syn.MSI_LABEL[k] for k in ("MSS", "MSI-L", "MSI-H", "unclear"))
PMMR, DMMR = syn.MMR_LABEL["pMMR"], syn.MMR_LABEL["dMMR"]
COLORECTAL = ["Colon Cancer", "Colon/Rectum Cancer", "Rectum and Rectosigmoid Cancer"]
HIGH, STABLE, UNKNOWN = "MSI-H/dMMR", "MSS/pMMR", "Unknown"


@pytest.fixture(scope="module")
def con():
    c = db.load(FIXTURE)
    cohort.build_cohort(c)
    msi.build_msi_mmr(c)
    return c


# ---- Hand-made patients ----
# Each has one stage IV cancer, passes every cohort rule, and has its first sequencing report on day 100.
# A pathology report is (specimen labels, MSI results, MMR results). A result is (label, day), the day counted
# from diagnosis; None for a day means the result's date is blank.
def path(specimens=("Colon Cancer",), msi=(), mmr=()):
    return (list(specimens), list(msi), list(mmr))


MSI_CASES = {  # record_id: (pathology reports, other cancer's type, BPC cancers, status by the first report, at any time)
    "no_pathology":            ([], None, 1, UNKNOWN, UNKNOWN),
    "mmr_proficient":          ([path(mmr=[(PMMR, 20)])], None, 1, STABLE, STABLE),
    "mmr_deficient":           ([path(mmr=[(DMMR, 20)])], None, 1, HIGH, HIGH),
    "msi_high":                ([path(msi=[(MSI_H, 20)])], None, 1, HIGH, HIGH),
    "msi_low":                 ([path(msi=[(MSI_L, 20)])], None, 1, STABLE, STABLE),       # MSI-L counts as stable
    "mss":                     ([path(msi=[(MSS, 20)])], None, 1, STABLE, STABLE),
    "indeterminate_only":      ([path(mmr=[(UNCLEAR, 20)])], None, 1, UNKNOWN, UNKNOWN),
    "on_report_day":           ([path(mmr=[(PMMR, 100)])], None, 1, STABLE, STABLE),      # "on or before"
    "day_after_report":        ([path(mmr=[(PMMR, 101)])], None, 1, UNKNOWN, STABLE),
    "date_blank":              ([path(mmr=[(PMMR, None)])], None, 1, UNKNOWN, STABLE),    # not known to be before
    "discordant":              ([path(msi=[(MSI_H, 20)], mmr=[(PMMR, 20)])], None, 1, HIGH, HIGH),
    "retest_after_report":     ([path(mmr=[(UNCLEAR, 20), (DMMR, 300)])], None, 1, UNKNOWN, HIGH),  # slot 2's own date
    "retest_before_report":    ([path(mmr=[(UNCLEAR, 20), (DMMR, 60)])], None, 1, HIGH, HIGH),
    "third_result":            ([path(mmr=[(UNCLEAR, 10), (UNCLEAR, 30), (DMMR, 60)])], None, 1, HIGH, HIGH),
    "cancer_in_specimen_2":    ([path([None, "Colon Cancer"], mmr=[(PMMR, 20)])], None, 1, STABLE, STABLE),
    "uterus_specimen":         ([path(["Uterus Cancer NOS"], mmr=[(DMMR, 20)])], None, 1, UNKNOWN, UNKNOWN),
    "no_cancer_in_specimen":   ([path([None], mmr=[(PMMR, 20)])], None, 1, UNKNOWN, UNKNOWN),
    "specimen_space":          ([path(["Colon Cancer "], mmr=[(PMMR, 20)])], None, 1, STABLE, STABLE),
    "rectal_specimen":         ([path(["Rectum and Rectosigmoid Cancer"], mmr=[(PMMR, 20)])], None, 1, STABLE, STABLE),
    "colon_rectum_specimen":   ([path(["Colon/Rectum Cancer"], mmr=[(PMMR, 20)])], None, 1, STABLE, STABLE),
    "label_space":             ([path(msi=[(MSS + " ", 20)])], None, 1, STABLE, STABLE),
    "later_report_deficient":  ([path(mmr=[(PMMR, 20)]), path(mmr=[(DMMR, 400)])], None, 1, STABLE, HIGH),
    "other_cancer_prostate":   ([path(mmr=[(PMMR, 20)])], "Prostate Cancer", 1, STABLE, STABLE),
    "other_cancer_colon":      ([path(mmr=[(PMMR, 20)])], "Colon Cancer", 1, STABLE, STABLE),
    "two_bpc_cancers":         ([path(mmr=[(PMMR, 20)])], None, 2, STABLE, STABLE),
    "both_exclusions":         ([path(mmr=[(PMMR, 20)])], "Rectum and Rectosigmoid Cancer", 2, STABLE, STABLE),
}
EXCLUDED = {"other_cancer_colon": "no_other_colorectal", "two_bpc_cancers": "one_bpc_cancer",
            "both_exclusions": "one_bpc_cancer"}           # the first failed rule
DISCORDANT = {"discordant"}
DISCORDANT_ANY_TIME = {"discordant", "later_report_deficient"}


def add_msi_tables(c, reports, others):
    """reports: (record_id, number, (specimens, msi results, mmr results)); others: (record_id, ca_type)."""
    slots = ("", "_2", "_3")
    c.execute("CREATE TABLE raw_pathology (record_id VARCHAR, path_proc_number INTEGER, path_rep_number INTEGER, "
              "path_ca_type1 VARCHAR, path_ca_type2 VARCHAR, path_ca_type3 VARCHAR, "
              + ", ".join(f"{t}_result{s} VARCHAR, {t}_prepaint{s} DOUBLE" for t in ("msi", "mmr") for s in slots) + ")")
    rows = []
    for rid, number, (specimens, msi_results, mmr_results) in reports:
        row = [rid, number, 1, *(specimens + [None] * 3)[:3]]
        for results in (msi_results, mmr_results):
            for i in range(3):
                label, day = results[i] if i < len(results) else (None, None)
                row += [label, None if day is None else DOB_DX + day]
        rows.append(row)
    if rows:
        c.executemany(f"INSERT INTO raw_pathology VALUES ({', '.join('?' * len(rows[0]))})", rows)
    c.execute("CREATE TABLE raw_cancer_other (record_id VARCHAR, ca_seq INTEGER, redcap_ca_index VARCHAR, ca_type VARCHAR)")
    if others:
        c.executemany("INSERT INTO raw_cancer_other VALUES (?, 5, 'No', ?)", others)


@pytest.fixture(scope="module")
def msi_db():
    cases = {rid: ([cancer(rid, s) for s in range(n_bpc)], [report(rid, 1, 100.0)])
             for rid, (_, _, n_bpc, _, _) in MSI_CASES.items()}
    cases["not_eligible"] = ([cancer("not_eligible", stage="Stage II")], [report("not_eligible", 1, 100.0)])
    c = hand_made_db(cases)
    add_msi_tables(c,
                   [(rid, n, r) for rid, (reports, *_) in MSI_CASES.items() for n, r in enumerate(reports, start=1)]
                   + [("not_eligible", 1, path(mmr=[(PMMR, 20)]))],
                   [(rid, other) for rid, (_, other, *_) in MSI_CASES.items() if other])
    msi.build_msi_mmr(c)
    return c


@pytest.mark.parametrize("record_id", list(MSI_CASES))
def test_status_on_hand_made_patients(msi_db, record_id):
    *_, primary, any_time = MSI_CASES[record_id]
    got = msi_db.execute("SELECT msi_mmr, msi_mmr_any_time, excluded_at FROM msi_mmr WHERE record_id = ?",
                         [record_id]).fetchall()
    assert got == [(primary, any_time, EXCLUDED.get(record_id))]


def test_discordant_flags_on_hand_made_patients(msi_db):
    for column, expected in (("f_discordant", DISCORDANT), ("f_discordant_any_time", DISCORDANT_ANY_TIME)):
        assert {r for r, in msi_db.execute(f"SELECT record_id FROM msi_mmr WHERE {column}").fetchall()} == expected


def test_only_eligible_patients_get_a_row(msi_db):
    rows = {r for r, in msi_db.execute("SELECT record_id FROM msi_mmr").fetchall()}
    assert rows == set(MSI_CASES)                         # "not_eligible" (stage II) has none


def test_an_unknown_label_stops_the_build():
    c = hand_made_db({"odd": ([cancer("odd")], [report("odd", 1, 100.0)])})
    add_msi_tables(c, [("odd", 1, path(msi=[("MSI-H: HIGH (see comment)", 20)]))], [])
    with pytest.raises(ValueError, match="see comment"):
        msi.build_msi_mmr(c)


# ---- On the fixture ----
def test_every_result_label_in_the_fixture_is_known(con):
    assert con.execute("SELECT count(*) FROM msi_mmr_result WHERE reading IS NULL").fetchall()[0][0] == 0


def test_status_matches_the_truth(con):
    """The generator knows each tumor's true status. A result from either test is right, except where the two
    tests disagree (flagged); those are called MSI-H/dMMR whatever the truth."""
    rows = con.execute("""SELECT m.msi_mmr, t.true_msi, m.f_discordant FROM msi_mmr AS m JOIN raw_truth AS t USING (record_id)
                          WHERE m.excluded_at IS NULL AND m.msi_mmr <> 'Unknown'""").fetchall()
    assert all(status == truth for status, truth, flagged in rows if not flagged)
    assert any(status != truth for status, truth, flagged in rows if flagged)      # the case the flag exists for


def pandas_s1():
    """Plan section 4b again, in pandas, from the files: {record_id: (excluded_at, status, status at any time)}."""
    reports = pd.read_csv(FIXTURE / "pathology_report_level_dataset.csv", dtype=str)
    specimens = reports.filter(regex=r"^path_ca_type\d+$")
    reports = reports[specimens.apply(lambda col: col.str.strip().isin(COLORECTAL)).any(axis=1)]
    reading = {MSI_H: HIGH, DMMR: HIGH, MSS: STABLE, MSI_L: STABLE, PMMR: STABLE, UNCLEAR: None}
    first = pandas_first_reports().set_index("record_id")["dob_cpt_report_days"]
    results = []
    for test in ("msi", "mmr"):
        for slot in ("", "_2", "_3"):
            part = reports[["record_id", f"{test}_result{slot}", f"{test}_prepaint{slot}"]].dropna(subset=[f"{test}_result{slot}"])
            part.columns = ["record_id", "label", "day"]
            results.append(part)
    r = pd.concat(results)
    r["reading"] = r["label"].str.strip().map(reading)
    r["by_first"] = r["day"].astype(float) <= r["record_id"].map(first)       # a blank on either side is False

    def status(rows):
        return HIGH if (rows["reading"] == HIGH).any() else STABLE if (rows["reading"] == STABLE).any() else UNKNOWN

    by_first = {rid: status(g[g["by_first"]]) for rid, g in r.groupby("record_id")}
    any_time = {rid: status(g) for rid, g in r.groupby("record_id")}
    index = pd.read_csv(FIXTURE / "cancer_level_dataset_index.csv")
    n_bpc = index[index["redcap_ca_index"].str.strip() == "Yes"].groupby("record_id").size()
    other = pd.read_csv(FIXTURE / "cancer_level_dataset_non_index.csv")
    other_crc = set(other.loc[other["ca_type"].str.strip().isin(COLORECTAL), "record_id"])

    def excluded(rid):
        return "one_bpc_cancer" if n_bpc.get(rid, 0) > 1 else "no_other_colorectal" if rid in other_crc else None

    return excluded, by_first, any_time


def test_s1_matches_a_separate_derivation_in_pandas(con):
    excluded, by_first, any_time = pandas_s1()
    sql = con.execute("SELECT record_id, excluded_at, msi_mmr, msi_mmr_any_time FROM msi_mmr").fetchall()
    assert len(sql) == 658
    assert all((ex, s, a) == (excluded(rid), by_first.get(rid, UNKNOWN), any_time.get(rid, UNKNOWN))
               for rid, ex, s, a in sql)


def test_s1_counts_on_the_fixture(con):
    assert msi.s1_flow(con)["excluded"].tolist() == [0, 0, 6]
    groups = msi.s1_groups(con)
    assert groups["by_first_report"].tolist() == [40, 441, 171]
    assert groups["any_time"].tolist() == [41, 487, 124]
    assert con.execute("SELECT count(*) FROM msi_mmr WHERE excluded_at IS NULL AND f_discordant").fetchall()[0][0] == 2
    assert not msi.needs_tmb_fallback(con)                # 171 of 652 Unknown: 26%, under 30%


def test_the_fallback_switches_on_above_30_percent(con):
    assert msi.needs_tmb_fallback(con, limit=0.25)        # 26% is above a 25% limit


def test_s1_plan_follows_section_4b(con, tmp_path):
    """Under 30% Unknown: MSI/MMR status. Over it: SA8 and SA9 aren't run, and S1 is descriptive only unless
    the genomic files give panel sizes (then TMB, whose code isn't written)."""
    assert msi.s1_plan(con, tmp_path) == {"unknown_over_30_percent": False, "panel_sizes_given": False,
                                          "s1": msi.S1_BY_STATUS, "sa8_sa9_run": True}
    assert msi.s1_plan(con, tmp_path, limit=0.25) == {"unknown_over_30_percent": True, "panel_sizes_given": False,
                                                      "s1": msi.S1_DESCRIPTIVE, "sa8_sa9_run": False}
    (tmp_path / "genomic_information.txt").write_text("Chromosome\tStart_Position\n", encoding="utf-8")
    assert msi.s1_plan(con, tmp_path, limit=0.25)["s1"] == msi.S1_TMB
    assert msi.s1_plan(con, tmp_path)["s1"] == msi.S1_BY_STATUS          # panel sizes alone change nothing


def test_the_gene_panel_files_give_no_panel_sizes():
    assert not msi.panel_sizes_given(syn.DEFAULT_OUT)


def test_the_s1_flow_cannot_be_published_as_it_stands(con):
    """S1 excludes 6 patients: too few to show, and 658 - 652 would reveal them however the steps merge."""
    with pytest.raises(ValueError):
        cohort.public_flow(msi.s1_flow(con))
