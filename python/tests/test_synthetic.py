"""Checks on the made-up BPC-shaped data (python/src/crcbpc/synthetic.py)."""
import numpy as np
import pandas as pd
import pytest

from crcbpc import synthetic as syn

FIXTURE = syn.DEFAULT_OUT
PT, CA, CPT, MAF, TRUTH = ("patient_level_dataset.csv", "cancer_level_dataset_index.csv",
                           "cancer_panel_test_level_dataset.csv", "data_mutations_extended.txt", "truth.csv")
OTHER, PATH = "cancer_level_dataset_non_index.csv", "pathology_report_level_dataset.csv"
REGIMEN = "regimen_cancer_level_dataset.csv"


@pytest.fixture(scope="module")
def tables():
    return syn.make_tables()


def test_same_seed_gives_same_data_and_a_new_seed_gives_new_data(tables):
    again = syn.make_tables()
    for name in tables:
        pd.testing.assert_frame_equal(tables[name], again[name])
    other = syn.make_tables(seed=syn.SEED + 1)
    assert not tables[CPT].equals(other[CPT])


def test_committed_files_match_the_generator(tmp_path):
    """Fails if someone edits a fixture file by hand, or changes the generator without rerunning it."""
    syn.write_fixture(tmp_path)
    committed = sorted(p.name for p in FIXTURE.iterdir())
    assert committed == sorted(p.name for p in tmp_path.iterdir())
    for name in committed:
        assert (tmp_path / name).read_text(encoding="utf-8") == (FIXTURE / name).read_text(encoding="utf-8"), name


def test_the_id_columns_link_the_files(tables):
    pt, ca, cpt, maf = tables[PT], tables[CA], tables[CPT], tables[MAF]
    assert pt["record_id"].is_unique                                   # one row per patient
    assert set(ca["record_id"]) == set(pt["record_id"])                # everyone has an index cancer
    assert not ca.duplicated(["record_id", "ca_seq"]).any()            # one row per cancer
    linked = cpt.merge(ca[["record_id", "ca_seq"]], on=["record_id", "ca_seq"], how="left", indicator=True)
    assert (linked["_merge"] == "both").all()                          # every report points at a real cancer
    assert cpt["cpt_genie_sample_id"].is_unique                        # one row per report
    assert set(maf["Tumor_Sample_Barcode"]) <= set(cpt["cpt_genie_sample_id"])  # every call has its report
    assert set(cpt["cpt_seq_assay_id"]) <= set(syn.PANELS)             # every report names a known panel
    assert (pt.set_index("record_id")["n_cpt_pt"] == cpt.groupby("record_id").size()).all()


def test_calls_appear_only_in_genes_the_panel_covers(tables):
    m = tables[MAF].merge(tables[CPT][["cpt_genie_sample_id", "cpt_seq_assay_id"]],
                          left_on="Tumor_Sample_Barcode", right_on="cpt_genie_sample_id")
    assert all(gene in syn.PANELS[panel] for gene, panel in zip(m["Hugo_Symbol"], m["cpt_seq_assay_id"]))


def test_everyone_was_sequenced_alive_or_within_30_days_after_death(tables):
    t = tables[TRUTH]
    alive = t["true_death_day"] > t["true_first_report_day"]
    just_after = t["true_first_report_day"] - t["true_death_day"] < 30
    assert (alive | just_after).all()
    assert (~alive).sum() > 0                                          # the fixture includes a few such reports


def test_privacy_rule_withholds_every_interval_that_reaches_age_90(tables):
    pt, ca, cpt = tables[PT], tables[CA], tables[CPT]
    redacted = set(pt.loc[pt["redacted"] == "Yes", "record_id"])
    assert redacted, "the fixture should contain redacted patients"
    assert pt.loc[pt["redacted"] == "Yes", "birth_year"].isna().all()
    is_red = ca["record_id"].isin(redacted)
    assert ca.loc[is_red, "tt_os_dx_days"].isna().all() and ca.loc[~is_red, "tt_os_dx_days"].notna().all()
    shown = ca.dropna(subset=["dob_ca_dx_days", "tt_os_dx_days"])
    assert ((shown["dob_ca_dx_days"] + shown["tt_os_dx_days"]) / syn.DAYS_PER_YEAR < 90).all()
    assert (cpt["dob_cpt_report_days"].dropna() / syn.DAYS_PER_YEAR < 90).all()


def test_the_post_death_flag_agrees_with_the_times(tables):
    m = tables[CPT].merge(tables[CA], on=["record_id", "ca_seq"]).dropna(subset=["dx_cpt_rep_days", "tt_os_dx_days"])
    dead = m[m["os_dx_status"] == 1]
    expected = (dead["dx_cpt_rep_days"] >= dead["tt_os_dx_days"]).astype(int)
    assert (dead["cpt_report_post_death"] == expected).all()
    assert (m.loc[m["os_dx_status"] == 0, "cpt_report_post_death"] == 0).all()


def test_the_planted_quirks_are_present(tables):
    """Each of these must exist, so the rules that handle it get exercised."""
    ca, cpt, maf = tables[CA], tables[CPT], tables[MAF]
    assert (cpt["cpt_number"] == 2).sum() > 0                          # second reports
    both = cpt.pivot(index="record_id", columns="cpt_number", values="dx_cpt_rep_days").dropna()
    assert (both[1] == both[2]).sum() > 0                              # some on the same day as the first
    assert (cpt["dx_cpt_rep_days"] < 0).sum() > 0                      # reports dated before diagnosis
    assert cpt["dx_cpt_rep_days"].isna().sum() > 0                     # missing report times
    assert (ca["ca_seq"] == 1).sum() > 0                               # cancer number 1, not 0
    assert (ca["ca_d_site"] == "C18.1").sum() > 0                      # appendix primaries
    assert (cpt["cpt_seq_assay_id"] == "VICC-PANEL-1").sum() > 0        # a panel without NRAS
    assert maf["HGVSp_Short"].isin(["p.L19=", "p.L19F"]).sum() > 0      # KRAS calls that must not count
    stage4_braf = tables[TRUTH].query("stage_dx == 'Stage IV' and true_group == 'BRAF V600E'")
    assert len(stage4_braf) >= 40                                      # enough to pass the 30-patient gate



def test_the_year_of_sequencing_is_text_near_the_report(tables):
    """A four-digit year, from 1 to 4 weeks before the report. A year alone reveals no age, so it is
    blank only where the report's date is unknown."""
    cpt = tables[CPT]
    given = cpt["cpt_seq_date"].dropna()
    assert given.str.fullmatch(r"[0-9]{4}").all()
    first = cpt.loc[cpt["cpt_number"] == 1, "cpt_seq_date"].dropna().astype(int)
    assert first.between(2014, 2018).all()             # first reports fall in the 2015-2018 window
    assert given.astype(int).between(2014, 2021).all()  # later ones before the data cutoff
    blank_date = cpt["dx_cpt_rep_days"].isna()
    assert 0 < cpt["cpt_seq_date"].isna().sum() < blank_date.sum()
    assert not (cpt["cpt_seq_date"].isna() & ~blank_date).any()


def test_pathology_and_other_cancers_link_and_follow_the_privacy_rule(tables):
    pt, ca, other, path = tables[PT], tables[CA], tables[OTHER], tables[PATH]
    assert set(path["record_id"]) == set(pt["record_id"])              # everyone has a diagnostic report
    assert not path.duplicated(["record_id", "path_proc_number", "path_rep_number"]).any()
    assert set(other["record_id"]) == set(ca.loc[ca["ca_seq"] == 1, "record_id"])   # "first of two or more"
    assert (other["ca_seq"] == 2).all() and (other["redcap_ca_index"] == "No").all()
    days = path.filter(regex=r"^(path_proc_int|msi_prepaint|mmr_prepaint)").stack()
    assert (days / syn.DAYS_PER_YEAR < 90).all()                       # no date reveals an age of 90 or over


def test_the_planted_pathology_quirks_are_present(tables):
    """Each of these must exist, so the MSI/MMR rules that handle it get exercised."""
    path, other = tables[PATH], tables[OTHER]
    assert (path["path_ca_type1"].isna() & path["path_ca_type2"].isin(syn.COLORECTAL_TYPES)).sum() > 0  # specimen 2
    assert path["path_ca_type1"].isin(["Uterus Cancer NOS"]).sum() > 0   # MMR is tested in uterine cancer too
    assert path["mmr_result_2"].notna().sum() > 0 and path["msi_result_2"].notna().sum() > 0     # second results
    assert (path["mmr_result"].notna() & path["mmr_prepaint"].isna()).sum() > 0                    # undated results
    assert (path["msi_result"].eq(syn.MSI_LABEL["MSI-H"]) & path["mmr_result"].eq(syn.MMR_LABEL["pMMR"])).sum() > 0
    assert other["ca_type"].isin(syn.COLORECTAL_TYPES).sum() > 0         # a second colorectal primary



def test_regimens_belong_to_the_index_cancer_and_fit_inside_follow_up(tables):
    ca, reg = tables[CA], tables[REGIMEN]
    m = reg.merge(ca[["record_id", "ca_seq", "stage_dx", "tt_os_dx_days", "os_dx_status"]],
                  on=["record_id", "ca_seq"], how="left", indicator=True)
    assert (m["_merge"] == "both").all()                               # each regimen is for the index cancer
    assert not reg.duplicated(["record_id", "regimen_number"]).any()
    numbers = reg.groupby("record_id")["regimen_number"].agg(list)
    assert all(n == list(range(1, len(n) + 1)) for n in numbers)       # numbered 1, 2, 3 ... in start order
    assert reg.groupby("record_id")["dx_reg_start_int"].is_monotonic_increasing.all()
    assert (reg["drugs_num"] == reg["regimen_drugs"].str.count(", ") + 1).all()
    known = m.dropna(subset=["tt_os_dx_days"])
    assert (known["dx_reg_start_int"] < known["tt_os_dx_days"]).all()  # no regimen starts after the last contact
    assert (known["tt_os_g_days"] == known["tt_os_dx_days"] - known["dx_reg_start_int"]).all()
    assert (known["os_g_status"] == known["os_dx_status"]).all()
    assert (m["tt_os_g_days"].isna() == m["tt_os_dx_days"].isna()).all()   # withheld exactly where OS is


def test_most_stage_iv_patients_are_treated_and_a_few_start_before_diagnosis(tables):
    ca, reg = tables[CA], tables[REGIMEN]
    stage4 = set(ca.loc[ca["stage_dx"] == "Stage IV", "record_id"])
    assert 0.75 < len(stage4 & set(reg["record_id"])) / len(stage4) < 0.95
    first = reg[reg["regimen_number"] == 1]
    assert (first["dx_reg_start_int"] < 0).sum() > 0                   # S2 must skip these (plan section 7)


def test_selection_makes_naive_survival_too_long():
    """The point of the study, planted in the data: among people who were sequenced, survival
    counted from diagnosis is longer than the truth, because early deaths never got sequenced."""
    t = syn.make_tables(n=6000)[TRUTH]
    stage4 = t[t["stage_dx"] == "Stage IV"]
    for group, d in stage4.groupby("true_group"):
        observed_median = np.median(d["true_death_day"]) / syn.DAYS_PER_MONTH
        assert observed_median > syn.TRUE_MEDIAN_OS_MONTHS[group], group
