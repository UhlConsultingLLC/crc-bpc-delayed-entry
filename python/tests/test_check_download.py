"""Checks on python -m crcbpc.check_download: it passes a good release and catches each kind of bad one.

Each test starts from a copy of the made-up data, laid out like the real download, with its own list of what
Synapse holds. A test breaks one thing. `release.refresh()` then rewrites that list to match the broken file, so a
check past the size and checksum checks can be reached (they would otherwise stop the deeper checks from running)."""
import csv
import hashlib
import shutil
from pathlib import Path

import pytest
import yaml

from crcbpc import check_download as cd
from crcbpc import db
from crcbpc import synthetic as syn
from crcbpc.paths import REPO_ROOT

FIXTURE = syn.DEFAULT_OUT
GENOMIC_FILES = ("data_mutations_extended.txt",)


class Release:
    def __init__(self, root: Path):
        self.clinical, self.genomic, self.work = root / "clinical", root / "genomic", root / "work"
        for d in (self.clinical, self.genomic, self.work):
            d.mkdir()
        for p in FIXTURE.iterdir():
            if p.name == "README.md" or p.name == db.TRUTH[0]:
                continue
            to = self.genomic if p.name in GENOMIC_FILES or p.name.startswith("data_gene_panel_") else self.clinical
            shutil.copy(p, to / p.name)
        for d in (self.clinical, self.genomic):
            (d / f"manifest_{d.name}_2026-11-10.csv").write_text("synapse_id\n", encoding="utf-8")
        self.readme = root / "README.md"
        self.readme.write_text("Registered: https://osf.io/abcde/\n", encoding="utf-8")
        self.yml = root / "expected.yml"
        # The real non-index file has site codes and the made-up one doesn't: give each cancer one that fits its type.
        other = self.clinical / "cancer_level_dataset_non_index.csv"
        with open(other, encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        for r in rows:
            r["ca_d_site"] = "C18.7" if r["ca_type"] in cd.COLORECTAL_SPECIMENS else "C50.9"
        with open(other, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        self.refresh()

    def refresh(self):
        real = yaml.safe_load(cd.EXPECTED_YML.read_text(encoding="utf-8"))
        files = []
        for folder, d in (("clinical", self.clinical), ("genomic", self.genomic)):
            for p in sorted(d.iterdir()):
                if not p.name.startswith("manifest_"):
                    files.append(dict(folder=folder, name=p.name, bytes=p.stat().st_size, md5=cd.md5(p), used=True))
        panels = [p.stem[len("data_gene_panel_"):] for p in sorted(self.genomic.glob(db.PANEL_FILES))]
        self.yml.write_text(yaml.safe_dump(dict(files=files, panels=panels, values=real["values"])), encoding="utf-8")

    def run(self, **kw):
        checks, counts = cd.run_checks(self.clinical, self.genomic, self.work, expected_yml=self.yml, readme=self.readme, **kw)
        return checks, counts

    def status(self, name: str) -> str:
        return next(c.status for c in self.run()[0] if c.name.startswith(name))

    def detail(self, name: str) -> str:
        return next(c.detail for c in self.run()[0] if c.name.startswith(name))

    def path(self, name: str) -> Path:
        return (self.genomic if name.startswith("data_") else self.clinical) / name

    def set_cell(self, name: str, column: str, value: str, row: int = 0, every: bool = False):
        p = self.path(name)
        delim = "\t" if p.suffix == ".txt" else ","
        with open(p, encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f, delimiter=delim))
        for i, r in enumerate(rows):
            if every or i == row:
                r[column] = value
        with open(p, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter=delim, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        self.refresh()


PATIENT, CANCER, REPORT, MUTATION, PATHOLOGY = ("patient_level_dataset.csv", "cancer_level_dataset_index.csv",
                                                "cancer_panel_test_level_dataset.csv", "data_mutations_extended.txt",
                                                "pathology_report_level_dataset.csv")


@pytest.fixture
def release(tmp_path):
    return Release(tmp_path)


# ---- A good release ----
def test_a_good_release_has_no_failure_and_counts_every_table(release):
    checks, counts = release.run()
    assert [c for c in checks if c.status == cd.FAIL] == []
    assert cd.verdict(checks).startswith("PASSED")
    assert set(counts) == {*db.RAW_FILES, "raw_panel_gene"}
    assert all(n > 0 for n in counts.values())


def test_the_rehearsal_on_the_made_up_data_has_no_failure(tmp_path):
    checks, _ = cd.run_checks(FIXTURE, FIXTURE, tmp_path, rehearsal=True)
    assert [c for c in checks if c.status == cd.FAIL] == []
    skipped = {c.name for c in checks if c.status == cd.SKIPPED}
    assert "The plan is registered" in skipped and "Size and checksum of each file match Synapse" in skipped


def test_the_list_of_the_real_release_covers_every_file_the_code_reads():
    real = yaml.safe_load(cd.EXPECTED_YML.read_text(encoding="utf-8"))
    used = {f["name"]: f for f in real["files"] if f["used"]}
    for name, folder, _ in db.RAW_FILES.values():
        assert used[name]["folder"] == folder
    assert {n for n in used if n.startswith("data_gene_panel_")} == {f"data_gene_panel_{p}.txt" for p in real["panels"]}
    assert all(len(f["md5"]) == 32 and f["bytes"] > 0 for f in real["files"])


def test_every_link_check_has_a_stated_meaning():
    assert set(cd.LINK_CHECKS) == set(db.read_checks())


def test_a_colorectal_label_spelled_otherwise_in_the_non_index_file_is_flagged(release):
    name = "Colorectal primaries in the non-index cancer file use the labels the S1 rule matches"
    assert release.status(name) == cd.PASS
    release.set_cell("cancer_level_dataset_non_index.csv", "ca_type", "Colorectal Cancer")
    assert release.status(name) == cd.REVIEW


SITES = "Non-index cancers at a colorectal site are typed as colorectal"
OTHER = "cancer_level_dataset_non_index.csv"


def test_a_colorectal_site_with_a_blank_or_other_type_fails(release):
    """S1 finds another colorectal primary by its type, so an untyped one at a colon or rectum site would be missed."""
    assert release.status(SITES) == cd.PASS
    release.set_cell(OTHER, "ca_d_site", "C20.9")
    release.set_cell(OTHER, "ca_type", "")
    assert release.status(SITES) == cd.FAIL
    assert release.detail(SITES) == "<11 cancers: S1 would keep these patients"
    release.set_cell(OTHER, "ca_type", "Other")
    assert release.status(SITES) == cd.FAIL


def test_the_appendix_is_not_a_colorectal_site(release):
    release.set_cell(OTHER, "ca_d_site", "C18.1")
    release.set_cell(OTHER, "ca_type", "Appendix Cancer")
    assert release.status(SITES) == cd.PASS


def test_a_blank_index_flag_in_the_non_index_file_is_read_not_failed(release):
    """The release has non-index cancers with a blank index flag: not a BPC Project cancer, so a review line."""
    release.set_cell(OTHER, "redcap_ca_index", "")
    assert release.status("other_cancer_flag_blank") == cd.REVIEW
    assert release.status("other_cancer_not_index") == cd.PASS
    release.set_cell(OTHER, "redcap_ca_index", "Yes")
    assert release.status("other_cancer_not_index") == cd.FAIL


def test_the_site_check_is_skipped_on_the_made_up_data(tmp_path):
    checks, _ = cd.run_checks(FIXTURE, FIXTURE, tmp_path, rehearsal=True)
    site = next(c for c in checks if c.name.startswith(SITES))
    assert (site.status, site.detail) == (cd.SKIPPED, "the made-up file has no site codes")


# ---- Folders and safety ----
def test_a_plan_that_is_not_registered_stops_it(release):
    release.readme.write_text("[OSF registration link and date]\n", encoding="utf-8")
    assert release.status("The plan is registered") == cd.FAIL


def test_made_up_data_in_the_real_folders_stops_it(release):
    shutil.copy(FIXTURE / db.TRUTH[0], release.clinical / db.TRUTH[0])
    assert release.status("No made-up data") == cd.FAIL


def test_a_cloud_synced_folder_stops_it(release, tmp_path):
    cloud = tmp_path / "OneDrive" / "clinical"
    shutil.copytree(release.clinical, cloud)
    checks, _ = cd.run_checks(cloud, release.genomic, release.work, expected_yml=release.yml, readme=release.readme)
    assert next(c.status for c in checks if c.name == "The clinical folder is not cloud-synced") == cd.FAIL


def test_a_work_folder_inside_the_repository_stops_it(release):
    checks = cd.check_folders(release.clinical, release.genomic, REPO_ROOT / "work", False, release.readme)
    assert next(c.status for c in checks if c.name == "The work folder is outside the repository") == cd.FAIL


def test_a_missing_folder_stops_it_without_crashing(release):
    shutil.rmtree(release.genomic)
    checks, counts = release.run()
    assert next(c.status for c in checks if c.name == "The genomic folder exists") == cd.FAIL
    assert counts == {}


# ---- The files themselves ----
def test_a_missing_file_stops_it(release):
    release.path(PATIENT).unlink()
    assert release.status("Every file the analysis reads is there") == cd.FAIL


def test_a_missing_file_the_analysis_does_not_read_is_only_reported(release):
    y = yaml.safe_load(release.yml.read_text(encoding="utf-8"))
    y["files"].append(dict(folder="clinical", name="imaging_level_dataset.csv", bytes=1, md5="0" * 32, used=False))
    release.yml.write_text(yaml.safe_dump(y), encoding="utf-8")
    assert release.status("Every other file in the release is there") == cd.REVIEW
    assert cd.verdict(release.run()[0]).startswith("PASSED, with")


def test_a_truncated_download_fails_the_size_check(release):
    p = release.path(CANCER)
    p.write_bytes(p.read_bytes()[:-500])
    assert release.status("Every file the analysis reads has the size") == cd.FAIL


def test_a_changed_file_of_the_same_size_fails_the_checksum(release):
    p = release.path(CANCER)
    b = p.read_bytes()
    p.write_bytes(b.replace(b"Stage IV", b"Stage XX", 1))
    assert release.status("Every file the analysis reads has the checksum") == cd.FAIL


def test_a_failed_file_check_holds_back_the_deeper_checks(release):
    p = release.path(CANCER)
    p.write_bytes(p.read_bytes()[:-500])
    checks, counts = release.run()
    assert next(c.status for c in checks if c.name.startswith("The links, units")) == cd.SKIPPED and counts == {}


def test_a_missing_manifest_stops_it(release):
    next(release.clinical.glob("manifest_*.csv")).unlink()
    assert release.status("The clinical download left its checksum manifest") == cd.FAIL


def test_a_panel_coverage_file_stops_it_because_that_branch_is_not_written(release):
    (release.genomic / "genomic_information.txt").write_text("x\n", encoding="utf-8")
    release.refresh()
    assert release.status("No panel coverage file") == cd.FAIL


# ---- Reading the files ----
def test_a_renamed_column_is_named(release):
    p = release.path(CANCER)
    p.write_text(p.read_text(encoding="utf-8").replace("stage_dx", "stage_at_dx", 1), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("Every column the code uses") == cd.FAIL
    assert "stage_dx" in release.detail("Every column the code uses")


def test_a_withheld_value_written_as_text_is_caught_and_shown_only_by_its_form(release):
    release.set_cell(REPORT, "dx_cpt_rep_days", ">32485")
    assert release.status("Every value converts") == cd.FAIL
    detail = release.detail("Every value converts")
    assert "dx_cpt_rep_days" in detail and ">99999" in detail and "32485" not in detail and "<11" in detail


def test_the_text_na_is_read_as_missing_and_reported(release):
    release.set_cell(CANCER, "tt_os_dx_days", "NA")
    assert release.status("No column uses the text NA") == cd.REVIEW
    assert release.status("Every value converts") == cd.PASS
    assert release.status("The analysis code can load every file") == cd.PASS


def test_a_file_that_is_not_utf8_is_caught_without_printing_it(release):
    p = release.path(PATHOLOGY)
    p.write_bytes(p.read_bytes().replace(b"Colon Cancer", b"Colon Canc\xe9r", 1))
    release.refresh()
    assert release.status("Every file is valid UTF-8") == cd.FAIL


def test_a_header_only_file_is_caught(release):
    p = release.path(PATIENT)
    p.write_text(p.read_text(encoding="utf-8").split("\n")[0] + "\n", encoding="utf-8", newline="")
    release.refresh()
    assert release.status("No file is empty") == cd.FAIL


# ---- Gene panels ----
def test_genes_separated_by_spaces_are_caught(release):
    p = next(release.genomic.glob(db.PANEL_FILES))
    p.write_text(p.read_text(encoding="utf-8").replace("\t", " "), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("Each panel file names") == cd.FAIL


def test_a_panel_name_that_is_not_the_file_name_is_caught(release):
    p = next(release.genomic.glob(db.PANEL_FILES))
    p.write_text(p.read_text(encoding="utf-8").replace("stable_id: ", "stable_id: X", 1), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("Each panel file names") == cd.FAIL


def test_no_panel_reading_all_three_genes_stops_it(release):
    for p in release.genomic.glob(db.PANEL_FILES):
        p.write_text(p.read_text(encoding="utf-8").replace("KRAS", "KRASX"), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("At least one panel reads") == cd.FAIL


def test_a_panel_that_is_not_in_the_release_is_named(release):
    y = yaml.safe_load(release.yml.read_text(encoding="utf-8"))
    y["panels"].append("MADE-UP-9")
    release.yml.write_text(yaml.safe_dump(y), encoding="utf-8")
    assert release.status("The panels are the ones") == cd.FAIL


# ---- Coded values ----
def test_a_stage_label_not_in_the_documentation_stops_it(release):
    release.set_cell(CANCER, "stage_dx", "Stage IVA")
    assert release.status("Coded columns the rules read") == cd.FAIL
    assert "Stage IVA" in release.detail("Coded columns the rules read") and "<11" in release.detail("Coded columns the rules read")


def test_a_trailing_space_on_stage_iv_passes_the_list_but_fails_the_exact_spelling(release):
    release.set_cell(CANCER, "stage_dx", "Stage IV ", every=True)
    assert release.status("Coded columns the rules read") == cd.PASS
    assert release.status("The label Stage IV is spelled exactly") == cd.FAIL


def test_a_survival_status_other_than_0_or_1_stops_it(release):
    release.set_cell(CANCER, "os_dx_status", "2")
    assert release.status("Coded columns the rules read") == cd.FAIL


def test_an_unknown_label_in_a_descriptive_column_is_only_reported(release):
    release.set_cell(PATIENT, "race_ethnicity", "Something new")
    assert release.status("Descriptive columns") == cd.REVIEW
    assert release.status("Coded columns the rules read") == cd.PASS


def test_an_msi_label_the_sql_does_not_know_stops_it(release):
    release.set_cell(PATHOLOGY, "msi_result", "MSI high")
    assert release.status("Coded columns the rules read") == cd.FAIL


def test_a_differently_written_protein_change_stops_it(release):
    p = release.path(MUTATION)
    p.write_text(p.read_text(encoding="utf-8").replace("p.V600E", "V600E"), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("The protein change p.V600E") == cd.FAIL


def test_a_renamed_gene_stops_it(release):
    p = release.path(MUTATION)
    p.write_text(p.read_text(encoding="utf-8").replace("\nNRAS\t", "\nNRAS1\t"), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("KRAS, NRAS and BRAF appear") == cd.FAIL


# ---- Links, units, trial build ----
def test_a_repeated_patient_stops_it(release):
    p = release.path(PATIENT)
    lines = p.read_text(encoding="utf-8").split("\n")
    p.write_text("\n".join(lines[:2] + [lines[1]] + lines[2:]), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("patient_id_unique") == cd.FAIL


def test_a_call_on_a_panel_without_its_gene_is_only_reported(release):
    p = release.path(MUTATION)
    lines = p.read_text(encoding="utf-8").split("\n")
    cells = lines[1].split("\t")
    cells[0] = "NOT_ON_ANY_PANEL"
    lines[1] = "\t".join(cells)
    p.write_text("\n".join(lines), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("call_gene_on_panel") == cd.REVIEW
    assert cd.verdict(release.run()[0]).startswith("PASSED, with")


def test_sample_ids_that_do_not_match_the_mutation_file_stop_it(release):
    """The worst silent failure: with no calls linked, every tumor would be read as wild type."""
    p = release.path(MUTATION)
    p.write_text(p.read_text(encoding="utf-8").replace("GENIE-", "GNIE-"), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("Most report samples have mutation calls") == cd.FAIL


def test_a_repeated_regimen_number_on_an_index_cancer_stops_it(release):
    p = release.path("regimen_cancer_level_dataset.csv")
    lines = p.read_text(encoding="utf-8").split("\n")
    p.write_text("\n".join(lines[:2] + [lines[1]] + lines[2:]), encoding="utf-8", newline="")
    release.refresh()
    assert release.status("An index cancer's regimens") == cd.FAIL


def test_a_blank_stage_iv_histology_warns_that_d4_will_list_it(release):
    p = release.path(CANCER)
    with open(p, encoding="utf-8", newline="") as f:
        i = next(k for k, r in enumerate(csv.DictReader(f)) if r["stage_dx"] == "Stage IV")
    release.set_cell(CANCER, "ca_hist_adeno_squamous", "", row=i)
    assert release.status("Stage IV cancers have a histology") == cd.REVIEW


def test_report_times_in_months_are_caught(release):
    p = release.path(REPORT)
    with open(p, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if r["dx_cpt_rep_days"]:
            r["dx_cpt_rep_days"] = str(float(r["dx_cpt_rep_days"]) / 30.4375)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    release.refresh()
    assert release.status("Report months match report days") == cd.FAIL


def test_age_in_days_is_caught(release):
    p = release.path(CANCER)
    with open(p, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if r["age_dx"]:
            r["age_dx"] = str(float(r["age_dx"]) * 365.25)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    release.refresh()
    assert release.status("Age at diagnosis is in years") == cd.FAIL


def test_an_msi_label_is_also_stopped_by_the_trial_build(release):
    """If the value check were ever loosened, the rules themselves would still refuse the label."""
    p = release.path(PATHOLOGY)
    with open(p, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    row = next(r for r in rows if r["msi_result"] and any(r[f"path_ca_type{i}"] == "Colon Cancer" for i in range(1, 46)))
    row["msi_result"] = "MSI high"
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    release.refresh()
    y = yaml.safe_load(release.yml.read_text(encoding="utf-8"))
    del y["values"]["raw_pathology"]
    release.yml.write_text(yaml.safe_dump(y), encoding="utf-8")
    assert release.status("The MSI/MMR rules run") == cd.FAIL


# ---- What the report may say ----
def test_small_counts_are_hidden():
    assert [cd.show(n) for n in (0, 1, 10, 11, 1234)] == ["0", "<11", "<11", "11", "1,234"]


def test_an_error_is_cut_down_to_its_type_and_column():
    e = ValueError('CSV Error on Line: 752\nOriginal Line: CRC,GENIE-MSK-S00457,MSK\nError when converting column "tt_os_dx_days".')
    assert cd.safe_error(e) == "ValueError in column tt_os_dx_days"


def test_the_report_of_a_broken_release_names_no_patient(release):
    release.set_cell(REPORT, "dx_cpt_rep_days", ">32485")
    release.set_cell(CANCER, "stage_dx", "Stage IVA")
    text = cd.report(release.run()[0])
    assert "GENIE-" not in text and "32485" not in text
    assert text.isascii()


def test_a_failed_check_exits_with_an_error_and_leaves_the_report(release, monkeypatch):
    monkeypatch.setattr(cd, "EXPECTED_YML", release.yml)
    monkeypatch.setattr(cd, "README", release.readme)
    release.path(PATIENT).unlink()
    with pytest.raises(SystemExit) as stop:
        cd.main([str(release.clinical), str(release.genomic), str(release.work)])
    assert stop.value.code == 1
    assert "RESULT: STOP" in (release.work / cd.REPORT_FILE).read_text(encoding="utf-8")


def test_the_counts_file_for_r_lists_every_table(tmp_path):
    cd.main([str(FIXTURE), str(FIXTURE), str(tmp_path), "--rehearsal"])
    with open(tmp_path / cd.COUNTS_FILE, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert {r["table"] for r in rows} == {*db.RAW_FILES, "raw_panel_gene"}


def test_md5_is_the_standard_digest(tmp_path):
    p = tmp_path / "a.txt"
    p.write_bytes(b"hello")
    assert cd.md5(p) == hashlib.md5(b"hello").hexdigest()


# ---- The download script's own guard ----
class ReachedTheFolder(Exception):
    pass


def download_script(monkeypatch):
    """The script, with stand-ins for the Synapse packages: no test can reach Synapse."""
    import importlib.util
    import sys
    import types
    for m in ("synapseclient", "synapseutils"):
        monkeypatch.setitem(sys.modules, m, types.ModuleType(m))
    spec = importlib.util.spec_from_file_location("download_script", REPO_ROOT / "scripts" / "download_synapse_folder.py")
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)

    def reached():
        raise ReachedTheFolder
    monkeypatch.setattr(script, "data_dir", reached)
    return script


@pytest.mark.parametrize("syn_id", ["syn39802567", "syn39802595"])
def test_the_download_script_refuses_patient_data_before_registration(monkeypatch, syn_id):
    script = download_script(monkeypatch)
    monkeypatch.setattr(script, "plan_is_registered", lambda: False)
    with pytest.raises(SystemExit, match="Register the plan"):
        script.main(syn_id, "x")


def test_the_download_script_goes_ahead_once_registered(monkeypatch):
    script = download_script(monkeypatch)
    monkeypatch.setattr(script, "plan_is_registered", lambda: True)
    with pytest.raises(ReachedTheFolder):
        script.main("syn39802567", "x")


def test_the_download_script_still_fetches_documentation_before_registration(monkeypatch):
    script = download_script(monkeypatch)
    monkeypatch.setattr(script, "plan_is_registered", lambda: False)
    with pytest.raises(ReachedTheFolder):
        script.main("syn30991666", "x")
