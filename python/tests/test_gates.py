"""Checks on python -m crcbpc.gates: the go or no-go between the steps of the run."""
import json

import pandas as pd
import pytest

from crcbpc import design, gates, msi
from crcbpc.check_download import FAIL, PASS, REVIEW
from crcbpc.passes import LOG_FILE


@pytest.fixture
def work(tmp_path):
    """A work folder as a clean run of the design checks leaves it."""
    pd.DataFrame({"check": ["SQL and genieBPC builds agree", "Entry before exit for every patient",
                            "R and Python builds of the analysis cohort agree"],
                  "status": ["pass", "pass", "pass"], "detail": ["", "", ""]}).to_csv(tmp_path / design.AUDIT_FILE, index=False)
    pd.DataFrame({"comparison": ["RAS-mutant vs wild type", "BRAF V600E vs wild type", "S1: MSI-H/dMMR vs MSS/pMMR"],
                  "decision": ["compare"] * 3}).to_csv(tmp_path / design.D1_FILE, index=False)
    pd.DataFrame({"analysis": ["S1", "S2"], "comparison": ["a", "b"], "n_reference": [100, 100], "n_group": [50, 50],
                  "decision": ["compare", "compare"]}).to_csv(tmp_path / design.D1_SECONDARY_FILE, index=False)
    plan = {"missing_data_rule": "complete case", "year_bands": {"2013-2015": "2013-2015", "2016-2018": "2016-2018"}}
    (tmp_path / design.COVARIATE_PLAN_FILE).write_text(json.dumps(plan), encoding="utf-8")
    s1_plan(tmp_path, msi.S1_BY_STATUS)
    return tmp_path


def s1_plan(work, s1):
    fallback = s1 != msi.S1_BY_STATUS
    (work / design.S1_PLAN_FILE).write_text(json.dumps(
        {"unknown_over_30_percent": fallback, "panel_sizes_given": s1 == msi.S1_TMB, "s1": s1,
         "sa8_sa9_run": not fallback}), encoding="utf-8")


def status(checks, name):
    return next(c.status for c in checks if c.name.startswith(name))


def edit_csv(path, column, value):
    t = pd.read_csv(path)
    t.loc[0, column] = value
    t.to_csv(path, index=False)


def test_a_clean_run_goes_ahead(work):
    assert {c.status for c in gates.design_checks(work, 0)} == {PASS}


def test_a_failed_audit_stops_the_run(work):
    edit_csv(work / design.AUDIT_FILE, "status", "fail")
    assert status(gates.design_checks(work, 0), "D4: SQL and genieBPC") == FAIL


def test_an_audit_that_has_not_finished_stops_the_run(work):
    edit_csv(work / design.AUDIT_FILE, "status", "not run")
    assert status(gates.design_checks(work, 0), "D4: SQL and genieBPC") == FAIL


def test_multiple_imputation_stops_the_run_because_it_is_not_written(work):
    plan = json.loads((work / design.COVARIATE_PLAN_FILE).read_text(encoding="utf-8"))
    plan["missing_data_rule"] = "multiple imputation"
    (work / design.COVARIATE_PLAN_FILE).write_text(json.dumps(plan), encoding="utf-8")
    assert status(gates.design_checks(work, 0), "Section 9") == FAIL


def test_s1_with_too_many_unknown_and_no_panel_sizes_is_descriptive_as_planned(work):
    """Plan 4b: "If the genomic files do not give panel sizes, S1 is descriptive only." A line to read."""
    s1_plan(work, msi.S1_DESCRIPTIVE)
    checks = gates.design_checks(work, 0)
    assert status(checks, "Section 4b") == REVIEW
    assert "SA8 and SA9 are not run" in next(c.detail for c in checks if c.name.startswith("Section 4b"))
    assert not any(c.status == FAIL for c in checks)


def test_s1_by_tmb_stops_the_run_because_it_is_not_written(work):
    s1_plan(work, msi.S1_TMB)
    assert status(gates.design_checks(work, 0), "Section 4b") == FAIL


def test_a_design_step_without_the_s1_plan_stops_the_run(work):
    (work / design.S1_PLAN_FILE).unlink()
    assert status(gates.design_checks(work, 0), "The design checks have run") == FAIL


def test_a_design_step_that_has_not_run_stops_the_run(work):
    (work / design.D1_FILE).unlink()
    checks = gates.design_checks(work, 0)
    assert status(checks, "The design checks have run") == FAIL and len(checks) == 1


def test_the_planned_branches_are_for_reading_not_for_stopping(work):
    edit_csv(work / design.D1_FILE, "decision", "descriptive only")
    edit_csv(work / design.D1_SECONDARY_FILE, "decision", "descriptive only")
    plan = json.loads((work / design.COVARIATE_PLAN_FILE).read_text(encoding="utf-8"))
    plan["year_bands"]["2013-2015"] = "2015 or earlier"
    (work / design.COVARIATE_PLAN_FILE).write_text(json.dumps(plan), encoding="utf-8")
    checks = gates.design_checks(work, 730)
    for name in ("D1: RAS-mutant", "D1: secondary", "D2:", "Section 4c"):
        assert status(checks, name) == REVIEW, name
    assert not any(c.status == FAIL for c in checks)


def log(tmp_path, statuses):
    pd.DataFrame({"status": statuses}).to_csv(tmp_path / LOG_FILE, index=False)


def test_agreement_goes_ahead(tmp_path):
    log(tmp_path, ["agree", "agree", "R only"])
    assert {c.status for c in gates.reconcile_checks(tmp_path)} == {PASS}


@pytest.mark.parametrize("bad", ["differ", "missing in R", "missing in Python"])
def test_a_disagreement_stops_the_run(tmp_path, bad):
    log(tmp_path, ["agree", bad])
    assert status(gates.reconcile_checks(tmp_path), "R and Python agree") == FAIL


def test_no_log_stops_the_run(tmp_path):
    assert status(gates.reconcile_checks(tmp_path), "The reconciliation log exists") == FAIL


def test_a_stop_exits_with_an_error(tmp_path):
    log(tmp_path, ["differ"])
    with pytest.raises(SystemExit) as stop:
        gates.main(["reconcile", str(tmp_path)])
    assert stop.value.code == 1
