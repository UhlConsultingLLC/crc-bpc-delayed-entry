"""The go or no-go checks between the steps of the run.

    python -m crcbpc.gates design <clinical folder> <work folder> --genomic <genomic folder>
    python -m crcbpc.gates reconcile <work folder>

`design` runs after the design checks and before any outcome is analyzed. It reads what they decided and stops for
a failed cohort audit (D4), and for the two branches of the plan whose code isn't written: multiple imputation
(section 9) and S1's TMB comparison (section 4b, which needs panel sizes the release doesn't give). With more than
30% Unknown and no panel sizes, the plan makes S1 descriptive only and doesn't run SA8 and SA9: a line to read, not
a stop. `reconcile` runs after passes 1 and 2 and stops if R and Python disagree. Like crcbpc.check_download, what
they print holds no patient and no count from 1 to 10.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from crcbpc import design, msi
from crcbpc.check_download import FAIL, PASS, REVIEW, Check, report
from crcbpc.passes import LOG_FILE
from crcbpc.paths import check_not_cloud

AGREEING = {"agree", "R only"}      # what the reconciliation log may say


def design_checks(work: Path, entry_shift_days: int) -> list[Check]:
    """What the design checks decided, read from the files they wrote to the work folder."""
    s = "Design checks (before any outcome is analyzed)"
    needed = [design.AUDIT_FILE, design.D1_FILE, design.D1_SECONDARY_FILE, design.COVARIATE_PLAN_FILE, design.S1_PLAN_FILE]
    missing = [f for f in needed if not (work / f).exists()]
    if missing:
        return [Check(s, "The design checks have run", FAIL, "no " + ", ".join(missing))]
    out = [Check(s, "The design checks have run", PASS)]
    audit = pd.read_csv(work / design.AUDIT_FILE)
    for row in audit.itertuples():
        out.append(Check(s, f"D4: {row.check}", PASS if row.status == "pass" else FAIL, "" if row.status == "pass" else row.status))
    for row in pd.read_csv(work / design.D1_FILE).itertuples():
        compared = row.decision == "compare"
        out.append(Check(s, f"D1: {row.comparison}", PASS if compared else REVIEW, "" if compared else "described, not compared"))
    more = pd.read_csv(work / design.D1_SECONDARY_FILE)
    described = more.loc[more["decision"] != "compare", "analysis"].unique().tolist()
    out.append(Check(s, "D1: secondary and sensitivity comparisons", REVIEW if described else PASS,
                     "described, not compared, in " + ", ".join(described) if described else ""))
    out.append(Check(s, "D2: entry stays at the first report", REVIEW if entry_shift_days else PASS,
                     f"entry moves to the report + {entry_shift_days} days: log it as the plan's pre-planned change" if entry_shift_days else ""))
    plan = json.loads((work / design.COVARIATE_PLAN_FILE).read_text(encoding="utf-8"))
    complete = plan["missing_data_rule"] == "complete case"
    out.append(Check(s, "Section 9: complete-case analysis applies", PASS if complete else FAIL,
                     "" if complete else "more than 5% have a missing covariate: the plan asks for multiple imputation, and that code isn't written"))
    merged = sorted({v for k, v in plan["year_bands"].items() if k != v})
    out.append(Check(s, "Section 4c: no year band needed merging", REVIEW if merged else PASS,
                     "merged into " + ", ".join(merged) if merged else ""))
    s1 = json.loads((work / design.S1_PLAN_FILE).read_text(encoding="utf-8"))["s1"]
    name = "Section 4b: S1 can use MSI/MMR status (30% or fewer Unknown)"
    if s1 == msi.S1_BY_STATUS:
        out.append(Check(s, name, PASS))
    elif s1 == msi.S1_DESCRIPTIVE:
        out.append(Check(s, name, REVIEW, "more than 30% Unknown and no panel sizes in the genomic files: "
                                          "S1 is descriptive only, and SA8 and SA9 are not run, as planned"))
    else:
        out.append(Check(s, name, FAIL, "more than 30% Unknown, and the genomic files give panel sizes: "
                                        "the plan's TMB comparison isn't written"))
    return out


def reconcile_checks(work: Path) -> list[Check]:
    s = "Passes 1 and 2: R against Python"
    if not (work / LOG_FILE).exists():
        return [Check(s, "The reconciliation log exists", FAIL, "run python -m crcbpc.passes first")]
    status = pd.read_csv(work / LOG_FILE)["status"]
    out = [Check(s, "The reconciliation log exists", PASS, f"{len(status):,} estimates")]
    bad = status[~status.isin(AGREEING)].value_counts().to_dict()
    out.append(Check(s, "R and Python agree on every estimate they both make", FAIL if bad else PASS,
                     "; ".join(f"{k}: {v}" for k, v in bad.items())))
    return out


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Go or no-go between the steps of the run.")
    sub = ap.add_subparsers(dest="gate", required=True)
    d = sub.add_parser("design", help="after python -m crcbpc.design")
    d.add_argument("clinical", type=Path)
    d.add_argument("work", type=Path)
    d.add_argument("--genomic", type=Path, default=None)
    r = sub.add_parser("reconcile", help="after python -m crcbpc.passes")
    r.add_argument("work", type=Path)
    a = ap.parse_args(argv)
    work = check_not_cloud(a.work.resolve())
    if a.gate == "design":
        _, entry = design.prepare(a.clinical, a.genomic)
        checks, title = design_checks(work, entry["entry_shift_days"]), "Go or no-go: design checks"
    else:
        checks, title = reconcile_checks(work), "Go or no-go: passes 1 and 2"
    print(report(checks, title))
    if any(c.status == FAIL for c in checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
