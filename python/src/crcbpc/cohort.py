"""Apply the cohort rules (sql/02_cohort_rules.sql) and count who leaves at each step (design check D3).

    from crcbpc.db import load
    from crcbpc.cohort import build_cohort, flow, public_flow, flags
    con = load("fixtures/synthetic_v1")
    build_cohort(con)
    print(flow(con))               # exact counts: stays in the local data folder
    print(public_flow(flow(con)))  # safe to publish: no count from 1 to 10, shown or recoverable
    print(flags(con))              # patients kept but counted (exact counts, like flow)
"""
from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd

from crcbpc.paths import REPO_ROOT
from crcbpc.privacy import MIN_CELL

COHORT_SQL = REPO_ROOT / "sql" / "02_cohort_rules.sql"


def build_cohort(con: duckdb.DuckDBPyConnection, sql_file: Path = COHORT_SQL) -> None:
    """Run the cohort SQL. It makes the tables index_cancer, panel_size, first_report, follow_up,
    genotype, cohort_rules, cohort_steps, cohort_flags and cohort."""
    con.execute(sql_file.read_text(encoding="utf-8"))


def flow(con: duckdb.DuckDBPyConnection, table: str = "cohort", steps_table: str = "cohort_steps",
         start_label: str = "Patients in the release") -> pd.DataFrame:
    """Exact counts for each step: how many patients it excludes, and how many remain after it.

    `table` has one row per patient and a column `excluded_at` naming the step they leave at;
    `steps_table` lists the steps in order. The defaults give the main flow; secondary analysis S1
    has its own (crcbpc.msi.s1_flow). Contains small counts, so it is for checking only and is
    never saved to outputs/."""
    start = con.execute(f"SELECT count(*) FROM {table}").fetchall()[0][0]
    steps = con.execute(f"""
        SELECT s.step, s.name, s.label, count(c.record_id) AS excluded
        FROM {steps_table} AS s
        LEFT JOIN {table} AS c ON c.excluded_at = s.name
        GROUP BY s.step, s.name, s.label
        ORDER BY s.step
    """).df()
    steps["remaining"] = start - steps["excluded"].cumsum()
    first = pd.DataFrame([{"step": 0, "name": "start", "label": start_label,
                           "excluded": 0, "remaining": start}])
    return pd.concat([first, steps], ignore_index=True)


def flags(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """For each flag, how many patients who pass every rule so far carry it.

    The plan keeps these patients in the study but counts them. Exact counts, so like flow()
    this is for checking only; small counts are suppressed when outputs are made."""
    table = con.execute("SELECT name, label FROM cohort_flags ORDER BY name").df()
    table["patients"] = [con.execute(f"SELECT count(*) FROM cohort WHERE excluded_at IS NULL AND f_{name}")
                         .fetchall()[0][0] for name in table["name"]]
    return table


def is_small(n: int, min_cell: int = MIN_CELL) -> bool:
    """A count the privacy rule hides: 1 to 10. Zero is shown."""
    return 0 < n < min_cell


def public_flow(flow_table: pd.DataFrame, min_cell: int = MIN_CELL) -> pd.DataFrame:
    """The flow table with steps merged so that no count from 1 to 10 is shown or can be worked out.

    Hiding a small count isn't enough in a flow diagram: if the counts remaining before and after
    a step are shown, the hidden count is their difference. So a step that excludes 1 to 10 people
    is merged with the next step until the merged count is 0 or at least 11. If the last steps are
    still too small, they merge into the step before."""
    start, steps = flow_table.iloc[0], flow_table.iloc[1:]
    blocks: list[dict] = []
    for row in steps.itertuples(index=False):
        if blocks and is_small(blocks[-1]["excluded"], min_cell):      # the open block is still too small
            blocks[-1]["labels"].append(row.label)
            blocks[-1]["excluded"] += int(row.excluded)
        else:
            blocks.append({"labels": [row.label], "excluded": int(row.excluded)})
    while len(blocks) > 1 and is_small(blocks[-1]["excluded"], min_cell):
        last = blocks.pop()
        blocks[-1]["labels"] += last["labels"]
        blocks[-1]["excluded"] += last["excluded"]

    rows, remaining = [{"label": start["label"], "excluded": 0, "remaining": int(start["remaining"])}], int(start["remaining"])
    for b in blocks:
        remaining -= b["excluded"]
        rows.append({"label": "; ".join(b["labels"]), "excluded": b["excluded"], "remaining": remaining})
    out = pd.DataFrame(rows)
    unsafe = [n for n in pd.concat([out["excluded"], out["remaining"]]) if is_small(int(n), min_cell)]
    if unsafe:
        raise ValueError(f"can't publish this flow safely: counts {unsafe} would be shown or recoverable")
    return out
