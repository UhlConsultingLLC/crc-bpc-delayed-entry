"""Design checks D1, D2 and D4 (plan section 5), run before any outcome is analyzed. D3, the flow
diagram, is crcbpc.cohort.flow and public_flow.

    from crcbpc import design
    con, entry = design.prepare("fixtures/synthetic_v1")        # cohort rules, MSI/MMR, D2, analysis cohort
    print(entry)                                                # D2: when patients enter
    print(design.d1(design.genotype_counts(con), design.s1_counts(con)))   # which comparisons run
    print(design.d4(con))                                       # the cohort audit (two checks need R)

D4's first and third checks need the R build's files. From the repository folder:
    Rscript scripts/r_build.R fixtures/synthetic_v1 fixtures/synthetic_v1 <work folder>
    python -m crcbpc.design fixtures/synthetic_v1 <work folder>
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import duckdb
import pandas as pd

from crcbpc import cohort, covariates, db, msi, secondary
from crcbpc.paths import REPO_ROOT, check_not_cloud

ANALYSIS_SQL = REPO_ROOT / "sql" / "05_analysis_cohort.sql"
D2_SQL = REPO_ROOT / "sql" / "d2_early_deaths.sql"
GENOTYPE_GROUPS = ["RAS-mutant", "BRAF V600E", "Wild type"]
S1_GROUPS = ["MSI-H/dMMR", "MSS/pMMR"]   # S1's Unknown group is described, not compared
MIN_GROUP = 30     # D1: patients a group needs before its comparison is fitted
TWO_YEARS = 730    # D2: days after the first NGS report
D2_LIMIT = 11      # D2: fewer early deaths than this, and BPC in effect required two years' survival


# ---- D2: did BPC in effect require two years' survival after sequencing? ----
def early_deaths(con: duckdb.DuckDBPyConnection, sql_file: Path = D2_SQL) -> int:
    """D2's count: eligible patients who died less than 730 days after their first NGS report.
    Counted from the report itself, not from the entry day (which moves a report before diagnosis
    to day 0). The query is sql/d2_early_deaths.sql, which the R build runs too. Exact count, for checking."""
    return con.execute(sql_file.read_text(encoding="utf-8"), {"two_years": TWO_YEARS}).fetchall()[0][0]


def d2(con: duckdb.DuckDBPyConnection, limit: int = D2_LIMIT) -> dict:
    """D2: if fewer than `limit` eligible patients died within 730 days of their first report, BPC in
    effect required surviving two years after sequencing. Every analysis then enters patients at
    report + 730 days, a pre-planned change that is logged."""
    n = early_deaths(con)
    required = n < limit
    return {
        "early_deaths": n,                                 # exact: for checking only
        "reported_as": f"<{limit}" if required else str(n),
        "two_years_required": required,
        "entry_shift_days": TWO_YEARS if required else 0,
    }


def build_analysis_cohort(con: duckdb.DuckDBPyConnection, entry_shift_days: int,
                          sql_file: Path = ANALYSIS_SQL) -> None:
    """Make the table analysis_cohort, with entry at the first report (shift 0) or 730 days after it."""
    if entry_shift_days not in (0, TWO_YEARS):
        raise ValueError(f"entry_shift_days must be 0 or {TWO_YEARS}, the two entry rules the plan allows")
    con.execute(sql_file.read_text(encoding="utf-8"), {"entry_shift_days": entry_shift_days})


def left_out(con: duckdb.DuckDBPyConnection) -> int:
    """Eligible patients with no time at risk under D2's entry rule. Exact count, for checking."""
    return con.execute("SELECT count(*) FILTER (WHERE NOT in_analysis) FROM analysis_cohort").fetchall()[0][0]


# ---- D1: is each group big enough? ----
def genotype_counts(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """Patients in each genotype group who are in the analysis. Exact counts."""
    rows = dict(con.execute("SELECT genotype, count(*) FROM analysis_cohort WHERE in_analysis GROUP BY 1").fetchall())
    return {group: rows.get(group, 0) for group in GENOTYPE_GROUPS}


def s1_counts(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """S1 patients in the two compared groups (primary rule), who are in the analysis. Exact counts."""
    rows = dict(con.execute("""
        SELECT m.msi_mmr, count(*)
        FROM msi_mmr AS m
        JOIN analysis_cohort AS a ON a.record_id = m.record_id
        WHERE m.excluded_at IS NULL AND a.in_analysis
        GROUP BY 1""").fetchall())
    return {group: rows.get(group, 0) for group in S1_GROUPS}


def d1(genotype: dict[str, int], s1: dict[str, int], min_n: int = MIN_GROUP) -> dict[str, str]:
    """D1, from patient counts alone (it is never given outcomes): which comparisons are fitted.

    BRAF V600E short of `min_n`: its comparison with wild type is dropped and the group is described
    only; it is never merged with other BRAF variants. Either S1 group short: S1 is descriptive only.
    RAS-mutant or wild type short: the plan gives no answer, so this stops, and a person decides and
    logs a deviation."""
    short = [group for group in ("RAS-mutant", "Wild type") if genotype[group] < min_n]
    if short:
        raise ValueError(f"{short} has fewer than {min_n} patients: the primary analysis can't run as planned")
    return {
        "RAS-mutant vs wild type": "compare",
        "BRAF V600E vs wild type": "compare" if genotype["BRAF V600E"] >= min_n else "descriptive only",
        "S1: MSI-H/dMMR vs MSS/pMMR": "compare" if min(s1[g] for g in S1_GROUPS) >= min_n else "descriptive only",
    }


# ---- D4: the cohort audit ----
# genieBPC's create_analytic_cohort() can apply the first three steps of the flow diagram (D3):
# a BPC Project cancer, stage IV, and the histology rule. Its select_unique_ngs() then picks one
# NGS report per patient. So the two builds are compared there.
GENIEBPC_STEPS = ("index_cancer", "stage_iv", "histology")
GENIEBPC_COLUMNS = ["record_id", "ca_seq", "cpt_genie_sample_id", "picked_at_random"]
BUILD_COLUMNS = ["record_id", "genotype", "entry_day", "exit_day", "event", "in_analysis"]
COVARIATE_COLUMNS = ["record_id", "age_dx", "sex", "center", "location", "year_band"]   # what pass 3a reads


def compare_geniebpc(con: duckdb.DuckDBPyConnection, geniebpc: pd.DataFrame) -> pd.DataFrame:
    """D4's first check, patient by patient. `geniebpc` (made by R/geniebpc.R) has one row per patient
    genieBPC keeps after its stage and histology filters: the cancer it used, the report
    select_unique_ngs() picked (blank if none) and whether it picked at random.

    One row per patient in either build, with `result`:
      "same": the same patient, cancer and report (or no report in either build);
      "not compared: ...": genieBPC can't build the patient the way the plan does (plan section 5, D4):
          the patient's cancers aren't in ca_seq order in the file (genieBPC goes by file order), the
          index cancer's histology is blank (genieBPC can't keep a blank), or genieBPC can't settle the
          first report, because it picked at random, a report's time is withheld (it then picks none),
          or two reports share the first time;
      "differs: ...": anything else. Any of these fails the check.
    Exact; for checking."""
    con.register("geniebpc_build", geniebpc[GENIEBPC_COLUMNS])
    try:
        return con.execute("""
            WITH sql_build AS (     -- patients the SQL keeps after the same three steps
                SELECT c.record_id, c.ca_seq, c.cpt_genie_sample_id, f.n_time_missing,
                       nullif(trim(i.ca_hist_adeno_squamous), '') IS NULL AS blank_histology
                FROM cohort AS c
                LEFT JOIN first_report AS f ON f.record_id = c.record_id
                LEFT JOIN index_cancer AS i ON i.record_id = c.record_id
                WHERE c.excluded_at IS NULL OR NOT list_contains(?, c.excluded_at)
            ),
            out_of_order AS (       -- patients whose cancers aren't in ca_seq order in the file
                SELECT DISTINCT record_id FROM (
                    SELECT record_id, ca_seq < lag(ca_seq) OVER (PARTITION BY record_id ORDER BY rowid) AS earlier
                    FROM raw_cancer)
                WHERE earlier
            ),
            at_first_time AS (      -- each patient's index-cancer reports at the earliest known time
                SELECT r.record_id
                FROM index_cancer AS i
                JOIN raw_report AS r ON r.record_id = i.record_id AND r.ca_seq = i.ca_seq
                WHERE r.dx_cpt_rep_days IS NOT NULL
                QUALIFY r.dx_cpt_rep_days = min(r.dx_cpt_rep_days) OVER (PARTITION BY r.record_id)
            )
            SELECT
                coalesce(s.record_id, g.record_id) AS record_id,
                s.cpt_genie_sample_id AS sql_report,
                g.cpt_genie_sample_id AS geniebpc_report,
                CASE
                    WHEN s.record_id IS NOT NULL AND g.record_id IS NOT NULL AND s.ca_seq IS NOT DISTINCT FROM g.ca_seq
                         AND s.cpt_genie_sample_id IS NOT DISTINCT FROM g.cpt_genie_sample_id THEN 'same'
                    WHEN o.record_id IS NOT NULL THEN 'not compared: cancers not in ca_seq order'
                    WHEN s.record_id IS NULL THEN 'differs: genieBPC build only'
                    WHEN g.record_id IS NULL AND s.blank_histology THEN 'not compared: blank histology'
                    WHEN g.record_id IS NULL THEN 'differs: SQL build only'
                    WHEN s.ca_seq IS DISTINCT FROM g.ca_seq THEN 'differs: index cancer'
                    WHEN coalesce(g.picked_at_random, FALSE) THEN 'not compared: genieBPC picked at random'
                    WHEN g.cpt_genie_sample_id IS NULL AND s.n_time_missing > 0
                        THEN 'not compared: a report time is withheld'
                    WHEN t.n_at_first_time > 1 THEN 'not compared: two reports share the first time'
                    ELSE 'differs: report'
                END AS result
            FROM sql_build AS s
            FULL JOIN geniebpc_build AS g ON g.record_id = s.record_id
            LEFT JOIN (SELECT record_id, count(*) AS n_at_first_time FROM at_first_time GROUP BY 1) AS t
                   ON t.record_id = coalesce(s.record_id, g.record_id)
            LEFT JOIN out_of_order AS o ON o.record_id = coalesce(s.record_id, g.record_id)
            ORDER BY 1""", [list(GENIEBPC_STEPS)]).df()
    finally:
        con.unregister("geniebpc_build")


def compare_builds(con: duckdb.DuckDBPyConnection, other: pd.DataFrame) -> pd.DataFrame:
    """D4's third check: the patients on whom another build's analysis cohort (R's) and this one
    disagree, in who is there or in their genotype group, entry, exit or outcome. Values must match
    exactly: both builds run the same SQL on the same files. Empty = they agree."""
    con.register("other_build", other[BUILD_COLUMNS])
    try:
        return con.execute("""
            SELECT coalesce(a.record_id, b.record_id) AS record_id,
                   a.genotype, b.genotype AS other_genotype,
                   a.entry_day, b.entry_day AS other_entry_day,
                   a.exit_day, b.exit_day AS other_exit_day,
                   a.event, b.event AS other_event,
                   a.in_analysis, b.in_analysis AS other_in_analysis
            FROM analysis_cohort AS a
            FULL JOIN other_build AS b ON b.record_id = a.record_id
            WHERE a.record_id IS NULL OR b.record_id IS NULL      -- in one build only
               OR a.genotype IS DISTINCT FROM b.genotype          -- IS DISTINCT FROM: a blank on one
               OR a.entry_day IS DISTINCT FROM b.entry_day        -- side only counts as a difference
               OR a.exit_day IS DISTINCT FROM b.exit_day
               OR a.event IS DISTINCT FROM b.event
               OR a.in_analysis IS DISTINCT FROM b.in_analysis
            ORDER BY 1""").df()
    finally:
        con.unregister("other_build")


def compare_covariates(con: duckdb.DuckDBPyConnection, other: pd.DataFrame) -> pd.DataFrame:
    """Part of D4's third check: the patients whose covariates (the ones pass 3a reads) differ between
    another build (R's) and this one, or who are in one build only. Empty = they agree."""
    con.register("other_covariates", other[COVARIATE_COLUMNS])
    try:
        differs = " OR ".join(f"a.{c} IS DISTINCT FROM b.{c}" for c in COVARIATE_COLUMNS[1:])
        return con.execute(f"""
            SELECT coalesce(a.record_id, b.record_id) AS record_id
            FROM (SELECT {', '.join(COVARIATE_COLUMNS)} FROM covariates) AS a
            FULL JOIN other_covariates AS b ON b.record_id = a.record_id
            WHERE a.record_id IS NULL OR b.record_id IS NULL OR {differs}
            ORDER BY 1""").df()
    finally:
        con.unregister("other_covariates")


def d4(con: duckdb.DuckDBPyConnection, geniebpc: pd.DataFrame | None = None,
       r_cohort: pd.DataFrame | None = None, r_covariates: pd.DataFrame | None = None) -> pd.DataFrame:
    """D4, always run and reported whatever later results show. One row per check, with status
    "pass", "fail" or "not run". The checks that need R stay "not run" until the R build's results
    (`geniebpc`, `r_cohort`) are passed in. With `r_covariates`, the third check also compares the
    covariates the adjusted models read. Exact; for checking."""
    eligible, bad = con.execute("""
        SELECT count(*),
               count(*) FILTER (WHERE genotype IS NULL OR event IS NULL OR in_analysis IS NULL
                                      OR (in_analysis AND NOT entry_day < exit_day))
        FROM analysis_cohort""").fetchall()[0]
    rows = []
    if geniebpc is None:
        rows.append(("SQL and genieBPC builds agree", "not run", "needs the genieBPC build"))
    else:
        result = compare_geniebpc(con, geniebpc)["result"]
        differ = int(result.str.startswith("differs").sum())
        counts = ", ".join(f"{r} {n}" for r, n in result.value_counts().sort_index().items())
        sql_n = int((result != "differs: genieBPC build only").sum())
        rows.append(("SQL and genieBPC builds agree", "pass" if differ == 0 and len(result) else "fail",
                     f"after the stage and histology steps: SQL {sql_n}, genieBPC {len(geniebpc)}. {counts}"))
    rows.append(("Entry before exit for every patient", "pass" if bad == 0 else "fail",
                 f"{bad} patients with a missing value, or entry on or after exit"))
    if r_cohort is None:
        rows.append(("R and Python builds of the analysis cohort agree", "not run", "needs the R build"))
    else:
        differ = len(compare_builds(con, r_cohort))
        detail = f"Python {eligible} patients, R {len(r_cohort)}; {differ} differ"
        if r_covariates is not None:
            covariates_differ = len(compare_covariates(con, r_covariates))
            differ += covariates_differ
            detail += f"; covariates: {covariates_differ} differ"
        rows.append(("R and Python builds of the analysis cohort agree", "pass" if differ == 0 else "fail", detail))
    return pd.DataFrame(rows, columns=["check", "status", "detail"])


def audit_result(audit: pd.DataFrame) -> str:
    """"failed" if any check failed, "incomplete" if any hasn't run, otherwise "passed"."""
    if (audit["status"] == "fail").any():
        return "failed"
    return "incomplete" if (audit["status"] == "not run").any() else "passed"


# ---- Running the checks ----
R_COHORT_FILE = "r_analysis_cohort.parquet"     # written by scripts/r_build.R
GENIEBPC_FILE = "geniebpc_cohort.parquet"       # written by scripts/r_build.R
R_COVARIATES_FILE = "r_covariates.parquet"      # written by scripts/r_build.R
PY_COHORT_FILE = "py_analysis_cohort.parquet"   # written here: the cohort D4 audited
AUDIT_FILE = "d4_audit.csv"                     # written here; scripts/r_passes.R won't run without it
D1_FILE = "d1.csv"                              # written here: which comparisons are fitted (R/bias.R reads it)
D1_SECONDARY_FILE = "d1_secondary.csv"          # written here: D1 for the secondary analyses (R/secondary.R)
COVARIATE_PLAN_FILE = "covariate_plan.json"     # written here: the missing-data rule and year bands (R/adjusted.R)
S1_PLAN_FILE = "s1_plan.json"                   # written here: plan 4b's choice for S1 (scripts/r_secondary.R)


def prepare(clinical_dir: str | Path, genomic_dir: str | Path | None = None) -> tuple[duckdb.DuckDBPyConnection, dict]:
    """Load the files and build what the design checks need, in the plan's order: the cohort rules,
    the MSI/MMR groups, the covariates, D2, the analysis cohort with D2's entry rule, then what the
    secondary analyses need (sql/06_secondary.sql). Returns the connection and D2's result."""
    con = db.load(clinical_dir, genomic_dir)
    cohort.build_cohort(con)
    msi.build_msi_mmr(con)
    covariates.build_covariates(con)
    entry = d2(con)
    build_analysis_cohort(con, entry["entry_shift_days"])
    secondary.build_secondary(con)
    return con, entry


def read_parquet(con: duckdb.DuckDBPyConnection, path: Path) -> pd.DataFrame | None:
    """A file the R build wrote, or None if it isn't there yet."""
    return con.execute("SELECT * FROM read_parquet(?)", [str(path)]).df() if path.exists() else None


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Design checks D2, D1 and D4, before any outcome is analyzed.")
    ap.add_argument("clinical", type=Path, help="folder with the clinical files (the fixture has both kinds)")
    ap.add_argument("work", type=Path, help="local folder for row-level work files (not cloud-synced)")
    ap.add_argument("--genomic", type=Path, default=None, help="folder with the genomic files, if separate")
    a = ap.parse_args(argv)
    work = check_not_cloud(a.work.resolve())
    work.mkdir(parents=True, exist_ok=True)

    con, entry = prepare(a.clinical, a.genomic)
    print("D2:", entry)
    decisions = d1(genotype_counts(con), s1_counts(con))
    print("D1:", decisions)
    pd.DataFrame(list(decisions.items()), columns=["comparison", "decision"]).to_csv(
        work / D1_FILE, index=False, lineterminator="\n")
    d1_more = secondary.d1_secondary(con, MIN_GROUP)
    print("D1, secondary and sensitivity analyses:")
    print(d1_more.to_string(index=False))
    d1_more.to_csv(work / D1_SECONDARY_FILE, index=False, lineterminator="\n")
    s1 = msi.s1_plan(con, a.genomic or a.clinical)
    print("S1 (plan section 4b):", s1)
    (work / S1_PLAN_FILE).write_text(json.dumps(s1, indent=2) + "\n", encoding="utf-8", newline="\n")
    plan = covariates.model_plan(con)
    print("Covariates:", plan)
    (work / COVARIATE_PLAN_FILE).write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8", newline="\n")
    audit = d4(con, read_parquet(con, work / GENIEBPC_FILE), read_parquet(con, work / R_COHORT_FILE),
               read_parquet(con, work / R_COVARIATES_FILE))
    con.execute(f"COPY analysis_cohort TO {db.sql_text((work / PY_COHORT_FILE).as_posix())} (FORMAT parquet)")
    audit.to_csv(work / AUDIT_FILE, index=False, lineterminator="\n")
    with pd.option_context("display.max_colwidth", None, "display.width", 250):
        print(audit.to_string(index=False))
    print("D4 audit:", audit_result(audit))


if __name__ == "__main__":
    main()
