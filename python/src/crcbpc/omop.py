"""The analysis cohort in the OMOP Common Data Model v5.4 (plan section 4d; sql/07_omop.sql).

    from crcbpc import design, omop
    con, _ = design.prepare("fixtures/synthetic_v1")
    omop.build_omop(con)
    print(omop.conformance(con))          # every check should find 0 rows
    print(omop.unmapped(con))             # BPC values with no standard concept: read them, then map them
    print(omop.outside_observation(con))  # events dated before observation starts, as section 4d intends
    omop.build_omop_cohort(con)           # the cohort rebuilt from the OMOP tables alone (sql/08_omop_cohort.sql)
    print(omop.cohort_agreement(con))     # against the cohort the analysis uses: every count should be 0

Or from the command line, to write the tables to the work folder (row-level: they stay local):
    python -m crcbpc.omop <clinical folder> <work folder>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import duckdb
import pandas as pd
import yaml

from crcbpc import db, design, passes
from crcbpc.paths import REPO_ROOT, check_not_cloud

CONCEPTS_YML = REPO_ROOT / "sql" / "omop_concepts.yml"
OMOP_SQL = REPO_ROOT / "sql" / "07_omop.sql"
COHORT_SQL = REPO_ROOT / "sql" / "08_omop_cohort.sql"
TABLES = ["person", "observation_period", "condition_occurrence", "measurement", "drug_exposure", "death"]
EVENT_DATES = {"condition_occurrence": "condition_start_date", "measurement": "measurement_date",
               "drug_exposure": "drug_exposure_start_date", "death": "death_date"}
CONCEPT_COLUMNS = {
    "person": ["gender_concept_id", "race_concept_id", "ethnicity_concept_id"],
    "observation_period": ["period_type_concept_id"],
    "condition_occurrence": ["condition_concept_id", "condition_type_concept_id"],
    "measurement": ["measurement_concept_id", "value_as_concept_id", "measurement_type_concept_id",
                    "meas_event_field_concept_id"],
    "drug_exposure": ["drug_concept_id", "drug_type_concept_id"],
    "death": ["death_type_concept_id"],
}


def concept_map(path: Path = CONCEPTS_YML) -> pd.DataFrame:
    """The concept map as a table: one row per (domain, BPC value)."""
    spec = yaml.safe_load(path.read_text(encoding="utf-8"))
    rows = [{"domain": domain, "source_value": str(value), **entry}
            for domain, entries in spec.items() for value, entry in entries.items()]
    return pd.DataFrame(rows, columns=["domain", "source_value", "concept_id", "concept_name", "vocabulary"])


def build_omop(con: duckdb.DuckDBPyConnection, concepts: Path = CONCEPTS_YML, sql_file: Path = OMOP_SQL) -> None:
    """Load the concept map and build the six tables in the schema cdm (after design.prepare)."""
    m = concept_map(concepts)
    con.execute("CREATE OR REPLACE TABLE omop_concept_map (domain VARCHAR, source_value VARCHAR, "
                "concept_id INTEGER, concept_name VARCHAR, vocabulary VARCHAR)")
    con.executemany("INSERT INTO omop_concept_map VALUES (?, ?, ?, ?, ?)", m.itertuples(index=False, name=None))
    con.execute(sql_file.read_text(encoding="utf-8"))


def left_out(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """What the mapping leaves out, by reason. Exact counts, for checking."""
    q = lambda sql: con.execute(sql).fetchall()[0][0]
    return {
        "patients with no year of diagnosis": q("SELECT count(*) FROM analysis_cohort a LEFT JOIN omop_base b "
                                                "USING (record_id) WHERE b.record_id IS NULL"),
        "regimens with a withheld start": q("SELECT count(*) FROM omop_base b JOIN raw_regimen r ON r.record_id = "
                                            "b.record_id AND r.ca_seq = b.ca_seq WHERE r.dx_reg_start_int IS NULL"),
        "MSI/MMR results with no date": q("SELECT count(*) FROM omop_base b JOIN msi_mmr_result r USING (record_id) "
                                          "WHERE r.dob_result_days IS NULL OR b.dob_ca_dx_days IS NULL"),
    }


# Each check returns the rows that break one rule; 0 rows means it passes.
CHECKS = {
    "person_id_unique":
        "SELECT person_id FROM cdm.person GROUP BY 1 HAVING count(*) > 1",
    "person_required_fields":
        "SELECT person_id FROM cdm.person WHERE gender_concept_id IS NULL OR year_of_birth IS NULL "
        "OR race_concept_id IS NULL OR ethnicity_concept_id IS NULL",
    "year_of_birth_plausible":
        "SELECT person_id FROM cdm.person WHERE year_of_birth NOT BETWEEN 1900 AND 2018",
    "one_observation_period_each":
        "SELECT person_id FROM cdm.observation_period GROUP BY 1 HAVING count(*) > 1",
    "observation_start_before_end":
        "SELECT person_id FROM cdm.observation_period WHERE observation_period_start_date > observation_period_end_date",
    "events_belong_to_a_person":
        " UNION ALL ".join(f"SELECT t.person_id FROM cdm.{t} AS t LEFT JOIN cdm.person AS p USING (person_id) "
                           f"WHERE p.person_id IS NULL" for t in TABLES[1:]),
    "death_ends_observation":
        "SELECT d.person_id FROM cdm.death AS d JOIN cdm.observation_period AS o USING (person_id) "
        "WHERE d.death_date <> o.observation_period_end_date",
    "nothing_after_death":
        " UNION ALL ".join(f"SELECT t.person_id FROM cdm.{t} AS t JOIN cdm.death AS d USING (person_id) "
                           f"WHERE t.{c} > d.death_date" for t, c in EVENT_DATES.items() if t != "death"),
    "concepts_from_the_map":
        " UNION ALL ".join(f"SELECT {c} FROM cdm.{t} WHERE {c} IS NOT NULL AND {c} <> 0 "
                           f"AND {c} NOT IN (SELECT concept_id FROM omop_concept_map)"
                           for t, cols in CONCEPT_COLUMNS.items() for c in cols),
    "drug_end_not_before_start":
        "SELECT person_id FROM cdm.drug_exposure WHERE drug_exposure_end_date < drug_exposure_start_date",
    "stage_points_at_a_diagnosis":
        "SELECT m.person_id FROM cdm.measurement AS m LEFT JOIN cdm.condition_occurrence AS c "
        "ON c.condition_occurrence_id = m.measurement_event_id "
        "WHERE m.measurement_event_id IS NOT NULL AND c.condition_occurrence_id IS NULL",
}


def conformance(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """Run every check; each count should be 0."""
    return {name: db.scalar(con, f"SELECT count(*) FROM ({sql})") for name, sql in CHECKS.items()}


def unmapped(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """Every BPC value that got concept 0, with how many rows carry it. Exact counts, for checking:
    read what each value means before adding it to sql/omop_concepts.yml."""
    return con.execute("""
        SELECT 'gender' AS field, gender_source_value AS value, count(*) AS n_rows FROM cdm.person
            WHERE gender_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'race', race_source_value, count(*) FROM cdm.person WHERE race_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'ethnicity', ethnicity_source_value, count(*) FROM cdm.person
            WHERE ethnicity_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'drug', drug_source_value, count(*) FROM cdm.drug_exposure
            WHERE drug_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'measurement value', value_source_value, count(*) FROM cdm.measurement
            WHERE value_as_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'stage', measurement_source_value, count(*) FROM cdm.measurement
            WHERE measurement_event_id IS NOT NULL AND measurement_concept_id = 0 GROUP BY ALL
        UNION ALL SELECT 'site (mapped to "other")', condition_source_value, count(*) FROM cdm.condition_occurrence
            WHERE condition_concept_id = (SELECT concept_id FROM omop_concept_map
                                          WHERE domain = 'condition' AND source_value = 'other') GROUP BY ALL
        ORDER BY 1, 3 DESC""").df()


def outside_observation(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """Rows dated before their person's observation period starts, by table. Section 4d starts
    observation at the first NGS report, so the diagnosis and anything before the report fall
    outside it on purpose: an analysis that respects observation periods can't count that time."""
    parts = [f"""SELECT '{t}' AS table_name, count(*) AS rows_total,
                        count(*) FILTER (WHERE t.{c} < o.observation_period_start_date) AS before_start,
                        count(*) FILTER (WHERE t.{c} > o.observation_period_end_date) AS after_end
                 FROM cdm.{t} AS t JOIN cdm.observation_period AS o USING (person_id)"""
             for t, c in EVENT_DATES.items()]
    return con.execute(" UNION ALL ".join(parts)).df()


# ---- The cohort rebuilt from the OMOP tables (sql/08_omop_cohort.sql) ----
def build_omop_cohort(con: duckdb.DuckDBPyConnection, sql_file: Path = COHORT_SQL) -> None:
    """Rebuild the analysis cohort, and S2's, from the cdm tables alone (after build_omop)."""
    con.execute(sql_file.read_text(encoding="utf-8"))


def _compare(con: duckdb.DuckDBPyConnection, ours: str, theirs: str, columns: list[str]) -> dict[str, int]:
    """Patients in only one of two cohorts, and patients whose value differs, column by column. Days are
    compared after rounding the SQL build's down, as the OMOP dates were (17.3)."""
    q = lambda sql: db.scalar(con, sql)
    out = {"only in the OMOP build": q(f"SELECT count(*) FROM {ours} o ANTI JOIN {theirs} t USING (record_id)"),
           "only in the SQL build": q(f"SELECT count(*) FROM {theirs} t ANTI JOIN {ours} o USING (record_id)")}
    for c in columns:
        theirs_c = f"floor(t.{c})" if c.endswith("_day") else f"t.{c}"
        out[f"{c} differs"] = q(f"SELECT count(*) FROM {ours} o JOIN {theirs} t USING (record_id) "
                                f"WHERE o.{c} IS DISTINCT FROM {theirs_c}")
    return out


def cohort_agreement(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """The OMOP cohort against the analysis cohort, and S2's against S2's, patient for patient: who is
    in each, their genotype group, entry, exit and outcome. Every count should be 0."""
    main = _compare(con, "results.analysis_cohort", "(SELECT * FROM analysis_cohort WHERE in_analysis)",
                    ["genotype", "entry_day", "exit_day", "event"])
    s2 = _compare(con, "(SELECT * FROM results.s2_cohort WHERE in_analysis)", "(SELECT * FROM s2_cohort WHERE in_analysis)",
                  ["start_day", "entry_day", "exit_day", "event"])
    return {f"cohort: {k}": v for k, v in main.items()} | {f"S2: {k}": v for k, v in s2.items()}


def rounded(con: duckdb.DuckDBPyConnection) -> int:
    """Patients whose exit isn't a whole number of days in the SQL build (the age-89 censoring time),
    so the OMOP build's exit is earlier by part of a day. Exact count, for checking."""
    return db.scalar(con, "SELECT count(*) FROM analysis_cohort WHERE in_analysis AND exit_day <> floor(exit_day)")


def estimates_agreement(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """Passes 1 and 2 (the Python re-derivation) run on both cohorts: every estimate from the OMOP
    cohort beside the same estimate from the analysis cohort, with the difference."""
    ours = passes.pass_estimates(con.execute("SELECT * FROM results.analysis_cohort").df())
    theirs = passes.pass_estimates(con.execute("SELECT * FROM analysis_cohort").df())
    key = ["pass", "quantity", "group", "years"]
    m = ours.merge(theirs, on=key, how="outer", suffixes=("_omop", "_sql"), indicator=True)
    m["difference"] = (m["value_omop"] - m["value_sql"]).abs()
    return m


def export(con: duckdb.DuckDBPyConnection, work: Path) -> list[Path]:
    """Write the six tables to the work folder as Parquet (row-level: local only)."""
    out = []
    for t in TABLES:
        path = work / f"omop_{t}.parquet"
        con.execute(f"COPY cdm.{t} TO {db.sql_text(path.as_posix())} (FORMAT parquet)")
        out.append(path)
    return out


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Map the analysis cohort to OMOP CDM v5.4 and check it.")
    ap.add_argument("clinical", type=Path)
    ap.add_argument("work", type=Path, help="local folder for row-level work files (not cloud-synced)")
    ap.add_argument("--genomic", type=Path, default=None)
    a = ap.parse_args(argv)
    work = check_not_cloud(a.work.resolve())
    work.mkdir(parents=True, exist_ok=True)
    con, _ = design.prepare(a.clinical, a.genomic)
    build_omop(con)
    for t in TABLES:
        print(f"cdm.{t}: {db.scalar(con, f'SELECT count(*) FROM cdm.{t}')} rows")
    print("left out:", left_out(con))
    checks = conformance(con)
    print("conformance:", checks)
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print("unmapped values (concept 0):")
        print(unmapped(con).to_string(index=False))
        print("dated outside the observation period:")
        print(outside_observation(con).to_string(index=False))
    for f in export(con, work):
        print("wrote", f)
    if any(checks.values()):
        raise SystemExit("conformance checks failed: " + ", ".join(k for k, v in checks.items() if v))
    build_omop_cohort(con)
    agree = cohort_agreement(con)
    print("cohort rebuilt from OMOP, against the SQL build:", agree)
    print("exits rounded down to a whole day:", rounded(con))
    est = estimates_agreement(con)
    print(f"passes 1 and 2 on both cohorts: {len(est)} estimates, largest difference {est['difference'].max():.3g}")
    if any(agree.values()):
        raise SystemExit("the OMOP cohort differs from the SQL build: " + ", ".join(k for k, v in agree.items() if v))


if __name__ == "__main__":
    main()
