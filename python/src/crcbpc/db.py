"""Load the BPC files (or the made-up fixture) into DuckDB tables, and check the links between them.

Each file becomes one raw_ table, exactly as released: no rows dropped, no values changed.
Every column the plan uses gets a fixed type (listed in sql/00_raw_files.yml), so DuckDB never
has to guess it. Other columns are read with DuckDB's own guesses. Cohort rules come later, as
SQL on top of these tables.

    from crcbpc.db import load, run_checks
    con = load("fixtures/synthetic_v1")
    print(run_checks(con))
"""
from __future__ import annotations

import re
from pathlib import Path

import duckdb
import yaml

from crcbpc.paths import REPO_ROOT

# Which file each raw table comes from, and the type of every column the plan uses. The list lives in
# sql/00_raw_files.yml, which the R build reads too, so the two builds load the files the same way.
RAW_FILES_YML = REPO_ROOT / "sql" / "00_raw_files.yml"
_SPEC = yaml.safe_load(RAW_FILES_YML.read_text(encoding="utf-8"))

# table: (file name, which folder, {column: type}), for the tables every release has
RAW_FILES = {table: (s["file"], s["folder"], s["types"]) for table, s in _SPEC.items() if not s.get("optional")}
TRUTH = (_SPEC["raw_truth"]["file"], _SPEC["raw_truth"]["types"])  # made-up data only
PANEL_FILES = "data_gene_panel_*.txt"
CHECKS_SQL = REPO_ROOT / "sql" / "01_link_checks.sql"


def sql_text(s: str) -> str:
    """A string written as SQL text: wrapped in single quotes, with any quote inside doubled."""
    return "'" + s.replace("'", "''") + "'"


def read_table_sql(table: str, path: Path, types: dict[str, str]) -> str:
    """The SQL that makes one raw table from one file. A blank or the text NA is a missing value, as in
    genieBPC's reader. sample_size = -1 makes DuckDB look at every row before guessing a column's type,
    so a column that turns to text deep in a file can't stop the load."""
    delim = "\t" if path.suffix == ".txt" else ","
    type_list = ", ".join(f"{sql_text(col)}: {sql_text(t)}" for col, t in types.items())
    return (f"CREATE OR REPLACE TABLE {table} AS\n"
            f"SELECT * FROM read_csv({sql_text(path.as_posix())}, header = true, delim = {sql_text(delim)},\n"
            f"                       nullstr = ['', 'NA'], sample_size = -1,\n"
            f"                       types = {{{type_list}}})")


def read_panel_file(path: Path) -> tuple[str, list[str]]:
    """A gene-panel file ("stable_id: X", "gene_list: A B C ...") as (panel name, genes)."""
    fields = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition(":")
        fields[key.strip()] = value
    genes = [g.strip() for g in fields["gene_list"].split("\t") if g.strip()]
    return fields["stable_id"].strip(), genes


def load(clinical_dir: str | Path, genomic_dir: str | Path | None = None,
         database: str | Path = ":memory:") -> duckdb.DuckDBPyConnection:
    """Make one raw_ table per file, plus raw_panel_gene (one row per panel and gene).

    For the fixture both kinds of file sit in one folder. For the real data, pass the two
    download folders. `database` is a file path to keep the tables, or ":memory:" (the default)."""
    folders = {"clinical": Path(clinical_dir), "genomic": Path(genomic_dir or clinical_dir)}
    con = duckdb.connect(str(database))
    for table, (name, folder, types) in RAW_FILES.items():
        path = folders[folder] / name
        if not path.exists():
            raise FileNotFoundError(f"{table}: no file {path}")
        con.execute(read_table_sql(table, path, types))

    truth = folders["clinical"] / TRUTH[0]
    if truth.exists():
        con.execute(read_table_sql("raw_truth", truth, TRUTH[1]))

    panels = sorted(folders["genomic"].glob(PANEL_FILES))
    if not panels:
        raise FileNotFoundError(f"no gene-panel files ({PANEL_FILES}) in {folders['genomic']}")
    con.execute("CREATE OR REPLACE TABLE raw_panel_gene (panel VARCHAR, gene VARCHAR)")
    for path in panels:
        panel, genes = read_panel_file(path)
        con.executemany("INSERT INTO raw_panel_gene VALUES (?, ?)", [(panel, g) for g in genes])
    return con


def read_checks(sql_file: Path = CHECKS_SQL) -> dict[str, str]:
    """Split a checks file into {check name: query}. Each check starts with a line '-- check: name'."""
    parts = re.split(r"^-- check: *(\S+) *$", sql_file.read_text(encoding="utf-8"), flags=re.M)
    return {name: query.strip().rstrip(";") for name, query in zip(parts[1::2], parts[2::2])}


def scalar(con: duckdb.DuckDBPyConnection, query: str):
    """The single value a query returns. fetchall() reads the result to the end, which
    DuckDB 2.0 requires before the connection can do anything else."""
    return con.execute(query).fetchall()[0][0]


def run_checks(con: duckdb.DuckDBPyConnection, sql_file: Path = CHECKS_SQL) -> dict[str, int]:
    """Run every check and count the rows each one returns. 0 means the check passes."""
    return {name: scalar(con, f"SELECT count(*) FROM ({query})") for name, query in read_checks(sql_file).items()}
