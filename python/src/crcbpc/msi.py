"""MSI/MMR status for secondary analysis S1 (sql/03_msi_mmr.sql, plan section 4b).

    from crcbpc.db import load
    from crcbpc.cohort import build_cohort
    from crcbpc.msi import build_msi_mmr, s1_flow, s1_groups, needs_tmb_fallback
    con = load("fixtures/synthetic_v1")
    build_cohort(con)
    build_msi_mmr(con)
    print(s1_flow(con))             # exact counts: stays in the local data folder
    print(s1_groups(con))           # exact counts, by the primary rule and by SA9's
    print(needs_tmb_fallback(con))  # False: S1 uses MSI/MMR status as planned
"""
from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd

from crcbpc import cohort
from crcbpc.paths import REPO_ROOT

MSI_SQL = REPO_ROOT / "sql" / "03_msi_mmr.sql"
GROUPS = ["MSI-H/dMMR", "MSS/pMMR", "Unknown"]
UNKNOWN_LIMIT = 0.30    # plan 4b: if more than this share of S1 patients is Unknown, S1 uses the TMB fallback


def build_msi_mmr(con: duckdb.DuckDBPyConnection, sql_file: Path = MSI_SQL) -> None:
    """Run the MSI/MMR SQL (after cohort.build_cohort). It makes the tables msi_mmr_label,
    colorectal_report, msi_mmr_result, msi_mmr and s1_steps.

    Stops if a result label isn't one the SQL knows: what it means has to be read in the data
    guide and added by hand, never guessed."""
    con.execute(sql_file.read_text(encoding="utf-8"))
    unknown = con.execute("SELECT DISTINCT test, label FROM msi_mmr_result WHERE reading IS NULL ORDER BY ALL").fetchall()
    if unknown:
        raise ValueError(f"result labels the SQL doesn't know; add them to msi_mmr_label: {unknown}")


def s1_flow(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """S1's flow, from the eligible cohort. Exact counts, for checking only (publish with cohort.public_flow)."""
    return cohort.flow(con, table="msi_mmr", steps_table="s1_steps", start_label="Eligible for the primary analysis")


def s1_groups(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """Patients in each S1 group: by the primary rule (results by the first report) and by SA9's
    (every result). Exact counts, for checking only."""
    s1 = con.execute("SELECT msi_mmr, msi_mmr_any_time FROM msi_mmr WHERE excluded_at IS NULL").df()
    return pd.DataFrame({"by_first_report": s1["msi_mmr"].value_counts(),
                         "any_time": s1["msi_mmr_any_time"].value_counts()}).reindex(GROUPS, fill_value=0)


def needs_tmb_fallback(con: duckdb.DuckDBPyConnection, limit: float = UNKNOWN_LIMIT) -> bool:
    """Plan 4b's fallback: True if more than `limit` of S1 patients are Unknown by the primary rule."""
    groups = s1_groups(con)["by_first_report"]
    return bool(groups["Unknown"] / groups.sum() > limit)


# TMB needs each panel's coding size (plan 4b). A panel coverage file would give it: GENIE's genomic_information
# file, or a BED file of the regions covered. The gene-panel files list genes only.
PANEL_SIZE_FILES = ("genomic_information*", "*.bed")
S1_BY_STATUS, S1_DESCRIPTIVE, S1_TMB = "MSI/MMR status", "descriptive only", "TMB"


def panel_sizes_given(genomic_dir: str | Path) -> bool:
    return any(next(Path(genomic_dir).glob(p), None) is not None for p in PANEL_SIZE_FILES)


def s1_plan(con: duckdb.DuckDBPyConnection, genomic_dir: str | Path, limit: float = UNKNOWN_LIMIT) -> dict:
    """Plan 4b's choice for S1, made before any outcome is analyzed. With 30% or fewer Unknown, S1 compares the
    MSI/MMR groups, and SA8 and SA9 run. With more, the fallback: SA8 and SA9 are not run, and S1 compares TMB if
    the genomic files give panel sizes (that code isn't written, so the design gate stops), or else "S1 is
    descriptive only"."""
    fallback = needs_tmb_fallback(con, limit)
    sizes = panel_sizes_given(genomic_dir)
    s1 = S1_BY_STATUS if not fallback else (S1_TMB if sizes else S1_DESCRIPTIVE)
    return {"unknown_over_30_percent": fallback, "panel_sizes_given": sizes, "s1": s1, "sa8_sa9_run": not fallback}
