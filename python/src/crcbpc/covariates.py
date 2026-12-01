"""Covariates for the adjusted analyses (sql/04_covariates.sql, plan sections 4c and 9).

    from crcbpc.db import load
    from crcbpc.cohort import build_cohort
    from crcbpc.covariates import build_covariates, missing_data_rule, year_source_counts, year_band_counts, merge_year_bands
    con = load("fixtures/synthetic_v1")
    build_cohort(con)
    build_covariates(con)
    from crcbpc.design import build_analysis_cohort; build_analysis_cohort(con, 0)   # the year bands need it
    print(year_source_counts(con))                    # how each patient's year of diagnosis was worked out
    print(missing_data_rule(con))                     # complete case, or multiple imputation
    print(merge_year_bands(year_band_counts(con)))    # which model band each year band goes into
    print(model_plan(con))                            # both decisions, for the adjusted models in R
"""
from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd

from crcbpc.paths import REPO_ROOT

COVARIATES_SQL = REPO_ROOT / "sql" / "04_covariates.sql"
ADJUSTMENT_SET = ["age_dx", "sex", "center", "location", "year_band"]   # plan 6, pass 3a
YEAR_BANDS = ["2012 or earlier", "2013-2015", "2016-2018"]              # in calendar order
MIN_BAND = 30            # plan 4c: a band with fewer patients is merged before modeling
COMPLETE_CASE_LIMIT = 0.05   # plan 9: complete-case analysis if at most this share has a missing covariate


def build_covariates(con: duckdb.DuckDBPyConnection, sql_file: Path = COVARIATES_SQL) -> None:
    """Run the covariates SQL (after cohort.build_cohort). It makes the table covariates."""
    con.execute(sql_file.read_text(encoding="utf-8"))


def missing_counts(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """For each covariate in the adjustment set, how many eligible patients lack it, and how many lack any.
    Exact counts, for checking only."""
    tests = [f"count(*) FILTER (WHERE {c} IS NULL)" for c in ADJUSTMENT_SET]
    tests.append("count(*) FILTER (WHERE " + " OR ".join(f"{c} IS NULL" for c in ADJUSTMENT_SET) + ")")
    counts = con.execute(f"SELECT {', '.join(tests)}, count(*) FROM covariates").fetchall()[0]
    return pd.DataFrame({"covariate": ADJUSTMENT_SET + ["any"], "missing": counts[:-1], "patients": counts[-1]})


def missing_data_rule(con: duckdb.DuckDBPyConnection, limit: float = COMPLETE_CASE_LIMIT) -> str:
    """Plan section 9: "complete case" if at most `limit` of eligible patients lack any covariate in the
    adjustment set, otherwise "multiple imputation"."""
    any_missing = missing_counts(con).set_index("covariate").loc["any"]
    return "complete case" if any_missing["missing"] / any_missing["patients"] <= limit else "multiple imputation"


def year_source_counts(con: duckdb.DuckDBPyConnection) -> dict[str, int]:
    """Plan section 4c: how many eligible patients were dated from their birth year, how many from the
    year of sequencing, and how many have no year. Exact counts, for checking only: published counts go
    through the privacy rule (section 13)."""
    rows = dict(con.execute("SELECT coalesce(dx_year_source, 'no year'), count(*) FROM covariates GROUP BY 1").fetchall())
    return {source: rows.get(source, 0) for source in ("birth year", "sequencing year", "no year")}


def year_band_counts(con: duckdb.DuckDBPyConnection, rule: str | None = None) -> dict[str, int]:
    """Plan section 4c: the patients in each year band among those in the primary pass 3a model: in the
    analysis (analysis_cohort, after D2), and, under the complete-case `rule` (section 9; worked out here
    unless given), with every covariate in the adjustment set. Patients with no band aren't counted.
    Counts only: the merge rule never looks at outcomes."""
    rule = rule or missing_data_rule(con)
    columns = ADJUSTMENT_SET if rule == "complete case" else ["year_band"]
    known = " AND ".join(f"v.{c} IS NOT NULL" for c in columns)
    rows = dict(con.execute(f"""
        SELECT v.year_band, count(*) FROM covariates AS v
        JOIN analysis_cohort AS a ON a.record_id = v.record_id
        WHERE a.in_analysis AND {known}
        GROUP BY 1""").fetchall())
    return {band: rows.get(band, 0) for band in YEAR_BANDS}


def merge_year_bands(counts: dict[str, int], min_n: int = MIN_BAND) -> dict[str, str]:
    """Plan section 4c: which model band each year band goes into.

    First, an end band with fewer than `min_n` patients merges into the middle band. Then, if the middle
    band (with whatever joined it) still has fewer than `min_n`, it merges with the smaller of its
    remaining neighbors (the earlier one if they tie). Stops if only one band would be left, since the
    year could then not be modeled: a person must decide, and log it as a deviation."""
    early, middle, late = YEAR_BANDS
    blocks = {early: [early], middle: [middle], late: [late]}

    def size(key):
        return sum(counts.get(b, 0) for b in blocks[key])

    for end in (early, late):
        if size(end) < min_n:
            blocks[middle] = sorted(blocks[middle] + blocks.pop(end), key=YEAR_BANDS.index)
    if size(middle) < min_n:
        neighbors = [k for k in (early, late) if k in blocks]
        if neighbors:
            target = min(neighbors, key=size)                    # min() keeps the first of a tie: the earlier
            blocks[target] = sorted(blocks[target] + blocks.pop(middle), key=YEAR_BANDS.index)
    if len(blocks) < 2:
        raise ValueError(f"every year band is small {counts}: the year can't be modeled as planned")
    return {band: band_label(block) for block in blocks.values() for band in block}


def model_plan(con: duckdb.DuckDBPyConnection) -> dict:
    """The covariate decisions pass 3a needs, both made from counts before any outcome is analyzed:
    the missing-data rule (plan section 9) and which model band each year band goes into (4c).
    python -m crcbpc.design saves them for the adjusted models in R (R/adjusted.R)."""
    rule = missing_data_rule(con)
    return {"missing_data_rule": rule, "year_bands": merge_year_bands(year_band_counts(con, rule))}


def band_label(bands: list[str]) -> str:
    """The name of a merged band, from the bands in it (in calendar order)."""
    if len(bands) == 1:
        return bands[0]
    first, last = bands[0], bands[-1]
    end = last.split("-")[-1]
    return f"{end} or earlier" if first == YEAR_BANDS[0] else f"{first.split('-')[0]}-{end}"
