"""What the secondary and sensitivity analyses need (sql/06_secondary.sql, plan sections 7 and 8),
D1 for each of them, and S3, the descriptive one.

    from crcbpc import design, secondary
    con, _ = design.prepare("fixtures/synthetic_v1")    # builds sql/06_secondary.sql too
    print(secondary.s2_flow(con))             # exact counts: they stay in the local data folder
    print(secondary.d1_secondary(con, 30))    # who each analysis keeps, by group, and what D1 decides
    print(secondary.public_s3(con))           # S3, with small cells suppressed

The survival analyses themselves run in R (R/secondary.R, scripts/r_secondary.R). R chooses the same
patients from the same table, and stops if its counts differ from the ones written here.
"""
from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd

from crcbpc import cohort, covariates
from crcbpc.paths import REPO_ROOT
from crcbpc.privacy import suppress_small_cells

SECONDARY_SQL = REPO_ROOT / "sql" / "06_secondary.sql"
DAYS_PER_MONTH = 365.25 / 12
# A grouping: (column, groups with the reference first, the reference's name in a comparison's label),
# as in R/passes.R.
GENOTYPE = ("genotype", ["Wild type", "RAS-mutant", "BRAF V600E"], "wild type")
MSI_MMR = ("msi_mmr", ["MSS/pMMR", "MSI-H/dMMR"], "MSS/pMMR")
MSI_MMR_ANY_TIME = ("msi_mmr_any_time", MSI_MMR[1], MSI_MMR[2])

# Who each analysis keeps (a condition on the `secondary` table) and which groups it compares.
# R/secondary.R's SUBSETS says the same; the R script checks that its counts match these.
SUBSETS = {
    "S1": ("msi_mmr IN ('MSS/pMMR', 'MSI-H/dMMR')", MSI_MMR),
    "SA8": ("msi_mmr IN ('MSS/pMMR', 'MSI-H/dMMR') AND NOT discordant", MSI_MMR),
    "SA9": ("msi_mmr_any_time IN ('MSS/pMMR', 'MSI-H/dMMR')", MSI_MMR_ANY_TIME),
    "SA1": ("within_6_months", GENOTYPE),
    "SA3": ("NOT co_mutant", GENOTYPE),
    "SA4": ("NOT (genotype = 'Wild type' AND braf_other)", GENOTYPE),
    "SA7": ("adenocarcinoma", GENOTYPE),
}


def build_secondary(con: duckdb.DuckDBPyConnection, sql_file: Path = SECONDARY_SQL) -> None:
    """Run the secondary SQL, after the analysis cohort and MSI/MMR status are built (design.prepare
    does it in that order). It makes braf_exon, braf_other, first_line, s2_cohort, s2_steps and secondary."""
    con.execute(sql_file.read_text(encoding="utf-8"))


def s2_flow(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    """S2's flow, from the patients in the primary analysis. Exact counts, for checking only."""
    return cohort.flow(con, table="s2_cohort", steps_table="s2_steps", start_label="In the primary analysis")


def group_counts(con: duckdb.DuckDBPyConnection, analysis: str) -> dict[str, int]:
    """Patients the analysis keeps, in each group it compares. Exact counts."""
    if analysis == "S2":
        sql, (column, groups, _) = "SELECT genotype AS g, count(*) FROM s2_cohort WHERE in_analysis GROUP BY 1", GENOTYPE
    else:
        keep, (column, groups, _) = SUBSETS[analysis]
        sql = f"SELECT {column} AS g, count(*) FROM secondary WHERE {keep} GROUP BY 1"
    rows = dict(con.execute(sql).fetchall())
    return {g: rows.get(g, 0) for g in groups}


def d1_secondary(con: duckdb.DuckDBPyConnection, min_n: int) -> pd.DataFrame:
    """D1 for each secondary and sensitivity analysis that compares groups, from counts alone (it is
    never given outcomes): a comparison is fitted if both its groups have at least `min_n` patients,
    and otherwise described, not labeled. One row per comparison."""
    rows = []
    for analysis in ["S1", "SA8", "SA9", "S2", "SA1", "SA3", "SA4", "SA7"]:
        n = group_counts(con, analysis)
        reference, *others = n
        name = GENOTYPE[2] if analysis == "S2" else SUBSETS[analysis][1][2]
        for g in others:
            ok = n[g] >= min_n and n[reference] >= min_n
            rows.append({"analysis": analysis, "comparison": f"{g} vs {name}",
                         "n_reference": n[reference], "n_group": n[g], "decision": "compare" if ok else "descriptive only"})
    return pd.DataFrame(rows)


def s3_delays(con: duckdb.DuckDBPyConnection, year_bands: dict[str, str] | None = None) -> pd.DataFrame:
    """S3: the delay from diagnosis to the first NGS report, in months, among the patients in the primary
    analysis, for all of them and by genotype group, center and year band of diagnosis: how many, and
    the quartiles. A report before diagnosis is a negative delay. The year bands are the merged ones
    pass 3a uses (`year_bands`, from covariates.model_plan unless given), so no band is tiny.
    Exact; publish with public_s3."""
    if year_bands is None:
        year_bands = covariates.model_plan(con)["year_bands"]
    band = "CASE v.year_band " + " ".join(f"WHEN {db_text(k)} THEN {db_text(v)}" for k, v in year_bands.items()) + " END"
    parts = []
    for by, column in [("All patients", "'All patients'"), ("Genotype group", "a.genotype"),
                       ("Center", "v.center"), ("Year band", band)]:
        parts.append(f"""
            SELECT '{by}' AS by, coalesce({column}, 'Missing') AS level, count(*) AS n,
                   quantile_cont(a.report_day, 0.25) / {DAYS_PER_MONTH} AS q1,
                   quantile_cont(a.report_day, 0.50) / {DAYS_PER_MONTH} AS median,
                   quantile_cont(a.report_day, 0.75) / {DAYS_PER_MONTH} AS q3
            FROM analysis_cohort AS a
            JOIN covariates AS v ON v.record_id = a.record_id
            WHERE a.in_analysis
            GROUP BY 1, 2""")
    order = {"All patients": 0, "Genotype group": 1, "Center": 2, "Year band": 3}
    t = con.execute(" UNION ALL ".join(parts)).df()
    t["o"] = t["by"].map(order)
    return t.sort_values(["o", "level"]).drop(columns="o").reset_index(drop=True)


def public_s3(con: duckdb.DuckDBPyConnection, year_bands: dict[str, str] | None = None) -> pd.DataFrame:
    """S3 as it may be published: the quartiles in months to one decimal, and a group of 1-10 patients
    shows "<11", with its quartiles blanked. Stops if a hidden count could be worked out by subtraction:
    the only one hidden in its set of groups, beside the total (plan section 13). Its groups must then be
    merged by hand, and the merge logged."""
    t = s3_delays(con, year_bands).round({"q1": 1, "median": 1, "q3": 1})
    t = suppress_small_cells(t, ["n"], ["q1", "median", "q3"])
    hidden = t[t["n"] == "<11"].groupby("by").size()
    lone = sorted(hidden[hidden == 1].index)
    if lone:
        raise ValueError(f"one hidden count in {lone} could be worked out from the total: merge its groups first")
    return t


def db_text(s: str) -> str:
    """A string written as SQL text."""
    return "'" + s.replace("'", "''") + "'"
