"""The published outputs (plan section 13): every table and figure that may leave the local data folder.

Each one passes the plan's privacy rules before it is written:
- a count from 1 to 10 is shown as "<11", and so is any statistic computed from fewer than 11 people;
- no count from 1 to 10 can be worked out by subtracting published counts, within one table or across
  tables (disclosed() checks every file's counts together, and the step stops if one can);
- curves are aggregate step functions, drawn only where at least 11 patients are at risk, and a group's
  curves are left out if their steps would give away a count the risk table hides (withheld_curves());
- a group whose size counts.csv hides shows no survival estimate at a fixed time, which could give the
  size away (hide_survival_of_hidden_groups()).

    python -m crcbpc.outputs <clinical folder> <work folder> <outputs folder> [--genomic <folder>]

It reads the work folder's results (the R scripts' Parquet files) and rebuilds the counts from the raw
files, as python -m crcbpc.design does. Then check_outputs() reads back everything it wrote.
"""
from __future__ import annotations

import argparse
import html
import json
import math
from dataclasses import dataclass
from pathlib import Path

import duckdb
import pandas as pd

from crcbpc import cohort, design, secondary
from crcbpc.paths import REPO_ROOT
from crcbpc.privacy import MIN_CELL

DAYS_PER_MONTH = 365.25 / 12
ALL = "All patients"
GENOTYPES = ["Wild type", "RAS-mutant", "BRAF V600E"]
MSI_GROUPS = ["MSS/pMMR", "MSI-H/dMMR"]
PASSES = ["naive", "corrected"]
RISK_YEARS = [1, 2, 3, 4, 5]          # every year to 5, so the risk table has a number under each of the figure's ticks
CURVE_MONTHS = 60                    # KM summaries to 5 years (plan section 4)
SMALL = f"<{MIN_CELL}"
NOT_SHOWN = "not shown"              # a count that is 11 or more, hidden so that a smaller one can't be worked out
ROW_LEVEL_COLUMNS = {"record_id", "cpt_genie_sample_id", "tumor_sample_barcode", "sample_id", "patient_id"}
COUNT_COLUMNS = {"patients", "excluded", "remaining", "at_risk", "n"}


def is_small(n) -> bool:
    return 1 <= n < MIN_CELL


# ---- Counts found by subtraction ----
@dataclass(frozen=True)
class Relation:
    """total = the sum of parts. Closed: exactly. Open: plus a remainder that is never published, such as
    the patients not yet entered (naive at risk = corrected at risk + not yet entered)."""
    total: str
    parts: tuple[str, ...]
    closed: bool = True


def disclosed(values: dict[str, int], shown: set[str], relations: list[Relation]) -> list[str]:
    """Every count from 1 to 10 that the shown counts give away. First, every hidden count that can be
    found by subtraction, in as many steps as it takes. Then, for each relation whose total is known,
    what the total leaves over the known parts: the hidden parts together, plus an open relation's
    remainder. Empty means the counts are safe."""
    known = {k: values[k] for k in shown}
    changed = True
    while changed:                                    # a count found in one relation can unlock another
        changed = False
        for r in relations:
            unknown = [k for k in (r.total, *r.parts) if k not in known]
            if r.closed and len(unknown) == 1:
                u = unknown[0]
                known[u] = (sum(known[p] for p in r.parts) if u == r.total
                            else known[r.total] - sum(known[p] for p in r.parts if p != u))
                changed = True
    found = [f"{k} = {v}" for k, v in known.items() if k not in shown and is_small(v)]
    for r in relations:
        if r.total not in known:
            continue
        hidden = [p for p in r.parts if p not in known]
        rest = known[r.total] - sum(known[p] for p in r.parts if p in known)
        if (hidden or not r.closed) and is_small(rest):
            what = " + ".join(hidden + ([] if r.closed else ["the rest"]))
            found.append(f"{r.total} gives away {what} = {rest}")
    return found


def require_safe(values: dict[str, int], shown: set[str], relations: list[Relation], what: str) -> None:
    left = disclosed(values, shown, relations)
    if left:
        raise ValueError(f"{what}: counts below {MIN_CELL} could be worked out ({'; '.join(left)}); "
                         "a person must merge or hide more, and log it")


def show(values: dict[str, int], key: str, shown: set[str]):
    """A count as published: the number, "<11", or "not shown"."""
    if key in shown:
        return values[key]
    return SMALL if is_small(values[key]) else NOT_SHOWN


# ---- The counts: flow, groups, D2, and each analysis's groups ----
def analyses_not_run(work: Path) -> frozenset[str]:
    """Under plan 4b's fallback, SA8 and SA9 are not run (s1_plan.json, written by python -m crcbpc.design)."""
    p = work / design.S1_PLAN_FILE
    if p.exists() and not json.loads(p.read_text(encoding="utf-8"))["sa8_sa9_run"]:
        return frozenset({"SA8", "SA9"})
    return frozenset()


def count_values(con: duckdb.DuckDBPyConnection, not_run: frozenset[str] = frozenset()
                 ) -> tuple[dict[str, int], list[Relation], list[str]]:
    """Every count the outputs could show, the relations between them, and the keys in the order to print.
    Analyses in `not_run` (analyses_not_run) have no counts."""
    flow = cohort.flow(con)
    v = {"eligible": int(flow["remaining"].iloc[-1])}
    g = design.genotype_counts(con)
    v["primary | in the analysis"] = sum(g.values())
    for k in GENOTYPES:
        v[f"primary | {k}"] = g[k]
    s1 = dict(con.execute("SELECT coalesce(msi_mmr, 'not in S1'), count(*) FROM secondary GROUP BY 1").fetchall())
    for k in MSI_GROUPS + ["Unknown", "not in S1"]:
        v[f"S1 | {k}"] = s1.get(k, 0)
    v["S1 | Unknown, or not in S1"] = v["S1 | Unknown"] + v["S1 | not in S1"]
    rel = [Relation("primary | in the analysis", tuple(f"primary | {k}" for k in GENOTYPES)),
           Relation("primary | in the analysis", tuple(f"S1 | {k}" for k in MSI_GROUPS + ["Unknown", "not in S1"])),
           Relation("S1 | Unknown, or not in S1", ("S1 | Unknown", "S1 | not in S1")),
           Relation("eligible", ("primary | in the analysis",), closed=False)]       # D2 may leave some out
    order = ["eligible", "primary | in the analysis"] + [f"primary | {k}" for k in GENOTYPES] \
        + [f"S1 | {k}" for k in MSI_GROUPS] + ["S1 | Unknown", "S1 | not in S1", "S1 | Unknown, or not in S1"]
    d1 = secondary.d1_secondary(con, design.MIN_GROUP)
    for a, rows in d1.groupby("analysis", sort=False):
        groups = MSI_GROUPS if a in ("S1", "SA8", "SA9") else GENOTYPES
        if a == "S1" or a in not_run:
            continue                                   # S1's own groups are above
        n = {groups[0]: int(rows["n_reference"].iloc[0])}
        n |= {c.split(" vs ")[0]: int(x) for c, x in zip(rows["comparison"], rows["n_group"])}
        for k in groups:
            v[f"{a} | {k}"] = n[k]
            order.append(f"{a} | {k}")
        # A sensitivity analysis keeps some of the primary's patients: the difference is a count of people.
        if a == "SA9":                                 # every result: an S1 MSI-H/dMMR tumor stays MSI-H/dMMR
            rel.append(Relation("SA9 | MSI-H/dMMR", ("S1 | MSI-H/dMMR",), closed=False))
        else:
            base = "S1" if a == "SA8" else "primary"
            rel += [Relation(f"{base} | {k}", (f"{a} | {k}",), closed=False) for k in groups]
    return v, rel, order


def publish_counts(values: dict[str, int], relations: list[Relation]) -> set[str]:
    """Which counts are shown. Counts of 1-10 are hidden. S1's Unknown and not-in-S1 patients are shown
    merged if either is small. A sensitivity analysis's group is hidden if it differs from the primary's
    (or S1's) by 1 to 10 patients. Then every relation is checked together."""
    shown = {k for k, n in values.items() if not is_small(n)}
    if is_small(values["S1 | Unknown"]) or is_small(values["S1 | not in S1"]):
        shown -= {"S1 | Unknown", "S1 | not in S1"}
    else:
        shown.discard("S1 | Unknown, or not in S1")
    for r in relations:
        if not r.closed and r.total != "eligible" and is_small(values[r.total] - values[r.parts[0]]):
            shown.discard(r.parts[0] if r.total.split(" | ")[0] in ("primary", "S1") else r.total)
    # Plan section 13, for every group, nested or not (SA9's MSS/pMMR isn't: a later test can move a
    # patient out of it): a secondary or sensitivity analysis's count is shown only if it differs from the
    # primary analysis's (S1's, for SA8 and SA9) by 0 or at least 11.
    for k, x in values.items():
        a, sep, g = k.partition(" | ")
        base = f"{'S1' if a in ('SA8', 'SA9') else 'primary'} | {g}"
        if sep and a not in ("primary", "S1") and base in values and is_small(abs(x - values[base])):
            shown.discard(k)
    require_safe(values, shown, relations, "counts")
    return shown


def counts_table(con: duckdb.DuckDBPyConnection, d2_reported: str, not_run: frozenset[str] = frozenset(),
                 shown: set[str] | None = None) -> pd.DataFrame:
    """counts.csv. `shown` is what publish_together decided; without it, counts.csv is judged on its own."""
    values, relations, order = count_values(con, not_run)
    shown = publish_counts(values, relations) if shown is None else shown
    rows = [{"table": k.split(" | ")[0] if " | " in k else "flow", "group": k.split(" | ")[-1],
             "patients": show(values, k, shown)} for k in order
            if not (k in ("S1 | Unknown", "S1 | not in S1", "S1 | Unknown, or not in S1") and k not in shown)]
    rows.append({"table": "D2", "group": "eligible patients who died within 730 days of their first report",
                 "patients": d2_reported})
    return pd.DataFrame(rows)


# ---- What the plan counts or describes: flags, histology, dating, race and ethnicity, specimen type ----
DESCRIPTIVES = [  # (table, SQL giving (level, count) for the eligible patients)
    ("Histology", """SELECT coalesce(nullif(trim(i.ca_hist_adeno_squamous), ''), 'Blank'), count(*)
                     FROM cohort AS c JOIN index_cancer AS i ON i.record_id = c.record_id
                     WHERE c.excluded_at IS NULL GROUP BY 1"""),
    ("Year of diagnosis worked out from", "SELECT coalesce(dx_year_source, 'no year'), count(*) FROM covariates GROUP BY 1"),
    ("Race and ethnicity", "SELECT coalesce(nullif(race_ethnicity, ''), 'Missing'), count(*) FROM covariates GROUP BY 1"),
    ("Specimen type of the first NGS sample", "SELECT coalesce(nullif(sample_type, ''), 'Missing'), count(*) FROM covariates GROUP BY 1"),
]


def descriptive_values(con: duckdb.DuckDBPyConnection) -> tuple[dict[str, int], list[Relation], list[str]]:
    """The counts the plan reports about the eligible patients (sections 3, 4 and 4c): each flag (kept but
    counted: censored at age 89, a report before diagnosis, a test linked to more than one cancer, a
    report ranked without knowing its time, RAS and BRAF V600E together), then each distribution.
    Exact; publish with descriptives_table."""
    v = {"eligible": int(cohort.flow(con)["remaining"].iloc[-1])}
    rel, order = [], []
    for row in cohort.flags(con).itertuples():
        k = f"Kept but counted | {row.label}"
        v[k] = int(row.patients)
        order.append(k)
        rel.append(Relation("eligible", (k,), closed=False))     # the rest, without the flag, is a count too
    for table, sql in DESCRIPTIVES:
        keys = []
        for level, n in sorted(con.execute(sql).fetchall()):
            k = f"{table} | {level}"
            v[k] = int(n)
            keys.append(k)
        order += keys
        rel.append(Relation("eligible", tuple(keys)))             # each distribution adds up to the eligible
    return v, rel, order


def publish_descriptives(values: dict[str, int], relations: list[Relation]) -> set[str]:
    """Which descriptive counts are shown. The eligible total is published (counts.csv), so a count of 1-10
    is hidden, and in a distribution the next smallest count is hidden too, as often as it takes, so the
    hidden ones can't be worked out from the total (plan section 13: one of them is not published). A flag
    is hidden if the patients without it number 1-10. Then every relation is checked together."""
    shown = {k for k, n in values.items() if not is_small(n)} | {"eligible"}
    for r in relations:
        if not r.closed:
            if is_small(values[r.total] - values[r.parts[0]]):
                shown.discard(r.parts[0])
            continue
        while True:
            hidden = [p for p in r.parts if p not in shown]
            if not hidden or (len(hidden) > 1 and not is_small(sum(values[p] for p in hidden))):
                break
            more = sorted((p for p in r.parts if p in shown and values[p] > 0), key=lambda p: values[p])
            if not more:
                break
            shown.discard(more[0])
    require_safe(values, shown, relations, "descriptives")
    return shown


def descriptives_table(con: duckdb.DuckDBPyConnection, shown: set[str] | None = None) -> pd.DataFrame:
    """descriptives.csv. `shown` is what publish_together decided; without it, the table is judged on its own."""
    values, relations, order = descriptive_values(con)
    shown = publish_descriptives(values, relations) if shown is None else shown
    return pd.DataFrame([{"table": k.split(" | ")[0], "group": k.split(" | ")[1], "patients": show(values, k, shown)}
                         for k in order])


# ---- counts.csv and descriptives.csv, judged together ----
ADENOCARCINOMA = "Histology | Adenocarcinoma"


def cross_relations(counts: dict[str, int], descriptives: dict[str, int]) -> list[Relation]:
    """How the two tables' counts add up across them. SA7 keeps the adenocarcinomas among the patients in the
    analysis, so its groups add up to descriptives.csv's adenocarcinoma count: exactly, if every eligible patient
    is in the analysis; otherwise with a remainder (an open relation)."""
    parts = tuple(f"SA7 | {g}" for g in GENOTYPES)
    if ADENOCARCINOMA not in descriptives or not all(p in counts for p in parts):
        return []
    closed = sum(counts[p] for p in parts) == descriptives[ADENOCARCINOMA]
    return [Relation(ADENOCARCINOMA, parts, closed=closed)]


def hide_across(values: dict[str, int], shown: set[str], relations: list[Relation], cross: list[Relation]) -> set[str]:
    """Hide counts of the tables' `cross` relations' parts, the smallest first, until together the shown counts
    give nothing away (plan section 13). Raises if hiding every part isn't enough."""
    shown = set(shown)
    for r in cross:
        while disclosed(values, shown, relations + cross):
            more = sorted((p for p in r.parts if p in shown and values[p] > 0), key=lambda p: values[p])
            if not more:
                break
            shown.discard(more[0])
    require_safe(values, shown, relations + cross, "counts.csv and descriptives.csv together")
    return shown


def publish_together(con: duckdb.DuckDBPyConnection, not_run: frozenset[str] = frozenset()) -> tuple[set[str], set[str]]:
    """What counts.csv and descriptives.csv show. Each table is judged on its own first, then both together, so a
    count hidden in one can't be worked out with a count shown in the other."""
    cv, cr, _ = count_values(con, not_run)
    dv, dr, _ = descriptive_values(con)
    counts_shown, desc_shown = publish_counts(cv, cr), publish_descriptives(dv, dr)
    values = cv | dv                                   # "eligible" is in both, with the same count
    both = hide_across(values, counts_shown | desc_shown, cr + dr, cross_relations(cv, dv))
    return both & set(cv), both & set(dv)


# ---- The risk table ----
def risk_key(p: str, g: str, y: int) -> str:
    return f"{p} | {g} | {y} y"


def risk_relations(groups: list[str], years: list[int]) -> list[Relation]:
    rel = []
    for y in years:
        rel += [Relation(risk_key(p, ALL, y), tuple(risk_key(p, g, y) for g in groups)) for p in PASSES]
        # Naive at risk counts everyone alive; corrected only those whose report is back. The
        # difference is the patients alive whose report isn't back yet: a count of people too.
        rel += [Relation(risk_key("naive", g, y), (risk_key("corrected", g, y),), closed=False) for g in [ALL] + groups]
    # Naive numbers at risk only fall, since everyone is followed from day 0. So the group's size (counts.csv)
    # minus one, or an earlier one minus a later one, counts the patients who died or were censored in between:
    # people too, across tables (plan section 13).
    for g in [ALL] + groups:
        marks = [group_key(g)] + [risk_key("naive", g, y) for y in years]
        rel += [Relation(a, (b,), closed=False) for i, a in enumerate(marks) for b in marks[i + 1:]]
        # The group's size minus a corrected number at risk counts the patients not in the risk set: people too.
        rel += [Relation(group_key(g), (risk_key("corrected", g, y),), closed=False) for y in years]
    return rel


def group_key(g: str) -> str:
    """A group's size in the risk table's arithmetic: published in counts.csv, not in the risk table."""
    return f"patients | {g}"


def publish_risk(values: dict[str, int], groups: list[str], years: list[int]) -> set[str]:
    """Which numbers at risk are shown: not 1-10; not a naive count that is 1-10 more than the corrected
    one; not a count that is 1-10 fewer than the group's size, nor a naive one 1-10 fewer than a shown
    earlier naive count; and not a total if any of its groups is hidden. Then every relation is checked
    together. `values` may hold the group sizes (group_key), which counts.csv publishes."""
    shown = {k for k, n in values.items() if not is_small(n)}
    for y in years:
        for g in [ALL] + groups:
            if is_small(values[risk_key("naive", g, y)] - values[risk_key("corrected", g, y)]):
                shown.discard(risk_key("naive", g, y))
    for g in [ALL] + groups:
        marks = [k for k in [group_key(g)] + [risk_key("naive", g, y) for y in years] if k in values]
        for i, b in enumerate(marks):
            if b in shown and any(a in shown and is_small(values[a] - values[b]) for a in marks[:i]):
                shown.discard(b)
        if group_key(g) in shown:
            for y in years:
                if is_small(values[group_key(g)] - values[risk_key("corrected", g, y)]):
                    shown.discard(risk_key("corrected", g, y))
    for y in years:
        for p in PASSES:
            if any(risk_key(p, g, y) not in shown for g in groups):
                shown.discard(risk_key(p, ALL, y))
    require_safe(values, shown, risk_relations(groups, years), "risk table")
    return shown


def risk_table(passes: pd.DataFrame, group_n: dict[str, int] | None = None) -> pd.DataFrame:
    """Patients at risk at 1, 2, 3 and 5 years, by pass and group (from R's KM summaries). `group_n`, each
    group's size as counts.csv publishes it, lets the rules check the two tables together."""
    r = passes[passes["quantity"] == "survival"]
    values = {risk_key(x.pass_, x.group, int(x.years)): int(x.n_risk)
              for x in r.rename(columns={"pass": "pass_"}).itertuples()}
    groups = [g for g in GENOTYPES if risk_key("naive", g, 1) in values]
    years = sorted({int(y) for y in r["years"]})
    if group_n:
        values |= {group_key(g): int(group_n[g]) for g in [ALL] + groups}
    shown = publish_risk(values, groups, years)
    return pd.DataFrame([{"pass": p, "group": g, "years": y, "at_risk": show(values, risk_key(p, g, y), shown)}
                         for p in PASSES for g in [ALL] + groups for y in years])


# ---- The curves ----
STEP_COLUMNS = ["pass", "group", "day", "surv", "n_risk", "n_event"]


def years_text(y: int) -> str:
    return f"{y} year" if y == 1 else f"{y} years"


def drawn_steps(curves: pd.DataFrame, group_n: dict[str, int]) -> pd.DataFrame:
    """The KM step functions as they may be drawn: only where at least 11 patients are at risk, to 5 years,
    and only the steps (the times survival drops), plus where each drawn stretch ends. The naive curve starts
    at 1 on day 0, with the whole group at risk. The numbers at risk stay only to judge the steps
    (withheld_curves); they are never published."""
    out = []
    for (p, g), d in curves.groupby(["pass", "group"], sort=False):
        d = d[["day", "surv", "n_risk", "n_event"]].sort_values("day")
        if p == "naive":
            d = pd.concat([pd.DataFrame([{"day": 0.0, "surv": 1.0, "n_risk": group_n[g], "n_event": 0}]), d])
        d = d[(d["n_risk"] >= MIN_CELL) & (d["day"] <= CURVE_MONTHS * DAYS_PER_MONTH)]
        if d.empty:
            continue
        keep = (d["n_event"] > 0) | (d["day"] == d["day"].max()) | ((p == "naive") & (d["day"] == 0))
        out.append(d[keep].assign(**{"pass": p, "group": g}))
    return pd.concat(out, ignore_index=True)[STEP_COLUMNS] if out else pd.DataFrame(columns=STEP_COLUMNS)


def withheld_curves(steps: pd.DataFrame, risk: pd.DataFrame) -> dict[str, str]:
    """The groups whose curves are not published, and why. Each step of a curve gives away its number at
    risk: survival falls by the share of those at risk who died (from 0.60 to 0.57 at one death:
    1 - 0.57/0.60 = 1/20, so 20 at risk), and in a small group the published values are exact enough to
    read it off. So, taking every drawn step's number at risk as known, a group's curves (both passes) are
    withheld if they would give away
      - a number at risk that the risk table hides: the curve in that pass is drawn past that year mark,
        and the next step's number at risk can be the hidden one; or
      - the patients alive whose report isn't back yet, 1 to 10: naive minus corrected at risk at a step
        drawn in both passes, the count plan section 13 protects in the risk table."""
    why = {}
    for g, d in steps.groupby("group", sort=False):
        reasons = []
        for p in PASSES:
            drawn_to = d.loc[d["pass"] == p, "day"].max()
            for y in RISK_YEARS:
                cell = risk.loc[(risk["pass"] == p) & (risk["group"] == g) & (risk["years"] == y), "at_risk"]
                if len(cell) and str(cell.iloc[0]) in (NOT_SHOWN, SMALL) and drawn_to > y * 12 * DAYS_PER_MONTH:
                    reasons.append(f"the {p} number at risk at {years_text(y)}, which the risk table hides")
        ev = d[d["n_event"] > 0]
        naive = ev[ev["pass"] == "naive"].groupby("day")["n_risk"].first()
        corrected = ev[ev["pass"] == "corrected"].groupby("day")["n_risk"].first()
        if any(is_small(naive[t] - corrected[t]) for t in naive.index.intersection(corrected.index)):
            reasons.append("a count of 1 to 10 patients alive whose report isn't back yet")
        if reasons:
            why[g] = "; ".join(reasons)
    return why


def public_curves(curves: pd.DataFrame, group_n: dict[str, int], withheld=()) -> pd.DataFrame:
    """The drawn steps as published: months and survival only, without the groups in `withheld`."""
    s = drawn_steps(curves, group_n)
    s = s[~s["group"].isin(list(withheld))]
    return pd.DataFrame({"pass": s["pass"], "group": s["group"], "months": (s["day"] / DAYS_PER_MONTH).round(2),
                         "survival": s["surv"].astype(float).round(4)}).reset_index(drop=True)


# ---- Estimates and contrasts ----
def group_sizes(con: duckdb.DuckDBPyConnection, not_run: frozenset[str] = frozenset()) -> dict[tuple[str, str], int]:
    """Patients behind each estimate, by analysis and group (exact; used only to decide what is shown)."""
    values, _, _ = count_values(con, not_run)
    n = {}
    for k, x in values.items():
        if " | " in k:
            a, g = k.split(" | ")
            n[(a, g)] = x
    for a in {a for a, _ in n}:
        groups = MSI_GROUPS if a in ("S1", "SA8", "SA9") else GENOTYPES
        n[(a, ALL)] = sum(n.get((a, g), 0) for g in groups)
    return n


def patients_behind(n: dict, analysis: str, group: str) -> int:
    a = analysis.split()[0]
    a = a if (a, ALL) in n else "primary"              # 3a, 3b, conditional, SA2, SA5, SA6: the primary's patients
    if " vs " in group:
        x, y = group.split(" vs ")
        y = {"wild type": "Wild type"}.get(y, y)
        return min(n.get((a, x), 0), n.get((a, y), 0))
    return n.get((a, group), n[(a, ALL)])


def small_group_rule(t: pd.DataFrame, n: dict) -> pd.DataFrame:
    """Blank any estimate from fewer than 11 patients (plan section 13)."""
    t = t.copy()
    few = [patients_behind(n, a, g) < MIN_CELL for a, g in zip(t["analysis"], t["group"])]
    t.loc[few, ["estimate", "lower", "upper"]] = None
    t.loc[few, "note"] = f"fewer than {MIN_CELL} patients"
    return t


SIZE_NOTE = "not shown: counts.csv hides this group's size, and this estimate could give it away"


def hide_survival_of_hidden_groups(t: pd.DataFrame, hidden) -> pd.DataFrame:
    """Blank the survival estimates at fixed times of each (analysis, group) in `hidden`, the groups whose
    size counts.csv doesn't show. When nobody was censored before it, a survival estimate is survivors
    divided by the group's size, so at six significant digits it can pin a hidden size, and with it a count
    of 1 to 10 (plan section 13). Such a group's medians, RMST and contrasts stay: a median is a time and
    RMST an area, and neither is a fraction of the group."""
    t = t.copy()
    in_hidden = pd.Series([(a, g) in hidden for a, g in zip(t["analysis"], t["group"])], index=t.index)
    rows = t["quantity"].str.startswith("survival at") & in_hidden & t["estimate"].notna()
    t.loc[rows, ["estimate", "lower", "upper"]] = None
    t.loc[rows, "note"] = SIZE_NOTE
    return t


SA6_NOTE = "SA6: entry and survival may be dependent (Kendall's tau CI excludes 0)"


def sa6_flagged(work: Path) -> set[str]:
    """The groups SA6 flags (plan sections 8 and 12): the whole cohort and each genotype group are tested."""
    t = _read(work / "r_sa6.parquet")
    return set(t.loc[t["flagged"].astype(bool), "group"])


def touches(group: str, flagged: set[str]) -> bool:
    """A group SA6 flagged, or a comparison with a flagged group on either side."""
    if " vs " in group:
        x, y = group.split(" vs ")
        return x in flagged or {"wild type": "Wild type"}.get(y, y) in flagged
    return group in flagged


def add_note(t: pd.DataFrame, rows: pd.Series, note: str) -> pd.DataFrame:
    t = t.copy()
    old = t.loc[rows, "note"].fillna("")
    t.loc[rows, "note"] = [f"{o}; {note}" if o else note for o in old]
    return t


def flag_sa6(t: pd.DataFrame, flagged: set[str], rows: pd.Series) -> pd.DataFrame:
    """Plan section 12: a flagged group's corrected estimates carry the flag beside them, and so do the
    comparisons it is part of. Only the primary analysis's rows (`rows`): SA6 tests its groups."""
    return add_note(t, rows & t["group"].map(lambda g: touches(g, flagged)), SA6_NOTE)


def estimates_table(work: Path, n: dict, hidden=frozenset()) -> pd.DataFrame:
    """Every estimate, one row each: medians, 3-year RMST and RMST differences (with their bootstrap
    intervals), survival at fixed times, HRs (passes 1, 2, 3a, 3b, and the secondary analyses), and SA5
    (with the split HRs, if they were added) and SA6. A survival estimate at a time with fewer than 11
    patients at risk is left out, as the curve is, and so are the survival estimates of a group whose
    size counts.csv hides (`hidden`: (analysis, group) pairs). SA6's flag goes beside the corrected estimates."""
    rows = []
    z = 1.959963984540054
    rmst = pd.concat([_read(work / "r_rmst.parquet").assign(analysis="primary"),
                      _read(work / "r_secondary_rmst.parquet")], ignore_index=True)
    rmst_ci = {(r.analysis, r.pass_, r.quantity, r.group): (r.value, r.lower, r.upper, r.resamples_missing)
               for r in rmst.rename(columns={"pass": "pass_"}).itertuples()}

    def missing_note(k) -> str:
        m = rmst_ci.get(k, (None, None, None, 0))[3]
        return f"interval not computed: {int(m)} resamples gave no value" if m and m > 0 else ""

    def from_passes(t: pd.DataFrame, analysis: str):
        for (p, g), d in t.groupby(["pass", "group"], sort=False):
            q = dict(zip(d["quantity"], d["value"]))
            if "median" in q:
                rows.append((analysis, p, "median, months", g, q["median"], q.get("median_lower"), q.get("median_upper"), ""))
                k = (analysis, p, "rmst_3y", g)
                _, lo, hi, _ = rmst_ci.get(k, (None, None, None, 0))
                rows.append((analysis, p, "3-year RMST, months", g, q["rmst_3y"], lo, hi, missing_note(k)))
            for s in d[d["quantity"] == "survival"].itertuples():
                ok = s.n_risk >= MIN_CELL
                rows.append((analysis, p, f"survival at {int(s.years)} years", g, s.value if ok else None, None, None,
                             "" if ok else f"fewer than {MIN_CELL} at risk"))
            if "log_hr" in q:
                b, se = q["log_hr"], q["robust_se"]
                rows.append((analysis, p, "HR (robust 95% CI)", g, _exp(b), _exp(b - z * se), _exp(b + z * se), ""))
                k = (analysis, p, "rmst_difference", g)
                if k in rmst_ci:                                # passes 1 and 2: the RMST difference beside the HR
                    v, lo, hi, _ = rmst_ci[k]
                    rows.append((analysis, p, "3-year RMST difference, months", g, v, lo, hi, missing_note(k)))

    passes = _read(work / "r_passes.parquet")
    from_passes(passes[passes["pass"].isin(PASSES)], "primary")
    from_passes(_read(work / "r_adjusted.parquet"), "3a")
    for w in _read(work / "r_weighted.parquet").rename(columns={"pass": "pass_"}).itertuples():
        q = {"median": "median, months", "rmst_3y": "3-year RMST, months", "hr": "HR (robust 95% CI)",
             "rmst_difference": "3-year RMST difference, months"}[w.quantity]
        rows.append(("3b", w.pass_, q, w.group, w.value, w.lower, w.upper, w.note))
    sa5 = _read(work / "r_sa5.parquet")
    g = sa5[sa5["term"] == "GLOBAL"].iloc[0]
    rows.append(("SA5", "corrected", "Schoenfeld test p (global)", ALL, g["p"], None, None,
                 "rejected: HRs split at 12 months added" if g["rejected"] else "not rejected"))
    if g["rejected"]:                                           # plan section 8: the split HRs are added
        if not (work / "r_sa5_split.parquet").exists():
            raise ValueError("SA5 rejected proportional hazards but r_sa5_split.parquet is missing: rerun scripts/r_assumptions.R")
        for s in _read(work / "r_sa5_split.parquet").itertuples():
            rows.append(("SA5", f"corrected, {s.period}", "HR (robust 95% CI)", s.contrast, s.hr, s.lower, s.upper,
                         "split at 12 months"))
    for s in _read(work / "r_sa6.parquet").itertuples():
        rows.append(("SA6", "corrected", "conditional Kendall's tau", s.group, s.tau, s.lower, s.upper,
                     "flagged" if s.flagged else "not flagged"))
        if s.group != ALL:
            rows.append(("SA6", "transformation model", "median, months", s.group, s.median_transformation, None, None,
                         s.warning or ""))
    sec = _read(work / "r_secondary_estimates.parquet")
    for a, t in sec.groupby("analysis", sort=False):
        from_passes(t, a)
    out = pd.DataFrame(rows, columns=["analysis", "pass", "quantity", "group", "estimate", "lower", "upper", "note"])
    out = hide_survival_of_hidden_groups(small_group_rule(out, n), hidden)
    corrected = out["analysis"].isin(["primary", "3a", "3b"]) & out["pass"].str.endswith("corrected")
    return flag_sa6(out, sa6_flagged(work), corrected)


def bias_table(work: Path, n: dict) -> pd.DataFrame:
    """Every naive-minus-corrected contrast with its interval, bar and section 11 label."""
    parts = [("primary", "r_bias.parquet"), ("3a", "r_adjusted_bias.parquet"), ("3b", "r_weighted_bias.parquet"),
             ("conditional on t*", "r_conditional.parquet")]
    frames = []
    for analysis, f in parts:
        t = _read(work / f)
        t.insert(0, "analysis", analysis)
        frames.append(t)
    sec = _read(work / "r_secondary_bias.parquet")
    frames.append(sec)
    t = pd.concat(frames, ignore_index=True)
    t["note"] = t["note"].fillna("") if "note" in t else ""
    t = t[["analysis", "quantity", "group", "estimate", "lower", "upper", "resamples_missing", "bar", "label", "note"]]
    t = small_group_rule(t, n)
    # Each naive-minus-corrected contrast rests on a corrected estimate, so SA6's flag goes beside it too.
    return flag_sa6(t, sa6_flagged(work), t["analysis"].isin(["primary", "3a", "3b", "conditional on t*"]))


# ---- Covariate balance in pass 3b ----
BALANCE_NAMES = {"age_dx": "Age at diagnosis", "age_curve": "Age at diagnosis, spline term"}
BALANCE_PREFIXES = [("sex_", "Sex: "), ("center_", "Center: "), ("location_", "Tumor location: "),
                    ("model_band_", "Year band: ")]
SMD_TARGET = 0.1
BALANCE_TOTALS_PUBLISHED = ("center_", "model_band_")   # traits whose totals s3_delays.csv publishes


def balance_term(term: str) -> str:
    """A propensity-model term as a reader would name it."""
    if term in BALANCE_NAMES:
        return BALANCE_NAMES[term]
    for prefix, label in BALANCE_PREFIXES:
        if term.startswith(prefix):
            return label + term[len(prefix):]
    return term


def balance_table(work: Path) -> pd.DataFrame:
    """balance.csv: pass 3b's covariate balance, which plan section 6 reports whatever it shows. For each
    term of the propensity model, the largest absolute standardized mean difference (SMD) across the pairs
    of genotype groups, before and after weighting, and whether the weighted one meets the target of below
    0.1 (judged unrounded, as R/weighted.R judges it).
    Before weighting, an SMD is plain arithmetic on each group's share of patients, and counts.csv and
    s3_delays.csv publish the group sizes and the totals by center and by year band. At three decimals,
    those SMDs pinned the whole genotype-by-center and genotype-by-band tables, small cells included; at two,
    no small cell was pinned (plan section 13). So they are published to two decimals. After weighting, an
    SMD depends on the fitted weights and can't be worked back to counts: three decimals.
    Each row also names the pair of genotype groups with the largest difference. After weighting, always.
    Before weighting, not for a trait whose totals another table publishes (center and year band, in
    s3_delays.csv): naming the pair there too let the genotype-by-year table be rebuilt exactly."""
    b = _read(work / "r_balance.parquet")
    if not {"pair_before", "pair_after"} <= set(b.columns):
        raise ValueError("r_balance.parquet doesn't name the pairs: rerun scripts/r_weighted.R (workplan step 5.8)")
    after = b["smd_after"].astype(float)
    totals_published = b["term"].str.startswith(BALANCE_TOTALS_PUBLISHED)
    return pd.DataFrame({"term": [balance_term(t) for t in b["term"]],
                         "largest_smd_before": b["smd_before"].astype(float).round(2),
                         "largest_smd_after": after.round(3),
                         "after_below_0.1": after < SMD_TARGET,
                         "largest_pair_before": b["pair_before"].where(~totals_published, NOT_SHOWN),
                         "largest_pair_after": b["pair_after"]})


def _read(path: Path) -> pd.DataFrame:
    return duckdb.execute("SELECT * FROM read_parquet(?)", [str(path)]).df()


def _exp(x):
    return None if x is None or pd.isna(x) else math.exp(x)


# ---- The figure ----
COLORS = {"naive": "#9A5A00", "corrected": "#0C6B77", "ink": "#15202B", "muted": "#56626E", "line": "#D2D9E0"}


def figure_km(curves: pd.DataFrame, risk: pd.DataFrame, withheld=()) -> str:
    """The naive and corrected KM curves for each genotype group, side by side, with the published
    numbers at risk underneath. A group in `withheld` keeps its panel and numbers at risk, with a note
    where its curves would be. Plain SVG: every label is text that can be edited."""
    W, H, PW, PH, L, T = 1000, 400, 260, 200, 80, 50
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="Arial, Helvetica, sans-serif" font-size="12">',
           "<title>Overall survival by genotype group: naive and corrected</title>",
           "<desc>Kaplan-Meier curves from diagnosis, drawn only where at least 11 patients are at risk, and only "
           "for groups whose steps can't give away a count the numbers at risk hide.</desc>",
           f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>']
    for i, g in enumerate(GENOTYPES):
        x0 = L + i * (PW + 50)

        def px(m):
            return x0 + m / CURVE_MONTHS * PW

        def py(s):
            return T + (1 - s) * PH
        out.append(f'<text x="{x0}" y="{T - 14}" font-weight="bold" fill="{COLORS["ink"]}">{html.escape(g)}</text>')
        out.append(f'<line x1="{x0}" y1="{T + PH}" x2="{x0 + PW}" y2="{T + PH}" stroke="{COLORS["muted"]}"/>')
        out.append(f'<line x1="{x0}" y1="{T}" x2="{x0}" y2="{T + PH}" stroke="{COLORS["muted"]}"/>')
        for m in (0, 12, 24, 36, 48, 60):
            out.append(f'<text x="{px(m):.1f}" y="{T + PH + 16}" text-anchor="middle" fill="{COLORS["muted"]}">{m}</text>')
        for s in (0, 0.5, 1):
            out.append(f'<text x="{x0 - 6}" y="{py(s) + 4:.1f}" text-anchor="end" fill="{COLORS["muted"]}">{s:g}</text>')
        for p in PASSES:
            d = curves[(curves["pass"] == p) & (curves["group"] == g)].sort_values("months")
            if d.empty:
                continue
            path = f"M{px(d['months'].iloc[0]):.1f},{py(d['survival'].iloc[0]):.1f}"
            for m, s in zip(d["months"].iloc[1:], d["survival"].iloc[1:]):
                path += f"H{px(m):.1f}V{py(s):.1f}"
            out.append(f'<path d="{path}" fill="none" stroke="{COLORS[p]}" stroke-width="2"/>')
        if g in withheld:
            lines = ("Curves not drawn: their steps", f"would let a count below {MIN_CELL}", "be worked out")
            for k, line in enumerate(lines):
                out.append(f'<text x="{x0 + PW / 2:.1f}" y="{T + PH / 2 - 12 + 16 * k:.1f}" text-anchor="middle" '
                           f'fill="{COLORS["muted"]}">{html.escape(line)}</text>')
        for j, p in enumerate(PASSES):
            y = T + PH + 40 + j * 16
            if i == 0:                                 # the rows are named once, left of the first panel
                out.append(f'<text x="{x0 - 10}" y="{y}" text-anchor="end" fill="{COLORS[p]}">{p}</text>')
            for yr in RISK_YEARS:
                cell = risk[(risk["pass"] == p) & (risk["group"] == g) & (risk["years"] == yr)]["at_risk"]
                txt = "–" if cell.empty or cell.iloc[0] == NOT_SHOWN else str(cell.iloc[0])
                out.append(f'<text x="{px(12 * yr):.1f}" y="{y}" text-anchor="middle" fill="{COLORS[p]}">{html.escape(txt)}</text>')
    note = (f'Months from diagnosis. Numbers at risk at 12, 24, 36, 48 and 60 months; "{SMALL}" is fewer than {MIN_CELL}, '
            f'"–" is hidden so that a smaller count can\'t be worked out.')
    out.append(f'<text x="{L}" y="{H - 40}" fill="{COLORS["muted"]}">{html.escape(note, quote=False)}</text>')
    # SVG collapses repeated spaces, so the gap between the two entries is a shift (dx), not spaces.
    out.append(f'<text x="{L}" y="{H - 22}"><tspan fill="{COLORS["naive"]}">naive: from diagnosis, ignoring the wait for the report</tspan>'
               f'<tspan dx="24" fill="{COLORS["corrected"]}">corrected: at risk only once the report is back</tspan></text>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


# ---- The last check: read back everything written ----
def curves_past_hidden_counts(curves: pd.DataFrame, risk: pd.DataFrame) -> list[str]:
    """Curves drawn past a year mark whose number at risk the risk table hides: the step after the mark
    could give the hidden number away (withheld_curves leaves such curves out)."""
    problems = []
    for (p, g), d in curves.groupby(["pass", "group"], sort=False):
        for y in RISK_YEARS:
            cell = risk.loc[(risk["pass"] == p) & (risk["group"] == g) & (risk["years"].astype(int) == y), "at_risk"]
            if len(cell) and str(cell.iloc[0]) in (NOT_SHOWN, SMALL) and d["months"].astype(float).max() > 12 * y:
                problems.append(f"curves.csv: the {p} curve for {g} is drawn past {years_text(y)}, "
                                "where the risk table hides the number at risk")
    return problems


def survival_of_hidden_sizes(counts: pd.DataFrame, est: pd.DataFrame) -> list[str]:
    """Survival estimates shown for a group whose size counts.csv hides: as survivors divided by the
    group's size, one can give the size away (hide_survival_of_hidden_groups leaves them out)."""
    hidden = {(r.table, r.group) for r in counts.itertuples() if r.patients in (NOT_SHOWN, SMALL)}
    shown = est[est["quantity"].str.startswith("survival at") & (est["estimate"] != "")]
    return [f"estimates.csv: {r.analysis}, {r.group}, {r.quantity} is shown, but counts.csv hides the group's size"
            for r in shown.itertuples() if (r.analysis, r.group) in hidden]


def check_outputs(folder: Path) -> None:
    """Stop if anything in the outputs folder looks row-level or shows a small count: a row-level column
    (a patient or sample ID), a GENIE ID anywhere, a count column holding 1 to 10, a curve drawn past a
    number at risk that the risk table hides, or a survival estimate for a group whose size is hidden."""
    problems = []
    folder = Path(folder)
    read = lambda name: pd.read_csv(folder / name, dtype=str, keep_default_na=False)  # noqa: E731
    if (folder / "curves.csv").exists() and (folder / "risk_table.csv").exists():
        problems += curves_past_hidden_counts(pd.read_csv(folder / "curves.csv"), read("risk_table.csv"))
    if (folder / "counts.csv").exists() and (folder / "estimates.csv").exists():
        problems += survival_of_hidden_sizes(read("counts.csv"), read("estimates.csv"))
    for f in sorted(Path(folder).iterdir()):
        if f.name == "README.md" or (f.is_dir() and f.name == "private"):   # the repository's outputs/ has both
            continue
        if f.suffix not in (".csv", ".svg"):
            problems.append(f"{f.name}: not a table or figure")
            continue
        text = f.read_text(encoding="utf-8")
        if "GENIE-" in text:
            problems.append(f"{f.name}: holds a GENIE ID")
        if f.suffix == ".csv":
            t = pd.read_csv(f, dtype=str, keep_default_na=False)
            for c in t.columns:
                if c.lower() in ROW_LEVEL_COLUMNS:
                    problems.append(f"{f.name}: row-level column {c}")
                if c.lower() in COUNT_COLUMNS:
                    small = [x for x in t[c] if x.strip().isdigit() and is_small(int(x))]
                    if small:
                        problems.append(f"{f.name}: {c} shows {small}")
    if problems:
        raise ValueError("outputs not safe to publish: " + "; ".join(problems))


# ---- All of it ----
def write_outputs(con: duckdb.DuckDBPyConnection, d2_reported: str, work: Path, out: Path) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    passes = _read(work / "r_passes.parquet")
    not_run = analyses_not_run(work)
    counts_shown, desc_shown = publish_together(con, not_run)
    n = group_sizes(con, not_run)
    hidden_sizes = {tuple(k.split(" | ")) for k in count_values(con, not_run)[0] if " | " in k and k not in counts_shown}
    sizes = {g: n[("primary", g)] for g in [ALL] + GENOTYPES}
    risk = risk_table(passes, sizes)
    raw_curves = _read(work / "r_curves.parquet")
    withheld = withheld_curves(drawn_steps(raw_curves, sizes), risk)
    curves = public_curves(raw_curves, sizes, withheld)
    for g in withheld:
        print(f"curves left out for {g}: their steps would give away {withheld[g]}")
    tables = {
        "flow.csv": cohort.public_flow(cohort.flow(con)),
        "counts.csv": counts_table(con, d2_reported, not_run, counts_shown),
        "descriptives.csv": descriptives_table(con, desc_shown),
        "risk_table.csv": risk,
        "curves.csv": curves,
        "estimates.csv": estimates_table(work, n, hidden_sizes),
        "bias.csv": bias_table(work, n),
        "balance.csv": balance_table(work),
        "s3_delays.csv": secondary.public_s3(con),
    }
    written = []
    for name, t in tables.items():
        t.to_csv(out / name, index=False, lineterminator="\n", float_format="%.6g")
        written.append(out / name)
    (out / "figure_km.svg").write_text(figure_km(curves, risk, withheld), encoding="utf-8", newline="\n")
    written.append(out / "figure_km.svg")
    check_outputs(out)
    return written


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Write the publishable tables and figure, privacy rules applied.")
    ap.add_argument("clinical", type=Path)
    ap.add_argument("work", type=Path, help="the local work folder the R scripts wrote to")
    ap.add_argument("outputs", type=Path, help="where the publishable files go")
    ap.add_argument("--genomic", type=Path, default=None)
    a = ap.parse_args(argv)
    work, out = a.work.resolve(), a.outputs.resolve()
    if out == work or work in out.parents:
        raise ValueError("outputs must not go inside the work folder, which holds row-level files")
    fixture = (REPO_ROOT / "fixtures").resolve()
    if (a.clinical.resolve() == fixture or fixture in a.clinical.resolve().parents) and \
            (REPO_ROOT / "outputs").resolve() in [out, *out.parents]:
        raise ValueError("these are made-up data: their results don't belong in the repository's outputs/")
    con, entry = design.prepare(a.clinical, a.genomic)
    for f in write_outputs(con, entry["reported_as"], work, out):
        print("wrote", f)
    print("check_outputs: nothing row-level, no count below", MIN_CELL)


if __name__ == "__main__":
    main()
