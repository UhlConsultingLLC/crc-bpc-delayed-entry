"""Checks on the published outputs (crcbpc/outputs.py, plan section 13)."""
import xml.etree.ElementTree as ET

import duckdb
import pandas as pd
import pytest

from crcbpc import design, outputs
from crcbpc import synthetic as syn
from crcbpc.outputs import ALL, NOT_SHOWN, Relation, disclosed

FIXTURE = syn.DEFAULT_OUT
NS = NOT_SHOWN


@pytest.fixture(scope="module")
def con():
    c, _ = design.prepare(FIXTURE)
    return c


# ---- Counts found by subtraction (hand-made) ----
def test_a_lone_hidden_count_is_found_by_subtraction():
    values = {"T": 30, "A": 24, "B": 6}
    assert disclosed(values, {"T", "A"}, [Relation("T", ("A", "B"))]) == ["B = 6"]
    assert disclosed(values, {"A"}, [Relation("T", ("A", "B"))]) == []          # hide the total too: safe


def test_two_hidden_counts_are_safe_only_if_their_sum_is_not_small():
    rel = [Relation("T", ("A", "B", "C"))]
    assert disclosed({"T": 40, "A": 27, "B": 6, "C": 7}, {"T", "A"}, rel) == []   # 13 together: like a merged count
    assert disclosed({"T": 34, "A": 27, "B": 3, "C": 4}, {"T", "A"}, rel) == ["T gives away B + C = 7"]


def test_an_open_relation_gives_away_its_remainder():
    """Naive at risk minus corrected at risk: the patients alive whose report isn't back yet."""
    rel = [Relation("naive", ("corrected",), closed=False)]
    assert disclosed({"naive": 25, "corrected": 22}, {"naive", "corrected"}, rel) == ["naive gives away the rest = 3"]
    assert disclosed({"naive": 104, "corrected": 104}, {"naive", "corrected"}, rel) == []     # 0 is not small


def test_subtraction_can_take_several_steps():
    """Hiding the naive count isn't enough if the naive total and the other groups give it back."""
    rel = [Relation("nAll", ("nA", "nB")), Relation("nB", ("cB",), closed=False)]
    values = {"nAll": 300, "nA": 275, "nB": 25, "cB": 22}
    assert disclosed(values, {"nAll", "nA", "cB"}, rel) == ["nB gives away the rest = 3"]
    assert disclosed(values, {"nA", "cB"}, rel) == []


def test_a_count_found_in_one_relation_can_unlock_another():
    """T and A give B; then B and C give D. The relations are listed so that one pass can't find D."""
    rel = [Relation("B", ("C", "D")), Relation("T", ("A", "B"))]
    values = {"T": 100, "A": 60, "B": 40, "C": 35, "D": 5}
    assert disclosed(values, {"T", "A", "C"}, rel) == ["D = 5"]


# ---- The risk table: the made-up data's own numbers at risk at 1, 2, 3 and 5 years ----
TEST_YEARS = [1, 2, 3, 5]      # the years these made-up tables give; the rules don't depend on which years they are
RISK = {("corrected", ALL): [461, 357, 223, 48], ("corrected", "Wild type"): [208, 165, 104, 23],
        ("corrected", "RAS-mutant"): [231, 185, 115, 25], ("corrected", "BRAF V600E"): [22, 7, 4, 0],
        ("naive", ALL): [550, 373, 224, 48], ("naive", "Wild type"): [247, 172, 104, 23],
        ("naive", "RAS-mutant"): [278, 194, 116, 25], ("naive", "BRAF V600E"): [25, 7, 4, 0]}
SHOWN = {("corrected", ALL): [461, NS, NS, 48], ("corrected", "Wild type"): [208, 165, 104, 23],
         ("corrected", "RAS-mutant"): [231, 185, 115, 25], ("corrected", "BRAF V600E"): [22, "<11", "<11", 0],
         ("naive", ALL): [NS, NS, NS, 48], ("naive", "Wild type"): [247, NS, 104, 23],
         ("naive", "RAS-mutant"): [278, NS, NS, 25], ("naive", "BRAF V600E"): [NS, "<11", "<11", 0]}


def risk_rows():
    return pd.DataFrame([{"pass": p, "quantity": "survival", "group": g, "years": y, "value": 0.5, "n_risk": n}
                         for (p, g), ns in RISK.items() for y, n in zip(TEST_YEARS, ns)])


def test_the_risk_table_covers_every_year_the_figure_marks():
    """The figure marks 12, 24, 36, 48 and 60 months, so the risk table has a number (or its reason) under each."""
    assert outputs.RISK_YEARS == [1, 2, 3, 4, 5]


def test_the_risk_table_on_the_made_up_numbers():
    t = outputs.risk_table(risk_rows())
    got = {(r.pass_, r.group): [] for r in t.rename(columns={"pass": "pass_"}).itertuples()}
    for r in t.rename(columns={"pass": "pass_"}).itertuples():
        got[(r.pass_, r.group)].append(r.at_risk)
    assert got == SHOWN


def test_the_risk_table_rules_leave_nothing_to_subtract_in_500_random_tables():
    """Small groups, small gaps between naive and corrected, at every time: whatever the numbers, the
    published cells give no count from 1 to 10 away (publish_risk would stop if they did)."""
    import random
    rng = random.Random(20261108)
    groups = ["Wild type", "RAS-mutant", "BRAF V600E"]
    for _ in range(500):
        values = {}
        for g in groups:
            naive = rng.randint(0, 120)
            for y in outputs.RISK_YEARS:                     # a naive number at risk only falls over time
                naive = max(0, naive - rng.choice([0, rng.randint(1, 10), rng.randint(11, 40)]))
                values[outputs.risk_key("naive", g, y)] = naive
                values[outputs.risk_key("corrected", g, y)] = max(0, naive - rng.choice([0, rng.randint(1, 10), rng.randint(11, 40)]))
        for y in outputs.RISK_YEARS:
            for p in outputs.PASSES:
                values[outputs.risk_key(p, ALL, y)] = sum(values[outputs.risk_key(p, g, y)] for g in groups)
        shown = outputs.publish_risk(values, groups, outputs.RISK_YEARS)
        assert not any(outputs.is_small(values[k]) for k in shown)


def made_up_risk_values(sizes: bool = True) -> dict[str, int]:
    """Made-up numbers at risk at 1, 2, 3 and 5 years, with each group's size if `sizes`."""
    values = {}
    for g, n, naive, corrected in (("Wild type", 300, [260, 220, 170, 60], [150, 150, 120, 40]),
                                   ("RAS-mutant", 330, [290, 190, 110, 30], [170, 140, 80, 20]),
                                   ("BRAF V600E", 40, [31, 15, 5, 0], [18, 12, 4, 0])):
        if sizes:
            values[outputs.group_key(g)] = n
        for y, a, c in zip(TEST_YEARS, naive, corrected):
            values[outputs.risk_key("naive", g, y)], values[outputs.risk_key("corrected", g, y)] = a, c
    if sizes:
        values[outputs.group_key(ALL)] = sum(values[outputs.group_key(g)] for g in outputs.GENOTYPES)
    for p in outputs.PASSES:
        for y in TEST_YEARS:
            values[outputs.risk_key(p, ALL, y)] = sum(values[outputs.risk_key(p, g, y)] for g in outputs.GENOTYPES)
    return values


def test_a_number_at_risk_1_to_10_below_the_group_size_is_hidden():
    """counts.csv shows the group's 40 patients, so showing 31 at risk at 1 year would give away the 9 who died
    or were censored in the first year (plan section 13: subtraction across tables)."""
    braf_1y, all_1y = outputs.risk_key("naive", "BRAF V600E", 1), outputs.risk_key("naive", ALL, 1)
    alone = outputs.publish_risk(made_up_risk_values(sizes=False), outputs.GENOTYPES, TEST_YEARS)
    assert braf_1y in alone                                           # the risk table on its own looks safe
    shown = outputs.publish_risk(made_up_risk_values(), outputs.GENOTYPES, TEST_YEARS)
    assert braf_1y not in shown and all_1y not in shown               # the total goes with its hidden group
    assert outputs.risk_key("naive", "Wild type", 1) in shown


def test_with_group_sizes_the_risk_table_rules_leave_nothing_to_subtract_in_500_random_tables():
    """Made-up group sizes and numbers at risk, with small drops anywhere: publish_risk would stop if the cells
    it shows, beside the group sizes, gave away a count from 1 to 10."""
    import random
    rng = random.Random(20261111)
    drop = lambda: rng.choice([0, rng.randint(1, 10), rng.randint(11, 60)])
    for _ in range(500):
        values = {}
        for g in outputs.GENOTYPES:
            n = naive = rng.randint(11, 300)
            values[outputs.group_key(g)] = n
            for y in outputs.RISK_YEARS:
                naive = max(0, naive - drop())                       # a naive number at risk only falls
                values[outputs.risk_key("naive", g, y)] = naive
                values[outputs.risk_key("corrected", g, y)] = max(0, naive - drop())
        values[outputs.group_key(ALL)] = sum(values[outputs.group_key(g)] for g in outputs.GENOTYPES)
        for p in outputs.PASSES:
            for y in outputs.RISK_YEARS:
                values[outputs.risk_key(p, ALL, y)] = sum(values[outputs.risk_key(p, g, y)] for g in outputs.GENOTYPES)
        shown = outputs.publish_risk(values, outputs.GENOTYPES, outputs.RISK_YEARS)
        assert not any(outputs.is_small(values[k]) for k in shown)


# ---- The counts ----
def test_counts_on_the_fixture(con):
    t = outputs.counts_table(con, "292")
    shown = {(r.table, r.group): r.patients for r in t.itertuples()}
    assert shown[("primary", "in the analysis")] == 658
    assert shown[("S1", "Unknown, or not in S1")] == 177            # 171 + the 6 S1 sets aside, merged
    assert ("S1", "Unknown") not in shown and ("S1", "not in S1") not in shown
    hidden = {k for k, v in shown.items() if v == NS}                # each differs from the primary by 1-10
    assert hidden == {("S2", "BRAF V600E"), ("SA1", "BRAF V600E"), ("SA3", "RAS-mutant"), ("SA4", "Wild type"),
                      ("SA7", "BRAF V600E"), ("SA8", "MSI-H/dMMR"), ("SA9", "MSI-H/dMMR")}
    assert shown[("SA3", "Wild type")] == 296 and shown[("SA9", "MSS/pMMR")] == 487
    assert shown[("D2", "eligible patients who died within 730 days of their first report")] == "292"


def test_sa8_and_sa9_have_no_counts_when_section_4b_leaves_them_unrun(con, tmp_path):
    """Under plan 4b's fallback, SA8 and SA9 aren't run, so the counts table doesn't list them."""
    assert outputs.analyses_not_run(tmp_path) == frozenset()               # no s1_plan.json: both run
    (tmp_path / design.S1_PLAN_FILE).write_text('{"s1": "descriptive only", "sa8_sa9_run": false}', encoding="utf-8")
    not_run = outputs.analyses_not_run(tmp_path)
    assert not_run == {"SA8", "SA9"}
    t = outputs.counts_table(con, "292", not_run)
    assert set(t["table"]) & {"SA8", "SA9"} == set()
    assert {"S1", "SA1", "SA3", "SA4", "SA7", "S2"} <= set(t["table"])
    assert ("SA8", "MSI-H/dMMR") not in outputs.group_sizes(con, not_run)


def test_a_count_hidden_in_counts_csv_cant_be_worked_out_with_descriptives_csv():
    """Made-up numbers. SA7 (adenocarcinoma only) hides its BRAF V600E count, which differs from the primary's by
    1-10. But descriptives.csv shows the adenocarcinoma count, and SA7's groups add up to it, so subtraction
    finds 433 - 170 - 230 = 33, and with it the 40 - 33 = 7 BRAF V600E tumors that aren't adenocarcinomas."""
    cv = {"primary | Wild type": 200, "primary | RAS-mutant": 260, "primary | BRAF V600E": 40,
          "SA7 | Wild type": 170, "SA7 | RAS-mutant": 230, "SA7 | BRAF V600E": 33}
    cr = [Relation(f"primary | {g}", (f"SA7 | {g}",), closed=False) for g in outputs.GENOTYPES]
    dv = {outputs.ADENOCARCINOMA: 433}
    shown = (set(cv) - {"SA7 | BRAF V600E"}) | {outputs.ADENOCARCINOMA}
    cross = outputs.cross_relations(cv, dv)
    assert cross == [Relation(outputs.ADENOCARCINOMA, tuple(f"SA7 | {g}" for g in outputs.GENOTYPES))]
    values = cv | dv
    assert disclosed(values, shown, cr + cross)                       # each table alone looks safe
    safe = outputs.hide_across(values, shown, cr, cross)
    assert safe == shown - {"SA7 | Wild type"}                        # the next smallest SA7 group is hidden too
    assert not disclosed(values, safe, cr + cross)


def test_with_a_remainder_the_cross_table_relation_is_open():
    cv = {f"SA7 | {g}": 100 for g in outputs.GENOTYPES}
    assert outputs.cross_relations(cv, {outputs.ADENOCARCINOMA: 300})[0].closed
    assert not outputs.cross_relations(cv, {outputs.ADENOCARCINOMA: 320})[0].closed   # D2 left some out
    assert outputs.cross_relations(cv, {}) == []


def test_counts_and_descriptives_are_judged_together_on_the_fixture(con):
    counts_shown, desc_shown = outputs.publish_together(con)
    cv, cr, _ = outputs.count_values(con)
    dv, dr, _ = outputs.descriptive_values(con)
    assert outputs.cross_relations(cv, dv)                            # SA7's groups add up to the adenocarcinomas
    assert counts_shown <= outputs.publish_counts(cv, cr)             # judged together, a table can only hide more
    assert desc_shown <= outputs.publish_descriptives(dv, dr)
    assert not disclosed(cv | dv, counts_shown | desc_shown, cr + dr + outputs.cross_relations(cv, dv))


def test_showing_s1s_unknown_group_would_give_away_who_s1_sets_aside(con):
    values, relations, _ = outputs.count_values(con)
    shown = outputs.publish_counts(values, relations) | {"S1 | Unknown"}
    assert disclosed(values, shown, relations) == ["S1 | not in S1 = 6"]


# ---- The curves ----
def test_curves_are_drawn_only_where_11_or_more_are_at_risk():
    d = pd.DataFrame({"pass": "corrected", "group": "Wild type",
                      "day": [10, 20, 30, 40, 50, 60, 70, 2000],
                      "surv": [0.9, 0.9, 0.8, 0.7, 0.7, 0.6, 0.5, 0.1],
                      "n_risk": [5, 12, 11, 15, 13, 12, 10, 40],
                      "n_event": [1, 0, 1, 1, 0, 1, 1, 1]})
    c = outputs.public_curves(d, {"Wild type": 100})
    assert list((c["months"] * outputs.DAYS_PER_MONTH).round()) == [30, 40, 60]   # day 10: 5 at risk; 70: 10; 2000: past 5 years
    assert list(c["survival"]) == [0.8, 0.7, 0.6]


def test_a_censoring_time_is_drawn_only_where_a_stretch_ends():
    d = pd.DataFrame({"pass": "naive", "group": "BRAF V600E", "day": [30.0, 60.0, 90.0],
                      "surv": [0.9, 0.9, 0.8], "n_risk": [20, 15, 12], "n_event": [1, 0, 0]})
    c = outputs.public_curves(d, {"BRAF V600E": 21})
    assert list((c["months"] * outputs.DAYS_PER_MONTH).round()) == [0, 30, 90]    # the naive start, a step, the end
    assert list(c["survival"]) == [1.0, 0.9, 0.8]


def made_up_steps(naive_n, corrected_n, group="BRAF V600E", days=(100.0, 400.0, 600.0)):
    """Made-up curve rows for one group: a death on each day, with these numbers at risk."""
    return pd.DataFrame([{"pass": p, "group": group, "day": d, "surv": 0.9 - 0.1 * i, "n_risk": n, "n_event": 1}
                         for p, ns in (("naive", naive_n), ("corrected", corrected_n))
                         for i, (d, n) in enumerate(zip(days, ns))])


def made_up_risk(hidden=()):
    """A published risk table for BRAF V600E: every number shown (50) except the (pass, years) in `hidden`."""
    return pd.DataFrame([{"pass": p, "group": "BRAF V600E", "years": y, "at_risk": NS if (p, y) in hidden else 50}
                         for p in outputs.PASSES for y in outputs.RISK_YEARS])


def test_a_step_gives_away_its_number_at_risk():
    """Why a curve can leak: survival falls by the share of those at risk who died. From 0.60 to 0.57 at
    one death is a fall of 1 in 20, so 20 were at risk."""
    assert round(1 / (1 - 0.57 / 0.60)) == 20


def test_curves_drawn_past_a_hidden_number_at_risk_are_withheld():
    steps = outputs.drawn_steps(made_up_steps([45, 35, 25], [30, 18, 12]), {"BRAF V600E": 50})
    assert outputs.withheld_curves(steps, made_up_risk()) == {}
    why = outputs.withheld_curves(steps, made_up_risk(hidden={("naive", 1)}))
    assert list(why) == ["BRAF V600E"] and "naive number at risk at 1 year," in why["BRAF V600E"]
    # Hidden at 2 years, but the curves end on day 600, before the mark: no step after it to give it away
    assert outputs.withheld_curves(steps, made_up_risk(hidden={("naive", 2)})) == {}


@pytest.mark.parametrize("naive_n, withheld", [([45, 35, 25], False),    # 15, 17 and 13 alive, report not back
                                               ([45, 35, 20], True),     # 8 at the last step
                                               ([30, 18, 12], False)])   # every report back: 0
def test_curves_that_give_away_1_to_10_patients_awaiting_their_report_are_withheld(naive_n, withheld):
    steps = outputs.drawn_steps(made_up_steps(naive_n, [30, 18, 12]), {"BRAF V600E": 50})
    why = outputs.withheld_curves(steps, made_up_risk())
    assert ("BRAF V600E" in why) == withheld
    assert not withheld or "isn't back yet" in why["BRAF V600E"]


def test_withheld_curves_are_left_out_of_the_published_table():
    d = pd.concat([made_up_steps([45, 35, 20], [30, 18, 12]), made_up_steps([45, 35, 25], [30, 18, 12], "Wild type")])
    sizes = {"BRAF V600E": 50, "Wild type": 50}
    why = outputs.withheld_curves(outputs.drawn_steps(d, sizes), made_up_risk())
    c = outputs.public_curves(d, sizes, why)
    assert set(c["group"]) == {"Wild type"} and list(c.columns) == ["pass", "group", "months", "survival"]


# ---- A whole run, on a made-up work folder ----
def write(path, df):
    c = duckdb.connect()
    c.register("t", df)
    c.execute(f"COPY t TO '{path.as_posix()}' (FORMAT parquet)")


def contrast_rows(passes, extra=()):
    return [{"pass": p, "quantity": q, "group": f"{g} vs wild type", "years": None, "value": 0.1, "n_risk": None}
            for p in passes for q in ("log_hr", "model_se", "robust_se") for g in ("RAS-mutant", "BRAF V600E")]


def bias_rows(quantity="median_diff", group="Wild type"):
    return {"quantity": quantity, "group": group, "estimate": 3.3, "lower": 1.3, "upper": 6.7, "resamples": 1000,
            "resamples_missing": 0, "bar": 3.0, "label": "material"}


def rmst_rows(analysis=None):
    """R's RMST table: every group's RMST and each comparison's RMST difference, both passes."""
    rows = [{"pass": p, "quantity": "rmst_3y", "group": g, "value": 25.0, "lower": 23.0, "upper": 27.0, "resamples_missing": 0}
            for p in outputs.PASSES for g in (ALL, "Wild type", "RAS-mutant", "BRAF V600E")]
    rows += [{"pass": p, "quantity": "rmst_difference", "group": f"{g} vs wild type", "value": -2.5, "lower": -4.0,
              "upper": -1.0, "resamples_missing": 0} for p in outputs.PASSES for g in ("RAS-mutant", "BRAF V600E")]
    return pd.DataFrame([({"analysis": analysis} if analysis else {}) | r for r in rows])


@pytest.fixture(scope="module")
def work_folder(tmp_path_factory):
    work = tmp_path_factory.mktemp("work")
    groups = [ALL, "Wild type", "RAS-mutant", "BRAF V600E"]
    passes = risk_rows().to_dict("records")
    passes += [{"pass": p, "quantity": q, "group": g, "years": None, "value": v, "n_risk": None}
               for p in outputs.PASSES for g in groups
               for q, v in (("median", 30.0), ("median_lower", 25.0), ("median_upper", 35.0), ("rmst_3y", 25.0))]
    write(work / "r_passes.parquet", pd.DataFrame(passes + contrast_rows(outputs.PASSES)))
    write(work / "r_adjusted.parquet", pd.DataFrame(contrast_rows(["3a naive", "3a corrected"])))
    write(work / "r_weighted.parquet", pd.DataFrame([{"pass": "3b corrected", "quantity": "median", "group": "Wild type",
                                                      "value": 29.7, "lower": 25.4, "upper": 33.1, "note": "imperfectly balanced"}]))
    write(work / "r_sa5.parquet", pd.DataFrame({"term": ["group", "GLOBAL"], "chisq": 4.6, "df": 2.0, "p": 0.098,
                                                "rejected": False}))
    write(work / "r_sa6.parquet", pd.DataFrame({"group": [ALL, "Wild type"], "tau": -0.01, "se": 0.03, "lower": -0.07,
                                                "upper": 0.05, "p": 0.7, "flagged": False, "a": 0.0,
                                                "median_transformation": 25.4, "median_km": 29.7, "warning": ""}))
    write(work / "r_secondary_estimates.parquet", pd.DataFrame(
        [{"analysis": "S1", "pass": "corrected", "quantity": "log_hr", "group": "MSI-H/dMMR vs MSS/pMMR", "years": None,
          "value": 0.16, "n_risk": None},
         {"analysis": "S1", "pass": "corrected", "quantity": "robust_se", "group": "MSI-H/dMMR vs MSS/pMMR", "years": None,
          "value": 0.23, "n_risk": None},
         {"analysis": "S1", "pass": "corrected", "quantity": "survival", "group": "MSI-H/dMMR", "years": 5.0,
          "value": 0.12, "n_risk": 6.0}]))
    write(work / "r_bias.parquet", pd.DataFrame([bias_rows()]))
    write(work / "r_adjusted_bias.parquet", pd.DataFrame([bias_rows("hr_ratio", "BRAF V600E vs wild type")]))
    write(work / "r_weighted_bias.parquet", pd.DataFrame([bias_rows() | {"note": "imperfectly balanced"}]))
    write(work / "r_conditional.parquet", pd.DataFrame([bias_rows(group="BRAF V600E") | {"co_primary": True}]))
    write(work / "r_secondary_bias.parquet", pd.DataFrame([{"analysis": "SA1"} | bias_rows()]))
    write(work / "r_curves.parquet", pd.DataFrame(
        [{"pass": p, "group": g, "day": d, "surv": s, "n_risk": n, "n_event": 1}
         for p in outputs.PASSES for g in groups for d, s, n in ((100.0, 0.95, 200), (400.0, 0.8, 150), (900.0, 0.5, 8))]))
    write(work / "r_balance.parquet", pd.DataFrame({"term": ["age_dx", "sex_Female"], "smd_before": [0.3, 0.2],
                                                    "smd_after": [0.05, 0.12],
                                                    "pair_before": "BRAF V600E vs wild type",
                                                    "pair_after": "RAS-mutant vs wild type"}))
    write(work / "r_rmst.parquet", rmst_rows())
    write(work / "r_secondary_rmst.parquet", rmst_rows("SA1"))
    return work


@pytest.fixture(scope="module")
def run(con, work_folder, tmp_path_factory):
    out = tmp_path_factory.mktemp("outputs")
    files = outputs.write_outputs(con, "292", work_folder, out)
    return out, files


def test_a_whole_run_writes_every_file_and_they_pass_the_last_check(run):
    out, files = run
    assert sorted(f.name for f in files) == sorted(["flow.csv", "counts.csv", "descriptives.csv", "risk_table.csv", "curves.csv",
                                                     "estimates.csv", "bias.csv", "balance.csv", "s3_delays.csv",
                                                     "figure_km.svg"])
    outputs.check_outputs(out)


def test_the_balance_table_stops_if_the_pairs_are_missing(tmp_path):
    write(tmp_path / "r_balance.parquet", pd.DataFrame({"term": ["age_dx"], "smd_before": [0.3], "smd_after": [0.05]}))
    with pytest.raises(ValueError, match="rerun scripts/r_weighted.R"):
        outputs.balance_table(tmp_path)


def test_the_balance_table_names_each_term_and_judges_the_target(tmp_path):
    """Plan section 6: pass 3b's balance is reported whatever it shows. Made-up SMDs."""
    write(tmp_path / "r_balance.parquet", pd.DataFrame({
        "term": ["age_dx", "age_curve", "sex_Female", "center_DFCI", "location_Right colon", "model_band_2013-2015"],
        "smd_before": [0.314, 0.22, 0.18, 0.4, 0.5, 0.27], "smd_after": [0.04, 0.0996, 0.12, 0.08, 0.15, 0.21],
        "pair_before": "BRAF V600E vs wild type", "pair_after": "BRAF V600E vs RAS-mutant"}))
    t = outputs.balance_table(tmp_path)
    # Before weighting, the pair is withheld for center and year band, whose totals s3_delays.csv publishes
    assert list(t["largest_pair_before"]) == ["BRAF V600E vs wild type"] * 3 + [NS] + ["BRAF V600E vs wild type", NS]
    assert set(t["largest_pair_after"]) == {"BRAF V600E vs RAS-mutant"}
    assert list(t["term"]) == ["Age at diagnosis", "Age at diagnosis, spline term", "Sex: Female", "Center: DFCI",
                               "Tumor location: Right colon", "Year band: 2013-2015"]
    assert list(t["after_below_0.1"]) == [True, True, False, True, False, False]   # 0.0996 meets it, unrounded
    assert list(t["largest_smd_after"]) == [0.04, 0.1, 0.12, 0.08, 0.15, 0.21]
    assert t["largest_smd_before"][0] == 0.31       # two decimals before weighting: three could pin small counts


def test_every_rmst_has_its_interval_and_each_comparison_its_rmst_difference(run):
    out, _ = run
    e = pd.read_csv(out / "estimates.csv", keep_default_na=False)
    r = e[(e.analysis == "primary") & (e.quantity == "3-year RMST, months")]
    assert len(r) == 8 and (r.lower.astype(float) == 23.0).all() and (r.upper.astype(float) == 27.0).all()
    d = e[(e.analysis == "primary") & (e.quantity == "3-year RMST difference, months")]
    assert sorted(set(d.group)) == ["BRAF V600E vs wild type", "RAS-mutant vs wild type"] and len(d) == 4


def test_the_split_hrs_are_published_when_sa5_rejects_proportional_hazards(work_folder, tmp_path):
    import shutil
    work = tmp_path / "work"
    shutil.copytree(work_folder, work)
    write(work / "r_sa5.parquet", pd.DataFrame({"term": ["group", "GLOBAL"], "chisq": 14.6, "df": 2.0, "p": 0.0007,
                                                "rejected": True}))
    n = {("primary", g): 100 for g in [ALL, "Wild type", "RAS-mutant", "BRAF V600E"]}
    with pytest.raises(ValueError, match="r_sa5_split.parquet is missing"):
        outputs.estimates_table(work, n)
    write(work / "r_sa5_split.parquet", pd.DataFrame({"contrast": "BRAF V600E vs wild type",
                                                      "period": ["first 12 months", "after 12 months"],
                                                      "hr": [2.1, 1.2], "lower": [1.4, 0.8], "upper": [3.2, 1.8]}))
    e = outputs.estimates_table(work, n)
    split = e[(e.analysis == "SA5") & (e.quantity == "HR (robust 95% CI)")]
    assert split["pass"].tolist() == ["corrected, first 12 months", "corrected, after 12 months"]


def test_sa6s_flag_goes_beside_the_corrected_estimates_and_their_comparisons(work_folder, tmp_path):
    import shutil
    work = tmp_path / "work"
    shutil.copytree(work_folder, work)
    write(work / "r_sa6.parquet", pd.DataFrame({"group": [ALL, "BRAF V600E"], "tau": [-0.01, 0.2], "se": 0.03,
                                                "lower": [-0.07, 0.05], "upper": [0.05, 0.31], "p": [0.7, 0.01],
                                                "flagged": [False, True], "a": 0.0, "median_transformation": 25.4,
                                                "median_km": 29.7, "warning": ""}))
    n = {("primary", g): 100 for g in [ALL, "Wild type", "RAS-mutant", "BRAF V600E"]} | {("SA1", g): 100 for g in [ALL, "Wild type"]}
    e = outputs.estimates_table(work, n)
    flagged = e[e.note.fillna("").str.contains("SA6")]
    assert set(flagged.group) == {"BRAF V600E", "BRAF V600E vs wild type"}
    assert set(flagged["pass"]) <= {"corrected", "3a corrected", "3b corrected"} and set(flagged.analysis) <= {"primary", "3a", "3b"}
    b = outputs.bias_table(work, n)
    # The 3a comparison with BRAF V600E and its conditional contrast; not SA1's row (SA6 tests the primary groups)
    assert sorted(b[b.note.fillna("").str.contains("SA6")].group) == ["BRAF V600E", "BRAF V600E vs wild type"]


def test_a_sensitivity_count_that_differs_by_1_to_10_is_hidden_even_when_not_nested():
    values = {"S1 | MSS/pMMR": 441, "SA9 | MSS/pMMR": 436, "SA9 | MSI-H/dMMR": 52, "S1 | MSI-H/dMMR": 40,
              "S1 | Unknown": 100, "S1 | not in S1": 20, "S1 | Unknown, or not in S1": 120}
    shown = outputs.publish_counts(values, [])
    assert "SA9 | MSS/pMMR" not in shown and "SA9 | MSI-H/dMMR" in shown       # 5 apart vs 12 apart


def test_descriptives_hide_the_next_smallest_count_when_one_is_small():
    values = {"eligible": 200, "Histology | Adenocarcinoma": 180, "Histology | Blank": 4, "Histology | Carcinoma": 16,
              "Kept but counted | Censored at age 89": 195}
    rel = [Relation("eligible", ("Histology | Adenocarcinoma", "Histology | Blank", "Histology | Carcinoma")),
           Relation("eligible", ("Kept but counted | Censored at age 89",), closed=False)]
    shown = outputs.publish_descriptives(values, rel)
    assert "Histology | Blank" not in shown and "Histology | Carcinoma" not in shown and "Histology | Adenocarcinoma" in shown
    assert "Kept but counted | Censored at age 89" not in shown              # 5 without the flag


def test_descriptives_on_the_fixture(con):
    t = outputs.descriptives_table(con)
    assert set(t["table"]) == {"Kept but counted", "Histology", "Year of diagnosis worked out from",
                               "Race and ethnicity", "Specimen type of the first NGS sample"}
    assert not any(isinstance(x, int) and outputs.is_small(x) for x in t["patients"])


def test_a_survival_estimate_with_fewer_than_11_at_risk_is_left_out(run):
    out, _ = run
    e = pd.read_csv(out / "estimates.csv", keep_default_na=False)
    row = e[(e.analysis == "S1") & (e.quantity == "survival at 5 years")].iloc[0]
    assert row.estimate == "" and row.note == "fewer than 11 at risk"
    wt = e[(e.analysis == "primary") & (e["pass"] == "corrected") & (e.group == "Wild type")]
    assert set(wt.quantity) >= {"median, months", "3-year RMST, months", "survival at 1 years"}
    hr = e[(e.analysis == "primary") & (e.quantity == "HR (robust 95% CI)")]
    assert hr.estimate.astype(float).round(4).tolist() == [1.1052] * 4          # exp(0.1)


def test_curves_and_figure_from_a_whole_run(run):
    out, _ = run
    c = pd.read_csv(out / "curves.csv")
    assert c["months"].max() < 900 / outputs.DAYS_PER_MONTH                       # day 900 had 8 at risk
    # The risk table hides the naive numbers at 1 year for BRAF V600E and all patients, and their curves are
    # drawn past it (day 400), so they are left out
    assert set(c["group"]) == {"Wild type", "RAS-mutant"}
    svg = (out / "figure_km.svg").read_text(encoding="utf-8")
    root = ET.fromstring(svg)                                                     # well-formed SVG
    texts = "".join(t.text or "" for t in root.iter("{http://www.w3.org/2000/svg}text"))
    texts += "".join(t.text or "" for t in root.iter("{http://www.w3.org/2000/svg}tspan"))
    assert all(g in texts for g in ("Wild type", "RAS-mutant", "BRAF V600E"))
    assert "<11" in texts and "GENIE-" not in svg
    assert "Curves not drawn: their steps" in texts                               # in BRAF V600E's panel
    assert root.find(".//{http://www.w3.org/2000/svg}tspan[@dx]") is not None    # a gap between the legend's entries


def test_a_survival_estimate_can_pin_a_hidden_group_size():
    """Why survival estimates of a hidden-size group are left out: with nobody censored before it, the
    estimate is survivors / size. A reader who knows the size is 28 to 37 (1 to 10 below a group of 38)
    and sees 0.774194 finds just one size that fits: 31 (24 survivors)."""
    fits = [m for m in range(28, 38) if abs(round(0.774194 * m) / m - 0.774194) < 1e-6]
    assert fits == [31]


def test_survival_estimates_of_a_group_whose_size_is_hidden_are_left_out():
    t = pd.DataFrame({"analysis": ["S2", "S2", "S2", "S2"],
                      "group": ["BRAF V600E", "BRAF V600E", "BRAF V600E", "RAS-mutant"],
                      "quantity": ["survival at 1 years", "survival at 3 years", "median, months", "survival at 1 years"],
                      "estimate": [0.774194, None, 20.1, 0.8], "lower": None, "upper": None,
                      "note": ["", "fewer than 11 at risk", "", ""]})
    out = outputs.hide_survival_of_hidden_groups(t, {("S2", "BRAF V600E")})
    assert pd.isna(out["estimate"][0]) and out["note"][0] == outputs.SIZE_NOTE
    assert out["note"][1] == "fewer than 11 at risk"                              # already blank: its reason stays
    assert out["estimate"][2] == 20.1 and out["estimate"][3] == 0.8               # a median; a group whose size is shown


def test_the_last_check_catches_a_survival_estimate_for_a_hidden_size(tmp_path):
    (tmp_path / "counts.csv").write_text("table,group,patients\nS2,BRAF V600E,not shown\nS2,RAS-mutant,300\n",
                                         encoding="utf-8")
    est = ("analysis,pass,quantity,group,estimate,lower,upper,note\n"
           "S2,naive,survival at 1 years,BRAF V600E,{},,,\n"
           "S2,naive,survival at 1 years,RAS-mutant,0.8,,,\n")
    (tmp_path / "estimates.csv").write_text(est.format("0.774194"), encoding="utf-8")
    with pytest.raises(ValueError, match="hides the group's size"):
        outputs.check_outputs(tmp_path)
    (tmp_path / "estimates.csv").write_text(est.format(""), encoding="utf-8")
    outputs.check_outputs(tmp_path)


def test_a_group_of_fewer_than_11_patients_gets_no_estimate():
    t = pd.DataFrame({"analysis": ["primary", "primary"], "group": ["BRAF V600E", "BRAF V600E vs wild type"],
                      "estimate": [13.6, 2.8], "lower": [10.0, 1.8], "upper": [16.0, 4.3], "note": ["", ""]})
    n = {("primary", ALL): 100, ("primary", "Wild type"): 92, ("primary", "BRAF V600E"): 8}
    out = outputs.small_group_rule(t, n)
    assert out["estimate"].isna().all() and (out["note"] == "fewer than 11 patients").all()


# ---- The last check ----
@pytest.mark.parametrize("name, text, problem", [
    ("a.csv", "record_id,months\nX,1\n", "row-level column"),
    ("b.csv", "group,months\nGENIE-DFCI-S00001,1\n", "GENIE ID"),
    ("c.csv", "group,patients\nWild type,5\n", "patients shows"),
    ("d.csv", "label,excluded,remaining\nStart,0,658\nStep,7,651\n", "excluded shows"),
    ("e.parquet", "", "not a table or figure"),
])
def test_the_last_check_catches_what_must_not_be_published(tmp_path, name, text, problem):
    (tmp_path / name).write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match=problem):
        outputs.check_outputs(tmp_path)


def test_the_last_check_catches_a_curve_drawn_past_a_hidden_number_at_risk(tmp_path):
    (tmp_path / "risk_table.csv").write_text("pass,group,years,at_risk\nnaive,BRAF V600E,1,not shown\n", encoding="utf-8")
    curve = "pass,group,months,survival\nnaive,BRAF V600E,0,1\nnaive,BRAF V600E,{},0.7\n"
    (tmp_path / "curves.csv").write_text(curve.format(13.2), encoding="utf-8")
    with pytest.raises(ValueError, match="drawn past 1 year,"):
        outputs.check_outputs(tmp_path)
    (tmp_path / "curves.csv").write_text(curve.format(11.5), encoding="utf-8")    # ends before the mark
    outputs.check_outputs(tmp_path)


def test_the_last_check_passes_safe_counts(tmp_path):
    (tmp_path / "ok.csv").write_text("group,patients,n\nWild type,296,0\nBRAF V600E,<11,11\n", encoding="utf-8")
    outputs.check_outputs(tmp_path)


def test_outputs_never_go_into_the_work_folder_or_made_up_results_into_the_repository(tmp_path):
    with pytest.raises(ValueError, match="work folder"):
        outputs.main([str(FIXTURE), str(tmp_path), str(tmp_path / "out")])
    with pytest.raises(ValueError, match="made-up data"):
        outputs.main([str(FIXTURE), str(tmp_path), str(outputs.REPO_ROOT / "outputs" / "x")])


def test_the_last_check_leaves_the_repository_outputs_folders_own_files_alone(tmp_path):
    """The repository's outputs/ has a README and a git-ignored private/ folder; anything else still counts."""
    (tmp_path / "README.md").write_text("# Outputs\n", encoding="utf-8")
    (tmp_path / "private").mkdir()
    (tmp_path / "ok.csv").write_text("group,patients\nWild type,296\n", encoding="utf-8")
    outputs.check_outputs(tmp_path)
    (tmp_path / "other").mkdir()
    with pytest.raises(ValueError, match="other: not a table or figure"):
        outputs.check_outputs(tmp_path)
