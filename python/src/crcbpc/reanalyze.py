"""Tools for other cohorts: re-analyze on both clocks, or estimate the overstatement from a genotype mix.

Both were added after the analysis (post hoc); neither is in the registered plan.

compare_clocks() is the reusable form of this project's main comparison. For a cohort where each
patient's diagnosis date, first sequencing report date and last follow-up are known, it gives, for all
patients and for each group (any grouping, genotype or other), survival counted from diagnosis (naive)
and counted from the first report (delayed entry: each patient at risk only once their report is
back), as the median and the 3-year restricted mean survival time (RMST), and the months that
counting from diagnosis adds, with paired bootstrap intervals if asked. It uses the estimators of
passes 1 and 2 (crcbpc.passes): the plan's median rule, medians past 5 years counted as not reached,
and RMST as the area under the curve. Its output follows the plan's privacy rules: a group with fewer
than 11 patients is shown without estimates, and the all-patients count is hidden whenever a group's
count is, so subtraction can't recover it.

expected_overstatement() is the rough alternative for a cohort that only has results counted from
diagnosis: the months of the first 3 years that counting from diagnosis is expected to add, for a
given genotype mix, from this analysis's published group results (outputs/bias.csv). It is the sum,
over groups, of each group's share of patients times that group's months added. It assumes the
cohort's waits and survival resemble this registry's (stage IV colorectal cancer, diagnosed by 2018,
first sequenced months to years after diagnosis). Where the report comes soon after diagnosis the
overstatement nearly disappears (sensitivity analysis SA1), so for modern cohorts it over-corrects.
Applied to this cohort's own mix it gives less than the measured all-patient figure, because the
all-patient curve counted from first report isn't an average of the group curves: patients enter
at different times (bias_split() shows the difference).

    from crcbpc.reanalyze import compare_clocks, expected_overstatement
    table = compare_clocks(patients, group_col="genotype", n_boot=1000, seed=1)
    expected_overstatement({"Wild type": 0.5, "RAS-mutant": 0.5})
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

from crcbpc.passes import ALL_PATIENTS, DAYS_PER_MONTH, median_rule, rmst_days, within_cap
from crcbpc.paths import REPO_ROOT
from crcbpc.privacy import MIN_CELL

BIAS_FILE = REPO_ROOT / "outputs" / "bias.csv"
HIDDEN = "<11"
COLUMNS = ["group", "patients",
           "median_from_diagnosis", "median_from_first_report", "median_added", "median_added_lower", "median_added_upper",
           "rmst_from_diagnosis", "rmst_from_first_report", "rmst_added", "rmst_added_lower", "rmst_added_upper"]


def clock_days(patients: pd.DataFrame, diagnosis_col: str, report_col: str, end_col: str) -> pd.DataFrame:
    """Days from diagnosis to the first report (entry) and to death or last contact (exit).

    A report dated before diagnosis enters at day 0, as in the plan. A patient whose report is on or
    after their last day of follow-up has no time at risk on the corrected clock, so they are left out
    of both clocks (the plan's rule "first report back before follow-up ended")."""
    dx = pd.to_datetime(patients[diagnosis_col])
    entry = (pd.to_datetime(patients[report_col]) - dx).dt.days.clip(lower=0).astype(float)
    exit_ = (pd.to_datetime(patients[end_col]) - dx).dt.days.astype(float)
    if (exit_ <= 0).any():
        raise ValueError("every patient needs follow-up after diagnosis")
    out = patients.assign(entry_day=entry, exit_day=exit_)
    return out[out["entry_day"] < out["exit_day"]].reset_index(drop=True)


def _summaries(d: pd.DataFrame, tau_days: float) -> dict[str, float]:
    """Median and RMST on each clock, in months, and naive minus corrected."""
    v = {}
    for name, entry in (("from_diagnosis", None), ("from_first_report", d["entry_day"])):
        kmf = KaplanMeierFitter().fit(d["exit_day"], d["event"], entry=entry)
        t, s = kmf.survival_function_.index.to_numpy(), kmf.survival_function_.iloc[:, 0].to_numpy()
        v[f"median_{name}"] = within_cap(median_rule(t, s)) / DAYS_PER_MONTH
        v[f"rmst_{name}"] = rmst_days(t, s, tau_days) / DAYS_PER_MONTH
    v["median_added"] = v["median_from_diagnosis"] - v["median_from_first_report"]
    v["rmst_added"] = v["rmst_from_diagnosis"] - v["rmst_from_first_report"]
    return v


def _groups(d: pd.DataFrame, group_col: str):
    yield ALL_PATIENTS, d
    for g in pd.unique(d[group_col]):
        yield g, d[d[group_col] == g]


def compare_clocks(patients: pd.DataFrame, group_col: str = "group", diagnosis_col: str = "diagnosis_date",
                   report_col: str = "first_report_date", end_col: str = "last_followup_date", died_col: str = "died",
                   n_boot: int = 0, seed: int | None = None, tau_months: float = 36.0,
                   min_cell: int = MIN_CELL) -> pd.DataFrame:
    """Survival on both clocks for all patients and each group, in months, with what counting from
    diagnosis adds. `died_col` is 1 (or True) if the patient died on `end_col`, 0 if alive then.

    n_boot > 0 adds 95% percentile intervals for the months added, from a paired bootstrap: patients
    are resampled with replacement and both clocks are recomputed on the same resample. As in the
    plan, if any resample gives no value (a median not reached within 5 years), there is no interval."""
    if min_cell < 1:
        raise ValueError("min_cell must be at least 1")
    d = clock_days(patients, diagnosis_col, report_col, end_col)
    d = d.assign(event=d[died_col].astype(int))
    tau = tau_months * DAYS_PER_MONTH
    rows = []
    for g, x in _groups(d, group_col):
        if len(x) < min_cell:
            rows.append({"group": g, "patients": HIDDEN})
            continue
        rows.append({"group": g, "patients": len(x), **_summaries(x, tau)})
    out = pd.DataFrame(rows).reindex(columns=COLUMNS)
    if n_boot:
        rng = np.random.default_rng(seed)
        shown = [g for g, n in zip(out["group"], out["patients"]) if n != HIDDEN]
        draws = {g: {"median_added": [], "rmst_added": []} for g in shown}
        for _ in range(n_boot):
            b = d.iloc[rng.integers(0, len(d), len(d))]
            for g, x in _groups(b, group_col):
                if g in draws:
                    s = _summaries(x, tau) if len(x) else {"median_added": np.nan, "rmst_added": np.nan}
                    for q in draws[g]:
                        draws[g][q].append(s[q])
        for g, qs in draws.items():
            for q, vals in qs.items():
                vals = np.asarray(vals)
                if np.isnan(vals).any():
                    continue
                out.loc[out["group"] == g, [f"{q}_lower", f"{q}_upper"]] = np.percentile(vals, [2.5, 97.5])
    if (out["patients"] == HIDDEN).any():            # a hidden group's count would follow from the total
        out.loc[out["group"] == ALL_PATIENTS, "patients"] = "not shown"
    return out


def published_months_added(bias_file: Path = BIAS_FILE, analysis: str = "primary",
                           quantity: str = "rmst_diff") -> dict[str, float]:
    """Each genotype group's months added in this analysis, from the published bias table."""
    b = pd.read_csv(bias_file, keep_default_na=False)
    rows = b[(b["analysis"] == analysis) & (b["quantity"] == quantity) & (b["group"] != ALL_PATIENTS)]
    return {g: float(v) for g, v in zip(rows["group"], rows["estimate"]) if v != ""}


def _shares(mix: dict[str, float], months_added: dict[str, float]) -> dict[str, float]:
    unknown = set(mix) - set(months_added)
    if unknown:
        raise ValueError(f"no published result for {sorted(unknown)}; known groups: {sorted(months_added)}")
    if any(v < 0 for v in mix.values()) or sum(mix.values()) <= 0:
        raise ValueError("the mix needs non-negative shares or counts that add up to more than 0")
    total = sum(mix.values())
    return {g: v / total for g, v in mix.items()}


def expected_overstatement(mix: dict[str, float], months_added: dict[str, float] | None = None) -> float:
    """Months of the first 3 years that counting from diagnosis is expected to add for a cohort with this
    genotype mix (shares or counts per group): the sum of share times the group's months added. Rough:
    see the module notes for when it doesn't apply."""
    months_added = published_months_added() if months_added is None else months_added
    return float(sum(s * months_added[g] for g, s in _shares(mix, months_added).items()))


def bias_split(counts: dict[str, float], months_added: dict[str, float], all_patients: float) -> pd.DataFrame:
    """How a cohort's all-patient months added splits by group: each group's share of patients times its
    own months added, and what is left over (the all-patient curve isn't an average of the group curves)."""
    shares = _shares(counts, months_added)
    rows = [(g, s, months_added[g], s * months_added[g]) for g, s in shares.items()]
    split = pd.DataFrame(rows, columns=["group", "share_of_patients", "months_added", "contribution"])
    left = all_patients - split["contribution"].sum()
    split = pd.concat([split, pd.DataFrame([{"group": "left over", "contribution": left}])], ignore_index=True)
    split["share_of_total"] = split["contribution"] / all_patients
    return split
