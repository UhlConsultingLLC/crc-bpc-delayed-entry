"""Passes 1 and 2 of the primary analysis (plan section 6), re-derived in Python with lifelines.

Pass 1, naive: Kaplan-Meier (KM) curves and Cox models from diagnosis, as if every patient had been
followed from day 0. Pass 2, corrected: the same patients, each at risk only after entry (their first
NGS report), with lifelines' delayed-entry support (`entry` and `entry_col`). R fits the same passes
(R/passes.R); reconcile() compares the two, estimate by estimate, for the reconciliation log.

lifelines and R treat a patient who enters on the day of a death the same way: not at risk for that
death. (lifelines' event_table still counts them in its at_risk column, so numbers at risk are taken
from R, not from that table.)

Each pass gives KM survival at fixed times, the median and its 95% CI, the 3-year restricted mean
survival time (RMST) and the Cox model; bias_estimates() turns them into the naive-minus-corrected
contrasts. lifelines has no median with the plan's rule, so median_rule() applies it here, with the
tolerance R uses for "exactly 0.5". The bootstrap intervals and the labels come from R alone
(R/bias.R): the resamples are drawn there. The stability rule (plan section 6) is re-derived too:
each group's t*, the deaths at or before it, and the curves conditional on surviving to it
(R/stability.R).

Two things about lifelines 0.30.3 decide what is re-derived:
- Its robust (sandwich) standard errors ignore delayed entry: the score residuals behind them use
  every patient still followed, entered or not, and its start/stop model has no robust option. So
  the plan's robust standard errors come from R alone. The re-derivation checks the hazard ratios
  and their model-based standard errors (from the information matrix), and the log marks the
  robust ones "R only".
- Its default stopping rule can end a Cox fit while the coefficients are still about 1e-5 from the
  maximum. COX_FIT_OPTIONS asks for more iterations, and a fit that doesn't converge stops the run.

After D4 and scripts/r_passes.R, from the repository folder:
    python -m crcbpc.passes <work folder>
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import duckdb
import lifelines
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.exceptions import ConvergenceWarning

from crcbpc.design import AUDIT_FILE, PY_COHORT_FILE, read_parquet
from crcbpc.paths import check_not_cloud

GENOTYPE_LEVELS = ["Wild type", "RAS-mutant", "BRAF V600E"]   # wild type first: the reference group
ALL_PATIENTS = "All patients"
PASSES = ("naive", "corrected")
YEARS = (1, 2, 3, 4, 5)       # KM summaries to 5 years (plan section 4), every year, as R/passes.R
DAYS_PER_YEAR = 365.25
DAYS_PER_MONTH = DAYS_PER_YEAR / 12
RMST_DAYS = 3 * DAYS_PER_YEAR          # RMST to 3 years (plan section 4)
MEDIAN_CAP_DAYS = 5 * DAYS_PER_YEAR    # KM summaries to 5 years: a later median counts as not reached
MEDIAN_TOL = float(np.sqrt(np.finfo(float).eps))   # R's tolerance for a curve "exactly" at 0.5
REFERENCE = "Wild type"
STABLE_RISK_SET = 20                   # the stability rule: t* is when the corrected risk set reaches this
KEY = ["pass", "quantity", "group", "years"]
R_PASSES_FILE = "r_passes.parquet"       # written by scripts/r_passes.R
LOG_FILE = "reconciliation_log.csv"      # written here
# How far apart the two languages' estimates may be and still agree. KM survival is the same arithmetic
# in both, so only rounding error is allowed. A Cox fit is iterative: each package stops when its own
# convergence test is met, so the last digits of the coefficients can differ.
TOLERANCE = {"survival": 1e-9, "log_hr": 1e-7, "model_se": 1e-7,
             "median": 1e-9, "median_lower": 1e-9, "median_upper": 1e-9, "rmst_3y": 1e-9,
             "median_diff": 1e-9, "rmst_diff": 1e-9, "rmst_contrast_change": 1e-9, "hr_ratio": 1e-7,
             "t_star_days": 0.0, "deaths_by_t_star": 0.0}     # counts and days: exactly equal
R_ONLY = {"robust_se": "lifelines can't compute robust standard errors with delayed entry"}
# lifelines' Newton-Raphson stops when a step moves the coefficients less than `precision`, or when the
# log-likelihood changes by less than `r_precision` (relative). Its defaults, 1e-7 and 1e-9, can stop early.
COX_FIT_OPTIONS = {"precision": 1e-12, "r_precision": 1e-14}


def analysis_frame(cohort: pd.DataFrame) -> pd.DataFrame:
    """The patients the passes analyze: those with time at risk (design check D2)."""
    return cohort[cohort["in_analysis"].astype(bool)].reset_index(drop=True)


def groups(x: pd.DataFrame):
    """All patients, then each genotype group that has patients."""
    yield ALL_PATIENTS, x
    for g in GENOTYPE_LEVELS:
        if (x["genotype"] == g).any():
            yield g, x[x["genotype"] == g]


def km_survival(cohort: pd.DataFrame, pass_: str, years=YEARS) -> pd.DataFrame:
    """KM survival at each of `years`, for all patients and for each genotype group."""
    if pass_ not in PASSES:
        raise ValueError(f"unknown pass: {pass_}")
    rows = []
    for group, d in groups(analysis_frame(cohort)):
        entry = d["entry_day"] if pass_ == "corrected" else None    # naive: everyone from day 0
        kmf = KaplanMeierFitter().fit(d["exit_day"], d["event"], entry=entry)
        s = kmf.survival_function_at_times(np.asarray(years, dtype=float) * DAYS_PER_YEAR)
        rows += [(pass_, "survival", group, float(y), float(v)) for y, v in zip(years, s)]
    return pd.DataFrame(rows, columns=KEY + ["value"])


def median_rule(times, surv, tol: float = MEDIAN_TOL) -> float:
    """The plan's median (section 6): the earliest time the curve is at or below 0.5; if it equals 0.5
    over a stretch, the midpoint of that stretch. "Equals" allows R's tolerance, because a product
    like 2/3 x 3/4 can land a hair off 0.5 in floating point. A curve that stays at 0.5 to the end of
    follow-up gives the start of the stretch, as R does. NaN if the curve never reaches 0.5."""
    times, surv = np.asarray(times, dtype=float), np.asarray(surv, dtype=float)
    at_or_below = np.flatnonzero(surv <= 0.5 + tol)
    if not len(at_or_below):
        return np.nan
    i = at_or_below[0]
    if abs(surv[i] - 0.5) <= tol:                       # exactly 0.5: find where the stretch ends
        later = np.flatnonzero((surv < 0.5 - tol) & (np.arange(len(surv)) > i))
        return (times[i] + times[later[0]]) / 2 if len(later) else times[i]
    return times[i]


def within_cap(days: float) -> float:
    """A time beyond 5 years, or never reached, is "not reached within 5 years" (NaN)."""
    return np.nan if np.isnan(days) or days > MEDIAN_CAP_DAYS else days


def rmst_days(times, surv, tau: float = RMST_DAYS) -> float:
    """The area under a KM curve from day 0 to `tau` days: the restricted mean survival time."""
    times, surv = np.asarray(times, dtype=float), np.asarray(surv, dtype=float)
    keep = (times > 0) & (times < tau)
    edges = np.concatenate([[0.0], times[keep], [tau]])
    heights = np.concatenate([[1.0], surv[keep]])
    return float(np.sum(np.diff(edges) * heights))


def km_summaries(cohort: pd.DataFrame, pass_: str) -> pd.DataFrame:
    """The median, its 95% CI and the 3-year RMST, in months, for all patients and each group. The CI
    limits apply the median rule to lifelines' confidence band, which uses log-log limits (lifelines
    calls them "exponential Greenwood"), as the plan does."""
    if pass_ not in PASSES:
        raise ValueError(f"unknown pass: {pass_}")
    rows = []
    for group, d in groups(analysis_frame(cohort)):
        entry = d["entry_day"] if pass_ == "corrected" else None
        kmf = KaplanMeierFitter().fit(d["exit_day"], d["event"], entry=entry)
        t = kmf.survival_function_.index.to_numpy()
        band = kmf.confidence_interval_survival_function_
        v = {"median": within_cap(median_rule(t, kmf.survival_function_.iloc[:, 0])),
             "median_lower": within_cap(median_rule(t, band.iloc[:, 0])),
             "median_upper": within_cap(median_rule(t, band.iloc[:, 1])),
             "rmst_3y": rmst_days(t, kmf.survival_function_.iloc[:, 0])}
        rows += [(pass_, q, group, np.nan, x / DAYS_PER_MONTH) for q, x in v.items()]
    return pd.DataFrame(rows, columns=KEY + ["value"])


def cox_hr(cohort: pd.DataFrame, pass_: str) -> pd.DataFrame:
    """The Cox model: each group against wild type, with Efron's method for tied deaths (lifelines'
    only method). Log hazard ratios and their model-based standard errors (see the module notes for
    why not robust ones)."""
    if pass_ not in PASSES:
        raise ValueError(f"unknown pass: {pass_}")
    x = analysis_frame(cohort)
    df = pd.DataFrame({"exit_day": x["exit_day"], "event": x["event"]})
    others = [g for g in GENOTYPE_LEVELS[1:] if (x["genotype"] == g).any()]
    for g in others:
        df[g] = (x["genotype"] == g).astype(float)                   # 1 = in the group, 0 = not
    entry_col = None
    if pass_ == "corrected":
        df["entry_day"], entry_col = x["entry_day"], "entry_day"
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)      # a fit that doesn't converge stops the run
        cph = CoxPHFitter().fit(df, duration_col="exit_day", event_col="event", entry_col=entry_col,
                                fit_options=COX_FIT_OPTIONS)
    rows = []
    for g in others:
        rows += [(pass_, "log_hr", f"{g} vs wild type", np.nan, float(cph.params_[g])),
                 (pass_, "model_se", f"{g} vs wild type", np.nan, float(cph.standard_errors_[g]))]
    return pd.DataFrame(rows, columns=KEY + ["value"])


def pass_estimates(cohort: pd.DataFrame) -> pd.DataFrame:
    """Both passes, every estimate, in the same long table R makes."""
    return pd.concat([f(cohort, p) for p in PASSES for f in (km_survival, km_summaries, cox_hr)],
                     ignore_index=True)


def bias_estimates(est: pd.DataFrame) -> pd.DataFrame:
    """The naive-minus-corrected contrasts (plan section 6), as R/bias.R computes them: for each group,
    the difference in median and in 3-year RMST; for each comparison with wild type, the ratio of the
    hazard ratios and the change in the between-group difference in RMST."""
    one_per_key = est[est["years"].isna()]        # survival at fixed times has a row per year: not needed here
    value = one_per_key.set_index(["pass", "quantity", "group"])["value"].to_dict()

    def val(p, q, g):
        return float(value.get((p, q, g), np.nan))

    rows = []
    for g in [ALL_PATIENTS] + GENOTYPE_LEVELS:
        rows += [("bias", "median_diff", g, np.nan, val("naive", "median", g) - val("corrected", "median", g)),
                 ("bias", "rmst_diff", g, np.nan, val("naive", "rmst_3y", g) - val("corrected", "rmst_3y", g))]
    for g in GENOTYPE_LEVELS[1:]:
        c = f"{g} vs wild type"
        gap = {p: val(p, "rmst_3y", g) - val(p, "rmst_3y", REFERENCE) for p in PASSES}
        rows += [("bias", "hr_ratio", c, np.nan, float(np.exp(val("naive", "log_hr", c) - val("corrected", "log_hr", c)))),
                 ("bias", "rmst_contrast_change", c, np.nan, gap["naive"] - gap["corrected"])]
    return pd.DataFrame(rows, columns=KEY + ["value"])


# ---- The stability rule (plan section 6) ----
def risk_set(d: pd.DataFrame, t: float) -> int:
    """The corrected risk set at time t: entered before t (entry < t) and still followed (exit >= t),
    R's (entry, exit] rule. lifelines' event table counts a patient entering at t as at risk at t, so
    it isn't used for this."""
    return int(((d["entry_day"] < t) & (d["exit_day"] >= t)).sum())


def t_star(d: pd.DataFrame, size: int = STABLE_RISK_SET) -> float:
    """The earliest time the corrected risk set reaches `size`: an entry day, the first after which
    enough patients are at risk. NaN if it never does."""
    for e in np.sort(d["entry_day"].unique()):
        if ((d["entry_day"] <= e) & (d["exit_day"] > e)).sum() >= size:
            return float(e)
    return np.nan


def stability(cohort: pd.DataFrame) -> pd.DataFrame:
    """For each genotype group: t* in days, the risk set at its first death, the deaths at or before t*,
    and whether the conditional contrast is co-primary (any such death)."""
    rows = []
    for g, d in groups(analysis_frame(cohort)):
        if g == ALL_PATIENTS:
            continue
        ts = t_star(d)
        deaths = np.sort(d.loc[d["event"] == 1, "exit_day"].to_numpy())
        early = len(deaths) if np.isnan(ts) else int((deaths <= ts).sum())
        rows.append((g, len(d), ts, risk_set(d, deaths[0]) if len(deaths) else np.nan, early,
                     bool(not np.isnan(ts) and early > 0)))
    return pd.DataFrame(rows, columns=["group", "patients", "t_star_days", "risk_set_at_first_death",
                                       "deaths_by_t_star", "co_primary"])


def condition_on(d: pd.DataFrame, ts: float, pass_: str) -> pd.DataFrame:
    """Patients still followed after ts, entering at ts (naive) or at the later of their entry and ts
    (corrected): the KM curve of this cohort is the curve conditional on surviving to ts."""
    x = d[d["exit_day"] > ts].copy()
    x["entry_day"] = ts if pass_ == "naive" else np.maximum(x["entry_day"], ts)
    return x


def conditional_estimates(cohort: pd.DataFrame, stab: pd.DataFrame) -> pd.DataFrame:
    """The conditional median and 3-year RMST, in months, for each group with a t*, both passes."""
    x = analysis_frame(cohort)
    rows = []
    for g, ts in zip(stab["group"], stab["t_star_days"]):
        if np.isnan(ts):
            continue
        for p in PASSES:
            d = condition_on(x[x["genotype"] == g], ts, p)
            kmf = KaplanMeierFitter().fit(d["exit_day"], d["event"], entry=d["entry_day"])
            t, sf = kmf.survival_function_.index.to_numpy(), kmf.survival_function_.iloc[:, 0]
            rows += [(f"conditional {p}", "median", g, np.nan, within_cap(median_rule(t, sf)) / DAYS_PER_MONTH),
                     (f"conditional {p}", "rmst_3y", g, np.nan, rmst_days(t, sf) / DAYS_PER_MONTH)]
    return pd.DataFrame(rows, columns=KEY + ["value"])


def conditional_bias(est: pd.DataFrame) -> pd.DataFrame:
    """Naive minus corrected conditional median and RMST, for each group."""
    value = est.set_index(["pass", "quantity", "group"])["value"].to_dict()
    rows = []
    for g in est["group"].unique():
        for q, out in (("median", "median_diff"), ("rmst_3y", "rmst_diff")):
            rows.append(("conditional bias", out, g, np.nan,
                         value.get(("conditional naive", q, g), np.nan) - value.get(("conditional corrected", q, g), np.nan)))
    return pd.DataFrame(rows, columns=KEY + ["value"])


def stability_rows(stab: pd.DataFrame) -> pd.DataFrame:
    """t* and the deaths at or before it, as rows of the long estimates table."""
    return pd.concat([pd.DataFrame({"pass": "stability", "quantity": q, "group": stab["group"], "years": np.nan,
                                    "value": stab[q].astype(float)}) for q in ("t_star_days", "deaths_by_t_star")],
                     ignore_index=True)


def reconcile(python: pd.DataFrame, r: pd.DataFrame, tolerance: dict[str, float] = TOLERANCE,
              r_only: dict[str, str] = R_ONLY) -> pd.DataFrame:
    """The reconciliation log: every estimate from both languages, side by side, with a `status`:
    "agree" (within the tolerance, or blank in both, like a median neither reaches), "differ",
    "R only" (a quantity only R can compute; `note` says why), or "missing in R" / "missing in
    Python" (an estimate one language should have made but didn't)."""
    def keyed(d):   # a hazard ratio has no time; -1 stands in for it so its rows can be matched
        return d[KEY + ["value"]].assign(years=d["years"].fillna(-1))
    m = keyed(python).merge(keyed(r), on=KEY, how="outer", suffixes=("_python", "_r"), indicator=True)
    m["difference"] = m["value_python"] - m["value_r"]
    m["tolerance"] = m["quantity"].map(tolerance)
    expected_r_only = m["quantity"].isin(list(r_only))
    m["status"] = np.select(
        [(m["_merge"] == "right_only") & expected_r_only,
         m["_merge"] == "right_only",
         m["_merge"] == "left_only",
         (m["difference"].abs() <= m["tolerance"]) | (m["value_python"].isna() & m["value_r"].isna())],
        ["R only", "missing in Python", "missing in R", "agree"], default="differ")
    m["note"] = m["quantity"].map(r_only).where(m["status"] == "R only", "")
    m["years"] = m["years"].replace(-1, np.nan)
    return m[KEY + ["value_r", "value_python", "difference", "tolerance", "status", "note"]]


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Passes 1 and 2 in Python, and the reconciliation log with R.")
    ap.add_argument("work", type=Path, help="the work folder D4 and scripts/r_passes.R wrote to")
    a = ap.parse_args(argv)
    work = check_not_cloud(a.work.resolve())
    if not (work / AUDIT_FILE).exists():
        raise SystemExit("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
    con = duckdb.connect()
    cohort = read_parquet(con, work / PY_COHORT_FILE)
    r = read_parquet(con, work / R_PASSES_FILE)
    if r is None:
        raise SystemExit(f"no {R_PASSES_FILE}: run Rscript scripts/r_passes.R first")
    est = pass_estimates(cohort)
    stab = stability(cohort)
    cond = conditional_estimates(cohort, stab)
    log = reconcile(pd.concat([est, bias_estimates(est), stability_rows(stab), cond, conditional_bias(cond)],
                              ignore_index=True), r)
    log.to_csv(work / LOG_FILE, index=False, lineterminator="\n")
    both = log[log["difference"].notna()]
    worst = both.assign(gap=both["difference"].abs()).groupby("quantity")["gap"].max()
    print(f"{len(log)} estimates:", log["status"].value_counts().to_dict())
    print("largest difference, R vs Python:", {q: float(f"{v:.2g}") for q, v in worst.items()})
    print("lifelines", lifelines.__version__)


if __name__ == "__main__":
    main()
