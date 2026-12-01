# Checks of the assumptions behind the corrected estimates (plan section 8, SA5 and SA6).
#
# SA5, proportional hazards: the global Schoenfeld test on the pass-2 Cox model (cox.zph). If p < 0.01,
#   HRs split at 12 months are added, and RMST differences become the main comparison summary.
# SA6, quasi-independence: the conditional Kendall's tau between entry and survival (Martin and Betensky
#   2005; tranSurv::cKendall, method "MB"), with its 95% CI, for the whole cohort and each genotype group.
#   A group whose CI excludes 0 is flagged beside its corrected estimates. Every group's survival is also
#   re-estimated with the transformation-model estimator for dependent truncation (tranSurv::trSurvfit),
#   which gives curves and medians only.
#
#   source("R/passes.R"); source("R/assumptions.R")
#   ph_test(cohort); split_hrs(cohort)            # SA5
#   quasi_independence(cohort); transformation_medians(cohort)   # SA6
PH_ALPHA <- 0.01           # SA5
SPLIT_DAYS <- 365.25       # SA5: HRs split at 12 months
TAU_METHOD <- "MB"         # SA6: Martin and Betensky's conditional Kendall's tau
MEDIAN_TOL <- sqrt(.Machine$double.eps)   # the tolerance survival uses for a curve "exactly" at 0.5

# ---- SA5 ----
# The Schoenfeld residual test of proportional hazards on the pass-2 (corrected, unadjusted) Cox model:
# one row per term and a GLOBAL row.
ph_test <- function(cohort) {
  x <- analysis_frame(cohort)
  # model = TRUE keeps the data with the fit: cox.zph needs it, and couldn't find it again otherwise.
  fit <- survival::coxph(pass_formula("corrected"), data = x, ties = "efron", cluster = record_id, model = TRUE)
  z <- survival::cox.zph(fit)$table
  data.frame(term = rownames(z), chisq = z[, "chisq"], df = z[, "df"], p = z[, "p"], row.names = NULL)
}

# TRUE if the global test rejects proportional hazards at the plan's level.
ph_rejected <- function(ph) ph$p[ph$term == "GLOBAL"] < PH_ALPHA

# HRs against wild type in two periods, the first 12 months and after, from the corrected pass. Each
# patient's time at risk is split at the cut (survSplit), and each group gets its own coefficient in each
# period. Robust SEs, as in passes 1 and 2.
split_hrs <- function(cohort, cut = SPLIT_DAYS) {
  x <- analysis_frame(cohort)
  # survSplit wants a bare Surv() on the left, so the formula is made where survival's Surv is found.
  split_formula <- stats::as.formula("Surv(entry_day, exit_day, event) ~ .", env = asNamespace("survival"))
  s <- survival::survSplit(split_formula, data = x, cut = cut, start = "tstart", end = "tstop", episode = "period")
  terms <- character()
  for (g in levels(x$group)[-1]) for (k in 1:2) {
    name <- sprintf("g%d_p%d", match(g, levels(x$group)), k)
    s[[name]] <- as.numeric(s$group == g & s$period == k)
    terms <- c(terms, name)
  }
  formula <- stats::as.formula(paste("survival::Surv(tstart, tstop, event) ~", paste(terms, collapse = " + ")))
  fit <- survival::coxph(formula, data = s, ties = "efron", cluster = record_id)   # a patient's two rows: one cluster
  b <- stats::coef(fit)
  se <- sqrt(diag(fit$var))
  z <- stats::qnorm(0.975)
  g <- levels(x$group)[as.integer(sub("^g(\\d+)_p\\d$", "\\1", names(b)))]
  data.frame(contrast = contrast_name(g),
             period = ifelse(grepl("_p1$", names(b)), "first 12 months", "after 12 months"),
             hr = unname(exp(b)), lower = unname(exp(b - z * se)), upper = unname(exp(b + z * se)))
}

# ---- SA6 ----
# The conditional Kendall's tau between entry and exit, with its 95% CI, for the whole cohort and each
# group. flagged: the CI excludes 0, so entry and survival look linked in that group.
quasi_independence <- function(cohort) {
  x <- analysis_frame(cohort)
  groups <- c(list(x), lapply(levels(x$group), function(g) x[x$group == g, ]))
  names(groups) <- c(ALL_PATIENTS, levels(x$group))
  z <- stats::qnorm(0.975)
  do.call(rbind, lapply(names(groups), function(g) {
    d <- groups[[g]]
    k <- tranSurv::cKendall(trun = d$entry_day, obs = d$exit_day, delta = d$event, method = TAU_METHOD)
    data.frame(group = g, tau = k$PE, se = k$SE, lower = k$PE - z * k$SE, upper = k$PE + z * k$SE,
               p = k$p.value, flagged = (k$PE - z * k$SE > 0) | (k$PE + z * k$SE < 0))
  }))
}

# The plan's median (section 6) read off any step curve: the earliest time at or below 0.5, or the
# midpoint of a stretch at exactly 0.5 (within survival's tolerance). The same rule as
# crcbpc.passes.median_rule; survival's quantile() does it for survfit curves, but tranSurv's curve is a
# plain table.
median_from_curve <- function(times, surv, tol = MEDIAN_TOL) {
  i <- which(surv <= 0.5 + tol)[1]
  if (is.na(i)) return(NA_real_)
  if (abs(surv[i] - 0.5) <= tol) {
    later <- which(surv < 0.5 - tol & seq_along(surv) > i)[1]
    return(if (is.na(later)) times[i] else (times[i] + times[later]) / 2)
  }
  times[i]
}

# Each group's median from the transformation-model estimator, beside the ordinary corrected median
# (in months; after 5 years counts as not reached), and the fitted transformation parameter a (0 means
# no adjustment for dependence was needed). tranSurv warns when it can't make the tau zero; that is kept.
transformation_medians <- function(cohort) {
  x <- analysis_frame(cohort)
  do.call(rbind, lapply(levels(x$group), function(g) {
    d <- x[x$group == g, ]
    warned <- character()
    f <- withCallingHandlers(tranSurv::trSurvfit(trun = d$entry_day, obs = d$exit_day, delta = d$event),
                             warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
    s <- f$surv
    data.frame(group = g, a = f$byTau$par[1],
               median_transformation = within_cap(median_from_curve(s$Time, s$trSurv)) / DAYS_PER_MONTH,
               median_km = within_cap(median_from_curve(s$Time, s$kmSurv)) / DAYS_PER_MONTH,
               warning = paste(unique(warned), collapse = "; "))
  }))
}
