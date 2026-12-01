# Passes 1 and 2 of the primary analysis (plan section 6), with R's survival package.
#
# Pass 1, naive: Kaplan-Meier (KM) curves and Cox models from diagnosis, as if every patient had been
# followed from day 0, Surv(exit_day, event). This is the common error.
# Pass 2, corrected: the same patients in counting-process form, Surv(entry_day, exit_day, event).
# A patient is in the risk set only after entry, their first NGS report: (entry, exit].
#
# The passes compare groups of patients: genotype groups in the primary analysis, MSI/MMR groups in
# S1 (R/secondary.R). A grouping says which column of the cohort holds the groups.
#
# The estimates come back in one long table (pass, quantity, group, years, value), the shape the
# Python re-derivation (crcbpc.passes) makes too, so the reconciliation log can match them row by row.
# Each pass gives KM survival at fixed times, the median and its 95% CI, the 3-year restricted mean
# survival time (RMST), and the Cox model. Medians and RMST are in months. The naive-minus-corrected
# contrasts, their bootstrap intervals and their labels are in R/bias.R.
#
#   source("R/passes.R")
#   est <- pass_estimates(cohort)   # cohort: the analysis cohort, one row per patient
GENOTYPE_LEVELS <- c("Wild type", "RAS-mutant", "BRAF V600E")   # wild type first: the reference group
# A grouping: the cohort column that holds the groups, the groups with the reference group first, and
# the reference group's name in a comparison's label.
GENOTYPE <- list(column = "genotype", levels = GENOTYPE_LEVELS, reference = "wild type")
ALL_PATIENTS <- "All patients"
PASSES <- c("naive", "corrected")
YEARS <- c(1, 2, 3, 4, 5)  # KM summaries to 5 years (plan section 4), every year so the risk table matches the figure's ticks
DAYS_PER_YEAR <- 365.25
DAYS_PER_MONTH <- DAYS_PER_YEAR / 12
RMST_DAYS <- 3 * DAYS_PER_YEAR       # RMST to 3 years (plan section 4)
MEDIAN_CAP_DAYS <- 5 * DAYS_PER_YEAR # KM summaries to 5 years: a later median counts as not reached

# A comparison's label: "RAS-mutant vs wild type".
contrast_name <- function(level, grouping = GENOTYPE) paste(level, "vs", grouping$reference)

# The survival outcome for each pass, with `rhs` on the right of the ~.
pass_formula <- function(pass, rhs = "group") {
  lhs <- switch(pass,
                naive = "Surv(exit_day, event)",                # at risk from diagnosis (day 0)
                corrected = "Surv(entry_day, exit_day, event)", # at risk only after entry
                stop("unknown pass: ", pass))
  stats::as.formula(paste(lhs, "~", rhs), env = asNamespace("survival"))
}

# The patients the passes analyze: those with time at risk (D2). Their group goes in the column
# `group`, with the reference group first. A group with no patients is dropped, as in the Python
# re-derivation (D1 stops the analysis before that can happen to wild type). A patient in none of the
# groups stops the analysis: choosing who is compared is the caller's job, never silently done here.
analysis_frame <- function(cohort, grouping = GENOTYPE) {
  x <- cohort[cohort$in_analysis, ]
  x$group <- droplevels(factor(x[[grouping$column]], levels = grouping$levels))
  if (anyNA(x$group)) stop(sum(is.na(x$group)), " patients aren't in any of the groups in ", grouping$column)
  x
}

# The number at risk at each of `days`, counted directly: from day 0 in the naive pass, and in
# (entry, exit] in the corrected one. (summary.survfit reads it from the curve's own time points, which,
# with delayed entry, leaves out patients who entered just before `days`. Counted this way, the groups
# add up to all patients.)
at_risk <- function(d, pass, days) {
  vapply(days, function(t) {
    if (pass == "naive") sum(d$exit_day >= t) else sum(d$entry_day < t & d$exit_day >= t)
  }, numeric(1))
}

# KM survival at each of `years`, for all patients and for each group, with the number at risk.
km_survival <- function(cohort, pass, years = YEARS, grouping = GENOTYPE) {
  x <- analysis_frame(cohort, grouping)
  one <- function(d, group) {
    fit <- survival::survfit(pass_formula(pass, "1"), data = d)
    s <- summary(fit, times = years * DAYS_PER_YEAR, extend = TRUE)
    data.frame(pass = pass, quantity = "survival", group = group, years = years,
               value = s$surv, n_risk = at_risk(d, pass, years * DAYS_PER_YEAR))
  }
  groups <- lapply(levels(x$group), function(g) one(x[x$group == g, ], g))
  do.call(rbind, c(list(one(x, ALL_PATIENTS)), groups))
}

# The area under a KM curve from day 0 (diagnosis) to `tau` days: the restricted mean survival time.
# The curve is 1 until the first death, then steps down; censoring times don't change it.
rmst_days <- function(fit, tau = RMST_DAYS) {
  keep <- fit$time < tau
  edges <- c(0, fit$time[keep], tau)
  heights <- c(1, fit$surv[keep])
  sum(diff(edges) * heights)
}

# A time beyond 5 years, or never reached, is "not reached within 5 years" (NA).
within_cap <- function(days) ifelse(is.na(days) | days > MEDIAN_CAP_DAYS, NA_real_, days)

# The median, its 95% CI, and the 3-year RMST, all in months, for all patients and each group.
# The median is survival's own: the earliest time the curve is at or below 0.5, or the midpoint of a
# stretch where it equals 0.5 exactly (the plan's rule, section 6). Its CI uses log-log limits for
# the curve, as the plan says; survival's default would be "log".
km_summaries <- function(cohort, pass, grouping = GENOTYPE) {
  x <- analysis_frame(cohort, grouping)
  one <- function(d, group) {
    fit <- survival::survfit(pass_formula(pass, "1"), data = d, conf.type = "log-log")
    q <- stats::quantile(fit, probs = 0.5, conf.int = TRUE)
    v <- c(median = within_cap(unname(q$quantile)), median_lower = within_cap(unname(q$lower)),
           median_upper = within_cap(unname(q$upper)), rmst_3y = rmst_days(fit)) / DAYS_PER_MONTH
    data.frame(pass = pass, quantity = names(v), group = group, years = NA_real_, value = unname(v), n_risk = NA_real_)
  }
  groups <- lapply(levels(x$group), function(g) one(x[x$group == g, ], g))
  do.call(rbind, c(list(one(x, ALL_PATIENTS)), groups))
}

# Every step of each KM curve, for the published figure: the day, the survival just after it, and how
# many patients were at risk and died then. Exact and row-level in effect: crcbpc.outputs decides what
# may be shown (only stretches with at least 11 at risk, and only the steps, plan section 13).
km_curves <- function(cohort, pass, grouping = GENOTYPE) {
  x <- analysis_frame(cohort, grouping)
  one <- function(d, group) {
    fit <- survival::survfit(pass_formula(pass, "1"), data = d, conf.type = "none")
    data.frame(pass = pass, group = group, day = fit$time, surv = fit$surv, n_risk = fit$n.risk, n_event = fit$n.event)
  }
  groups <- lapply(levels(x$group), function(g) one(x[x$group == g, ], g))
  do.call(rbind, c(list(one(x, ALL_PATIENTS)), groups))
}

# The Cox model: each group against the reference group, with Efron's method for tied death times.
# The plan's confidence intervals use robust (sandwich) standard errors. survival asks for the patient
# ID before it computes them (cluster); with one row per patient that is the plain sandwich estimate.
# The model-based standard errors (from the information matrix) are kept too: they are what the
# Python re-derivation can check, because lifelines can't compute robust ones with delayed entry.
cox_hr <- function(cohort, pass, grouping = GENOTYPE) {
  x <- analysis_frame(cohort, grouping)
  fit <- survival::coxph(pass_formula(pass), data = x, ties = "efron", cluster = record_id)
  b <- stats::coef(fit)
  est <- list(log_hr = b,
              model_se = sqrt(diag(fit$naive.var)),   # from the information matrix
              robust_se = sqrt(diag(fit$var)))        # with a cluster, fit$var is the robust variance
  contrast <- contrast_name(sub("^group", "", names(b)), grouping)
  do.call(rbind, lapply(names(est), function(q)
    data.frame(pass = pass, quantity = q, group = contrast, years = NA_real_, value = unname(est[[q]]), n_risk = NA_real_)))
}

# Both passes, every estimate, in one long table.
pass_estimates <- function(cohort, grouping = GENOTYPE) {
  do.call(rbind, lapply(PASSES, function(p) rbind(km_survival(cohort, p, grouping = grouping),
                                                  km_summaries(cohort, p, grouping), cox_hr(cohort, p, grouping))))
}
