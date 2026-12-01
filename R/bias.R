# The main estimates of the primary analysis (plan sections 6 and 11): how far the naive pass is from
# the corrected one, with percentile intervals from a patient-level bootstrap, and a label for each.
#
#   In a group's survival:  naive minus corrected median (bar: 3 months) and 3-year RMST (bar: 2 months).
#   In a comparison:        HR(naive) / HR(corrected) (bar: 0.10 away from 1), and the change in the
#                           between-group difference in 3-year RMST (bar: 2 months).
#
# Labels (section 11): "clearly material" if the estimate and its whole 95% CI are at or beyond the bar
# on the same side; "material" if the estimate is, but the CI crosses the bar; "not material" if the
# estimate falls short.
#
#   source("R/passes.R"); source("R/bias.R")
#   est <- pass_estimates(cohort)
#   boot <- bootstrap_bias(cohort)          # 1,000 resamples
#   bias_table(bias_estimates(est), boot, d1)
BOOT_RESAMPLES <- 1000L
BOOT_SEED <- 20261108L
BARS <- c(median_diff = 3, rmst_diff = 2, hr_ratio = 0.10, rmst_contrast_change = 2)
BAR_TOLERANCE <- 1e-9   # 0.9 - 1 is -0.0999999999999999778 in floating point: still "at the bar"

# The naive-minus-corrected contrasts, from one table of pass estimates (pass_estimates or the
# bootstrap's quicker version). One row per contrast, in the same long shape.
bias_estimates <- function(est, grouping = GENOTYPE) {
  val <- function(p, q, g) {
    v <- est$value[est$pass == p & est$quantity == q & est$group == g]
    if (length(v) == 1) v else NA_real_
  }
  rows <- list()
  add <- function(q, g, v) rows[[length(rows) + 1]] <<- data.frame(pass = "bias", quantity = q, group = g,
                                                                    years = NA_real_, value = v, n_risk = NA_real_)
  reference <- grouping$levels[1]
  for (g in c(ALL_PATIENTS, grouping$levels)) {
    add("median_diff", g, val("naive", "median", g) - val("corrected", "median", g))
    add("rmst_diff", g, val("naive", "rmst_3y", g) - val("corrected", "rmst_3y", g))
  }
  for (g in grouping$levels[-1]) {
    contrast <- contrast_name(g, grouping)
    add("hr_ratio", contrast, exp(val("naive", "log_hr", contrast) - val("corrected", "log_hr", contrast)))
    gap <- function(p) val(p, "rmst_3y", g) - val(p, "rmst_3y", reference)
    add("rmst_contrast_change", contrast, gap("naive") - gap("corrected"))
  }
  do.call(rbind, rows)
}

# Each group's 3-year RMST and each comparison's RMST difference (the group minus the reference group),
# for each pass, keyed "naive rmst_3y", "corrected rmst_difference" and so on: from pass_estimates or
# quick_estimates. Plan sections 6 and 8: every RMST gets a percentile interval, and RMST differences
# are always reported beside the HRs.
rmst_rows <- function(est, grouping = GENOTYPE) {
  val <- function(p, g) {
    v <- est$value[est$pass == p & est$quantity == "rmst_3y" & est$group == g]
    if (length(v) == 1) v else NA_real_
  }
  reference <- grouping$levels[1]
  rows <- list()
  for (p in PASSES) {
    for (g in c(ALL_PATIENTS, grouping$levels)) {
      rows[[length(rows) + 1]] <- data.frame(quantity = paste(p, "rmst_3y"), group = g, value = val(p, g))
    }
    for (g in grouping$levels[-1]) {
      rows[[length(rows) + 1]] <- data.frame(quantity = paste(p, "rmst_difference"), group = contrast_name(g, grouping),
                                             value = val(p, g) - val(p, reference))
    }
  }
  do.call(rbind, rows)
}

# The RMSTs and RMST differences of passes 1 and 2 with their bootstrap intervals, from the same
# resamples as the bias contrasts (bootstrap_bias keeps them). In months.
rmst_table <- function(est, boot, grouping = GENOTYPE) {
  t <- merge(rmst_rows(est, grouping), percentile_ci(boot), by = c("quantity", "group"), all.x = TRUE)
  t$pass <- sub(" .*$", "", t$quantity)
  t$quantity <- sub("^\\S+ ", "", t$quantity)
  t <- t[order(match(t$pass, PASSES), t$quantity == "rmst_difference",
               match(t$group, c(ALL_PATIENTS, grouping$levels, contrast_name(grouping$levels[-1], grouping)))), ]
  rownames(t) <- NULL
  t[, c("pass", "quantity", "group", "value", "lower", "upper", "resamples_missing")]
}

# Point estimates only, as fast as possible, for one bootstrap resample: medians and RMST without
# CIs, and Cox models without robust SEs (the coefficients are the same either way).
quick_estimates <- function(x, grouping = GENOTYPE) {
  rows <- list()
  for (p in PASSES) {
    groups <- c(list(x), lapply(levels(x$group), function(g) x[x$group == g, ]))
    names(groups) <- c(ALL_PATIENTS, levels(x$group))
    for (g in names(groups)) {
      fit <- survival::survfit(pass_formula(p, "1"), data = groups[[g]], conf.type = "none")
      m <- within_cap(unname(stats::quantile(fit, probs = 0.5, conf.int = FALSE))) / DAYS_PER_MONTH
      rows[[length(rows) + 1]] <- data.frame(pass = p, quantity = c("median", "rmst_3y"), group = g,
                                             value = c(m, rmst_days(fit) / DAYS_PER_MONTH))
    }
    b <- stats::coef(survival::coxph(pass_formula(p), data = x, ties = "efron"))
    rows[[length(rows) + 1]] <- data.frame(pass = p, quantity = "log_hr",
                                           group = contrast_name(sub("^group", "", names(b)), grouping), value = unname(b))
  }
  do.call(rbind, rows)
}

# The patient-level bootstrap: `resamples` times, draw as many patients as there are, with
# replacement, and recompute every contrast, every RMST and every RMST difference (rmst_rows).
# One row per resample and estimate.
bootstrap_bias <- function(cohort, resamples = BOOT_RESAMPLES, seed = BOOT_SEED, grouping = GENOTYPE) {
  x <- analysis_frame(cohort, grouping)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  out <- lapply(seq_len(resamples), function(b) {
    xb <- x[sample.int(nrow(x), nrow(x), replace = TRUE), ]
    xb$group <- droplevels(xb$group)
    quick <- quick_estimates(xb, grouping)
    est <- rbind(bias_estimates(quick, grouping)[, c("quantity", "group", "value")], rmst_rows(quick, grouping))
    data.frame(resample = b, quantity = est$quantity, group = est$group, value = est$value)
  })
  do.call(rbind, out)
}

# Percentile 95% intervals. If any resample couldn't give a value (a median not reached within
# 5 years, say), the interval isn't estimated, and the number of such resamples is reported.
percentile_ci <- function(boot) {
  keys <- unique(boot[, c("quantity", "group")])
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    v <- boot$value[boot$quantity == keys$quantity[i] & boot$group == keys$group[i]]
    missing <- sum(is.na(v))
    lim <- if (missing == 0) stats::quantile(v, c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
    data.frame(quantity = keys$quantity[i], group = keys$group[i], lower = lim[1], upper = lim[2],
               resamples = length(v), resamples_missing = missing)
  }))
}

# The section 11 label for one estimate and its interval. `center` is 1 for a ratio, 0 for a difference.
label_bias <- function(estimate, lower, upper, bar, center = 0) {
  d <- estimate - center
  if (is.na(d)) return(NA_character_)
  if (abs(d) < bar - BAR_TOLERANCE) return("not material")
  beyond <- function(v) !is.na(v) && if (d > 0) v - center >= bar - BAR_TOLERANCE else v - center <= -bar + BAR_TOLERANCE
  if (beyond(lower) && beyond(upper)) "clearly material" else "material"
}

# D1 in the primary analysis (plan section 5): a genotype group short of 30 patients "is reported
# descriptively and its contrast is dropped". d1.csv names comparisons, so the short group is the one
# compared with the reference in a comparison D1 didn't fit (a short reference group stops the analysis
# before this: crcbpc.design). S2 and the sensitivity analyses don't use this: plan section 8 has D1
# describe only their comparisons.
described_groups <- function(d1, grouping = GENOTYPE) {
  groups <- grouping$levels[-1]
  groups[contrast_name(groups, grouping) %in% d1$comparison[d1$decision != "compare"]]
}

# Every contrast with its bootstrap interval, bar and label. `d1` is design check D1's decision for
# each comparison (python -m crcbpc.design writes it): a comparison D1 made descriptive only gets no
# label, and neither does a group in `described` (described_groups(d1), in the primary analysis) or in
# `unstable` (a group whose corrected risk set never reaches 20: unstable_groups(), R/stability.R).
# A group whose naive or corrected median isn't reached within 5 years is summarized by RMST instead.
# "All patients" is the positive control: described, beside Brown et al.'s 13.0 months, not labeled.
# `reason` says why `described` is described: D1, or "section 4b" when S1 is descriptive only under the
# plan's fallback (then `described` holds S1's comparison too).
bias_table <- function(bias, boot, d1, grouping = GENOTYPE, described = character(), unstable = character(),
                       reason = "D1") {
  t <- merge(bias[, c("quantity", "group", "value")], percentile_ci(boot), by = c("quantity", "group"), all.x = TRUE)
  names(t)[names(t) == "value"] <- "estimate"
  t$bar <- unname(BARS[t$quantity])
  t$label <- mapply(label_bias, t$estimate, t$lower, t$upper, t$bar,
                    ifelse(t$quantity == "hr_ratio", 1, 0))
  t$label[t$group %in% d1$comparison[d1$decision != "compare"]] <- "not compared (D1)"
  t$label[t$quantity == "median_diff" & is.na(t$estimate) & t$group != ALL_PATIENTS] <-
    "median not reached within 5 years: RMST is the summary"
  t$label[t$group %in% unstable] <- "described: corrected risk set never reaches 20 (section 6)"
  t$label[t$group %in% described] <- sprintf("described, not labeled (%s)", reason)
  t$label[t$group == ALL_PATIENTS] <- "positive control: described, not labeled"
  order <- c("median_diff", "rmst_diff", "hr_ratio", "rmst_contrast_change")
  t[order(match(t$quantity, order), match(t$group, c(ALL_PATIENTS, grouping$levels,
                                                      contrast_name(grouping$levels[-1], grouping)))), ]
}
