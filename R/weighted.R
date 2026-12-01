# Pass 3b of the primary analysis (plan section 6): survival curves standardized by inverse
# probability of treatment weighting (IPTW), in a weighted naive and a weighted corrected version.
#
# The "treatment" is the genotype group. A multinomial propensity model, fitted with WeightIt, gives
# each patient's chance of being in their own group given the covariates of pass 3a. Weighting each
# patient by the inverse of that chance makes every group look like the whole analyzed cohort in
# those covariates: WeightIt's estimand "ATE", which here means standardized to the sequenced cohort,
# not a causal effect. The weights are stabilized, then trimmed at the 1st and 99th percentiles.
# Balance is checked with cobalt (target: every absolute standardized mean difference, SMD, below
# 0.1), reported whatever it shows, and the model is never re-specified. If any SMD stays at 0.1 or
# above, 3a remains the main adjusted result and the 3b results are labeled imperfectly balanced.
#
#   source("R/passes.R"); source("R/bias.R"); source("R/adjusted.R"); source("R/weighted.R")
#   frame <- model_frame(cohort, covariates, plan)     # as in pass 3a
#   w <- iptw(frame)
#   balance(w)
#   est <- weighted_estimates(frame, w$weights)
PS_FORMULA <- group ~ age_dx + age_curve + sex + center + location + model_band   # pass 3a's covariates
TRIM_AT <- 0.99          # with lower = TRUE: the 1st and 99th percentiles (plan section 6). WeightIt
                         # takes each as one patient's own weight (quantile type 3), not a value between two
SMD_TARGET <- 0.1
WEIGHTED <- c(naive = "3b naive", corrected = "3b corrected")

# Stabilized ATE weights from a multinomial propensity model, trimmed at the 1st and 99th percentiles.
iptw <- function(frame) {
  w <- WeightIt::weightit(PS_FORMULA, data = frame, method = "glm", estimand = "ATE", stabilize = TRUE)
  suppressMessages(WeightIt::trim(w, at = TRIM_AT, lower = TRUE))
}

# Balance on every term of the propensity model, before and after weighting: for each term, the largest
# absolute SMD across the pairs of groups, and which pair that is. Binary terms are standardized too
# ("binary = std"), so every number is an SMD, as the plan's target says.
balance <- function(w) {
  b <- cobalt::bal.tab(w, stats = "m", binary = "std", un = TRUE)$Balance.Across.Pairs
  out <- data.frame(term = rownames(b), smd_before = abs(b$Max.Diff.Un), smd_after = abs(b$Max.Diff.Adj),
                    row.names = NULL)
  pairs <- cobalt::bal.tab(w, stats = "m", binary = "std", un = TRUE, which.treat = .all)$Pair.Balance
  largest <- function(column) {
    m <- vapply(pairs, function(p) abs(p$Balance[out$term, column]), numeric(nrow(out)))
    m <- matrix(m, nrow = nrow(out))                    # terms x pairs, even for a single term
    pair_label(names(pairs))[max.col(m, ties.method = "first")]
  }
  out$pair_before <- largest("Diff.Un")
  out$pair_after <- largest("Diff.Adj")
  out
}

# cobalt names a pair "RAS-mutant vs. Wild type"; the tables say "RAS-mutant vs wild type".
pair_label <- function(x) sub(" vs\\. ", " vs ", sub(" vs\\. Wild type$", " vs. wild type", x))

# TRUE if every term is below the target after weighting.
balanced <- function(bal) all(bal$smd_after < SMD_TARGET)

# The weighted median and 3-year RMST for each genotype group and pass, in months; quick (no CIs),
# because the plan's intervals for weighted curves come from the bootstrap.
weighted_curves <- function(frame, weights, pass) {
  x <- frame
  x$w <- weights
  do.call(rbind, lapply(levels(x$group), function(g) {
    d <- x[x$group == g, ]
    fit <- survival::survfit(pass_formula(pass, "1"), data = d, weights = w, conf.type = "none")
    m <- within_cap(unname(stats::quantile(fit, probs = 0.5, conf.int = FALSE)))
    data.frame(pass = WEIGHTED[[pass]], quantity = c("median", "rmst_3y"), group = g,
               value = c(m, rmst_days(fit)) / DAYS_PER_MONTH)
  }))
}

# The weighted Cox model for one pass: genotype only, weighted, with robust SEs.
weighted_cox <- function(frame, weights, pass, robust = TRUE) {
  x <- frame
  x$w <- weights
  fit <- if (robust) {
    survival::coxph(pass_formula(pass), data = x, weights = w, ties = "efron", cluster = record_id)
  } else {
    survival::coxph(pass_formula(pass), data = x, weights = w, ties = "efron")
  }
  b <- stats::coef(fit)
  contrast <- contrast_name(sub("^group", "", names(b)))
  out <- data.frame(pass = WEIGHTED[[pass]], quantity = "log_hr", group = contrast, value = unname(b))
  if (robust) out <- rbind(out, data.frame(pass = WEIGHTED[[pass]], quantity = "robust_se", group = contrast,
                                           value = unname(sqrt(diag(fit$var)))))
  out
}

# Each comparison's weighted RMST difference (the group minus wild type), from one pass's curves.
# Plan section 8 (SA5): RMST differences are always reported beside the HRs.
rmst_differences <- function(curves) {
  r <- curves[curves$quantity == "rmst_3y", ]
  reference <- r$value[r$group == GENOTYPE_LEVELS[1]]
  others <- r[r$group != GENOTYPE_LEVELS[1], ]
  if (length(reference) != 1 || nrow(others) == 0) return(curves[0, ])
  data.frame(pass = others$pass, quantity = "rmst_difference", group = contrast_name(others$group),
             value = others$value - reference)
}

# Both passes: weighted medians, RMST, RMST differences and HRs.
weighted_estimates <- function(frame, weights, robust = TRUE) {
  do.call(rbind, lapply(PASSES, function(p) {
    curves <- weighted_curves(frame, weights, p)
    rbind(curves, rmst_differences(curves), weighted_cox(frame, weights, p, robust))
  }))
}

# The adjusted bias within 3b (plan section 6, "medians and RMST"): weighted naive minus weighted
# corrected median and RMST for each group, and the change in the between-group RMST difference.
weighted_bias <- function(est) {
  val <- function(p, q, g) {
    v <- est$value[est$pass == WEIGHTED[[p]] & est$quantity == q & est$group == g]
    if (length(v) == 1) v else NA_real_
  }
  rows <- list()
  for (g in GENOTYPE_LEVELS) {
    rows[[length(rows) + 1]] <- data.frame(quantity = c("median_diff", "rmst_diff"), group = g,
      value = c(val("naive", "median", g) - val("corrected", "median", g),
                val("naive", "rmst_3y", g) - val("corrected", "rmst_3y", g)))
  }
  for (g in GENOTYPE_LEVELS[-1]) {
    gap <- function(p) val(p, "rmst_3y", g) - val(p, "rmst_3y", GENOTYPE_LEVELS[1])
    rows[[length(rows) + 1]] <- data.frame(quantity = "rmst_contrast_change", group = contrast_name(g),
                                           value = gap("naive") - gap("corrected"))
  }
  out <- do.call(rbind, rows)
  out$pass <- "3b bias"
  out[, c("pass", "quantity", "group", "value")]
}

# The patient-level bootstrap for pass 3b. In each resample the weights are refitted (the plan says so)
# and the covariate coding is kept (the knots and bands carried in `frame`). Returns every weighted
# estimate and every contrast, one row per resample.
bootstrap_weighted <- function(frame, resamples = BOOT_RESAMPLES, seed = BOOT_SEED) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  out <- lapply(seq_len(resamples), function(b) {
    xb <- frame[sample.int(nrow(frame), nrow(frame), replace = TRUE), ]
    xb$group <- droplevels(xb$group)
    w <- iptw(xb)$weights                                # refitted on the resample
    est <- weighted_estimates(xb, w, robust = FALSE)
    rbind(data.frame(resample = b, est), data.frame(resample = b, weighted_bias(est)))
  })
  do.call(rbind, out)
}

# The results tables. Each weighted median and RMST gets its bootstrap interval, each HR its robust
# one; each contrast gets its interval, bar and label (R/bias.R). If balance missed the target, every
# 3b row says so: the plan then keeps 3a as the main adjusted result. Groups in `unstable` (corrected
# risk set never reaches 20, from the primary analysis: unstable_groups(), R/stability.R) are described.
weighted_tables <- function(est, boot, d1, bal, unstable = character()) {
  note <- if (balanced(bal)) "" else "imperfectly balanced"
  curves <- est[est$quantity %in% c("median", "rmst_3y", "rmst_difference"), ]
  keyed <- boot[boot$pass %in% WEIGHTED, ]
  keyed$quantity <- paste(keyed$pass, keyed$quantity)
  ci <- percentile_ci(keyed[, c("resample", "quantity", "group", "value")])
  curves$key <- paste(curves$pass, curves$quantity)
  curves <- merge(curves, ci, by.x = c("key", "group"), by.y = c("quantity", "group"), all.x = TRUE)
  curves$key <- NULL
  hr <- est[est$quantity == "log_hr", ]
  se_rows <- est[est$quantity == "robust_se", ]
  se <- se_rows$value[match(paste(hr$pass, hr$group), paste(se_rows$pass, se_rows$group))]
  z <- stats::qnorm(0.975)
  hrs <- data.frame(pass = hr$pass, quantity = "hr", group = hr$group, value = exp(hr$value),
                    lower = exp(hr$value - z * se), upper = exp(hr$value + z * se))
  contrasts <- boot[boot$pass == "3b bias", c("resample", "quantity", "group", "value")]
  bias <- bias_table(weighted_bias(est), contrasts, d1, described = described_groups(d1), unstable = unstable)
  curves$note <- note; hrs$note <- note; bias$note <- note
  list(curves = curves[, c("pass", "quantity", "group", "value", "lower", "upper", "note")],
       hrs = hrs, bias = bias)
}
