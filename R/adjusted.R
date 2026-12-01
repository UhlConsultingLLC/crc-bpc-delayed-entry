# Pass 3a of the primary analysis (plan sections 4c, 6 and 9): Cox models adjusted for age, sex,
# center, tumor location and year band, fitted naive and corrected, so the adjustment is the same on
# both sides. The corrected adjusted HRs are the plan's primary adjusted HRs; they are valid if entry
# and survival are independent given the covariates. The adjusted bias in each comparison is
# HR(naive) / HR(corrected) within 3a, with a bootstrap interval and a section 11 label.
#
#   source("R/passes.R"); source("R/bias.R"); source("R/adjusted.R")
#   frame <- model_frame(cohort, covariates, plan)     # complete cases, coded as the plan says
#   est <- adjusted_estimates(frame)
#   boot <- bootstrap_adjusted(frame)
CENTER_REFERENCE <- "MSK"                     # plan 4c
LOCATION_LEVELS <- c("Left colon", "Right colon", "Rectal", "Other")
SEX_LEVELS <- c("Male", "Female")
KNOT_PROBS <- c(0.10, 0.50, 0.90)             # plan 4c: 3 knots, at these percentiles of age (the rms default)
ADJUSTED <- c(naive = "3a naive", corrected = "3a corrected")

# Harrell's restricted cubic spline with 3 knots: age itself, plus one curved term. The curve is a
# cubic between the knots and a straight line beyond the outer two. Divided by (k3 - k1)^2, as rms
# does, so its coefficient is on a readable scale (the HRs for genotype don't depend on that).
rcs_term <- function(x, knots) {
  k <- sort(knots)
  pos3 <- function(v) pmax(v, 0)^3
  (pos3(x - k[1]) - pos3(x - k[2]) * (k[3] - k[1]) / (k[3] - k[2]) + pos3(x - k[3]) * (k[2] - k[1]) / (k[3] - k[2])) /
    (k[3] - k[1])^2
}

# The knots: the 10th, 50th and 90th percentiles of age among the patients in the model.
age_knots <- function(age) unname(stats::quantile(age, KNOT_PROBS, type = 7))

# The patients pass 3a models, with their covariates coded as the plan says, and their group (as in
# analysis_frame) in the column `group`. `covariates` is the
# covariates table (sql/04_covariates.sql); `plan` holds the decisions made before any outcome was
# looked at (python -m crcbpc.design writes them): the missing-data rule and the year-band merges.
# Patients with no time at risk (D2) are left out; so is anyone missing a covariate, which the
# complete-case rule allows (plan section 9). `knots` are set from the patients in the model unless given.
model_frame <- function(cohort, covariates, plan, knots = NULL, grouping = GENOTYPE) {
  if (plan$missing_data_rule != "complete case") {
    stop("more than 5% of eligible patients lack a covariate: the plan (section 9) needs multiple ",
         "imputation, which isn't written yet")
  }
  x <- merge(analysis_frame(cohort, grouping), covariates[, c("record_id", "age_dx", "sex", "center", "location", "year_band")],
             by = "record_id")
  x$model_band <- unname(unlist(plan$year_bands)[x$year_band])
  keep <- stats::complete.cases(x[, c("age_dx", "sex", "center", "location", "model_band")])
  x <- x[keep, ]
  x$group <- droplevels(x$group)
  x$sex <- droplevels(factor(x$sex, levels = SEX_LEVELS))
  x$center <- droplevels(stats::relevel(factor(x$center), ref = CENTER_REFERENCE))
  x$location <- droplevels(factor(x$location, levels = LOCATION_LEVELS))
  bands <- unique(unname(unlist(plan$year_bands)))
  x$model_band <- droplevels(factor(x$model_band, levels = bands))
  if (is.null(knots)) knots <- age_knots(x$age_dx)
  x$age_curve <- rcs_term(x$age_dx, knots)
  attr(x, "knots") <- knots
  attr(x, "left_out") <- sum(!keep)
  x
}

# The adjusted model for one pass: the group plus the five covariates (age as a spline: age_dx and
# age_curve). Efron's method for ties, robust SEs (cluster on the patient), as in passes 1 and 2.
# center = "stratified" is SA2: each center gets its own baseline hazard instead of an HR.
adjusted_formula <- function(pass, center = "adjusted") {
  term <- switch(center, adjusted = "center", stratified = "strata(center)", stop("unknown center: ", center))
  stats::update(pass_formula(pass), stats::as.formula(paste(". ~ . + age_dx + age_curve + sex +", term, "+ location + model_band")))
}

adjusted_cox <- function(frame, pass, robust = TRUE, center = "adjusted") {
  if (robust) {
    survival::coxph(adjusted_formula(pass, center), data = frame, ties = "efron", cluster = record_id)
  } else {
    survival::coxph(adjusted_formula(pass, center), data = frame, ties = "efron")
  }
}

# Both passes' group HRs: log HR, model-based SE and robust SE for each comparison with the reference.
adjusted_estimates <- function(frame, grouping = GENOTYPE, center = "adjusted") {
  rows <- list()
  for (p in PASSES) {
    fit <- adjusted_cox(frame, p, center = center)
    g <- grep("^group", names(stats::coef(fit)), value = TRUE)
    contrast <- contrast_name(sub("^group", "", g), grouping)
    est <- list(log_hr = stats::coef(fit)[g], model_se = sqrt(diag(fit$naive.var))[match(g, names(stats::coef(fit)))],
                robust_se = sqrt(diag(fit$var))[match(g, names(stats::coef(fit)))])
    for (q in names(est)) {
      rows[[length(rows) + 1]] <- data.frame(pass = ADJUSTED[[p]], quantity = q, group = contrast, years = NA_real_,
                                             value = unname(est[[q]]), n_risk = NA_real_)
    }
  }
  do.call(rbind, rows)
}

# The adjusted bias in each comparison: HR(naive) / HR(corrected), both adjusted.
adjusted_bias <- function(est) {
  contrasts <- unique(est$group[est$quantity == "log_hr"])
  val <- function(p, g) est$value[est$pass == p & est$quantity == "log_hr" & est$group == g]
  data.frame(pass = "3a bias", quantity = "hr_ratio", group = contrasts, years = NA_real_,
             value = vapply(contrasts, function(g) exp(val(ADJUSTED[["naive"]], g) - val(ADJUSTED[["corrected"]], g)), 1),
             n_risk = NA_real_)
}

# The patient-level bootstrap for the adjusted HR ratios. The covariate coding (the knot ages and the
# merged year bands) is fixed from the patients in the model; each resample refits both models.
bootstrap_adjusted <- function(frame, resamples = BOOT_RESAMPLES, seed = BOOT_SEED, grouping = GENOTYPE,
                               center = "adjusted") {
  others <- levels(frame$group)[-1]
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  out <- lapply(seq_len(resamples), function(b) {
    xb <- frame[sample.int(nrow(frame), nrow(frame), replace = TRUE), ]
    lhr <- vapply(PASSES, function(p) {
      cf <- stats::coef(adjusted_cox(xb, p, robust = FALSE, center = center))
      cf[paste0("group", others)]
    }, numeric(length(others)))
    lhr <- matrix(lhr, ncol = length(PASSES), dimnames = list(NULL, PASSES))   # one comparison: still a matrix
    data.frame(resample = b, quantity = "hr_ratio", group = contrast_name(others, grouping),
               value = unname(exp(lhr[, "naive"] - lhr[, "corrected"])))
  })
  do.call(rbind, out)
}
