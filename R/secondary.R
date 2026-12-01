# The secondary analyses (plan section 7) and the sensitivity analyses that rerun the passes (section 8).
# Each runs the primary analysis's own code, on other patients or other groups:
#
#   S1   passes 1, 2 and 3a: MSI-H/dMMR vs MSS/pMMR (section 4b)
#   SA8  S1 without the discordant patients
#   SA9  S1 with every MSI/MMR result, whatever its date
#   S2   passes 1 and 2, with time measured from the start of first-line treatment
#   SA1  passes 1 and 2: first report within 6 months of diagnosis
#   SA3  passes 1 and 2: co-mutant tumors left out
#   SA4  passes 1 and 2: wild type without other BRAF variants in exons 11 and 15
#   SA7  passes 1 and 2: adenocarcinoma only
#   SA2  pass 3a with the Cox model stratified by center instead of adjusted for it
#
# Who each one keeps comes from sql/06_secondary.sql (the table `secondary`, and `s2_cohort` for S2).
# D1 is applied to each analysis's own patients. (S3 is descriptive: crcbpc.secondary.)
#
#   source("R/passes.R"); source("R/bias.R"); source("R/adjusted.R"); source("R/secondary.R")
#   x <- with_secondary(cohort, secondary)
#   s1 <- run_passes(subset_for(x, "S1"), MSI_MMR)
MSI_MMR <- list(column = "msi_mmr", levels = c("MSS/pMMR", "MSI-H/dMMR"), reference = "MSS/pMMR")
MSI_MMR_ANY_TIME <- list(column = "msi_mmr_any_time", levels = MSI_MMR$levels, reference = MSI_MMR$reference)
MIN_GROUP <- 30L   # D1: patients a group needs before its comparison is fitted (as crcbpc.design.MIN_GROUP)

# Which patients each analysis keeps, and which groups it compares. `x` is the analysis cohort with the
# `secondary` columns (with_secondary).
SUBSETS <- list(
  S1  = list(grouping = MSI_MMR,          keep = function(x) x$msi_mmr %in% MSI_MMR$levels),
  SA8 = list(grouping = MSI_MMR,          keep = function(x) x$msi_mmr %in% MSI_MMR$levels & !x$discordant),
  SA9 = list(grouping = MSI_MMR_ANY_TIME, keep = function(x) x$msi_mmr_any_time %in% MSI_MMR$levels),
  SA1 = list(grouping = GENOTYPE,         keep = function(x) x$within_6_months),
  SA3 = list(grouping = GENOTYPE,         keep = function(x) !x$co_mutant),
  SA4 = list(grouping = GENOTYPE,         keep = function(x) !(x$genotype == "Wild type" & x$braf_other)),
  SA7 = list(grouping = GENOTYPE,         keep = function(x) x$adenocarcinoma)
)

# The analysis cohort's patients in the analysis, with the columns from `secondary`.
with_secondary <- function(cohort, secondary) {
  x <- merge(cohort[cohort$in_analysis, ], secondary[, setdiff(names(secondary), "genotype")], by = "record_id")
  if (nrow(x) != sum(cohort$in_analysis)) stop("the secondary table doesn't match the analysis cohort")
  x
}

# One analysis's patients.
subset_for <- function(x, analysis) {
  keep <- SUBSETS[[analysis]]$keep(x)
  x[!is.na(keep) & keep, ]
}

# D1 on one analysis's own patients, from counts alone: a comparison is fitted if both its groups
# have at least MIN_GROUP patients in the analysis; otherwise it is described, not labeled.
# (python -m crcbpc.design decides the same before any outcome is seen; check_d1 compares the two.)
d1_for <- function(x, grouping, min_n = MIN_GROUP) {
  n <- table(factor(x[[grouping$column]][x$in_analysis], levels = grouping$levels))
  others <- grouping$levels[-1]
  ok <- n[others] >= min_n & n[[grouping$levels[1]]] >= min_n
  data.frame(comparison = contrast_name(others, grouping), n_reference = as.integer(n[[grouping$levels[1]]]),
             n_group = as.integer(n[others]), decision = ifelse(ok, "compare", "descriptive only"), row.names = NULL)
}

# Stops unless R's counts and D1 decisions for one analysis are the ones Python wrote before any
# outcome was analyzed (d1_secondary.csv): both builds must have chosen the same patients.
check_d1 <- function(analysis, x, grouping, d1_secondary) {
  ours <- d1_for(x, grouping)
  theirs <- d1_secondary[d1_secondary$analysis == analysis, names(ours)]
  if (!isTRUE(all.equal(ours, theirs, check.attributes = FALSE))) {
    stop(analysis, ": R's patients differ from the ones D1 counted in Python")
  }
  invisible(ours)
}

# D1 for S1 (plan section 5): if either S1 group is short, "S1 is descriptive only", so its groups' own
# bias estimates are described too, not just the comparison (`described` in R/bias.R). S2 and the
# sensitivity analyses, SA8 and SA9 included, describe only a comparison (plan section 8).
s1_described <- function(d1, grouping = MSI_MMR) {
  if (any(d1$decision != "compare")) grouping$levels else character()
}

# Plan section 4b's fallback with no panel sizes: "S1 is descriptive only", whatever D1 decides. Its groups
# and its comparison are all described, not labeled, in passes 1, 2 and 3a.
s1_all_described <- function(grouping = MSI_MMR) {
  c(grouping$levels, contrast_name(grouping$levels[-1], grouping))
}

# Passes 1 and 2 on one analysis's patients: every estimate, and the bias table with bootstrap
# intervals and section 11 labels. Groups in `described` are described, not labeled, for `reason`
# (s1_described, for D1; s1_all_described, for section 4b).
run_passes <- function(x, grouping, resamples = BOOT_RESAMPLES, described = character(), reason = "D1") {
  est <- pass_estimates(x, grouping)
  boot <- bootstrap_bias(x, resamples, grouping = grouping)
  list(estimates = est,
       bias = bias_table(bias_estimates(est, grouping), boot, d1_for(x, grouping), grouping, described, reason = reason),
       rmst = rmst_table(est, boot, grouping))
}

# Pass 3a on one analysis's patients, coded as `plan` says (the knots are set from these patients).
# center = "stratified" is SA2. `described` and `reason` as in run_passes.
run_adjusted <- function(x, covariates, plan, grouping, center = "adjusted", resamples = BOOT_RESAMPLES,
                         described = character(), reason = "D1") {
  frame <- model_frame(x, covariates, plan, grouping = grouping)
  est <- adjusted_estimates(frame, grouping, center)
  boot <- bootstrap_adjusted(frame, resamples, grouping = grouping, center = center)
  list(estimates = est, bias = bias_table(adjusted_bias(est), boot, d1_for(x, grouping), grouping, described,
                                          reason = reason))
}

# Corrected HRs with robust 95% CIs, from a table of estimates (passes or 3a): for the summaries.
corrected_hrs <- function(est) {
  lhr <- est[est$quantity == "log_hr" & est$pass %in% c("corrected", "3a corrected"), ]
  se_rows <- est[est$quantity == "robust_se", ]
  se <- se_rows$value[match(paste(lhr$pass, lhr$group), paste(se_rows$pass, se_rows$group))]
  z <- stats::qnorm(0.975)
  data.frame(pass = lhr$pass, contrast = lhr$group, hr = exp(lhr$value),
             lower = exp(lhr$value - z * se), upper = exp(lhr$value + z * se))
}
