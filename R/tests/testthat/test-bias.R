source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "bias.R"))

FIXTURE_COHORT <- local({
  source(file.path("..", "..", "cohort.R"), local = TRUE)
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  x <- DBI::dbGetQuery(con, "SELECT * FROM analysis_cohort")
  DBI::dbDisconnect(con, shutdown = TRUE)
  x
})

test_that("labels follow section 11, on both sides of each bar", {
  expect_equal(label_bias(3.0, 3.0, 5.0, 3), "clearly material")     # at the bar counts
  expect_equal(label_bias(3.5, 2.5, 5.0, 3), "material")             # the interval crosses the bar
  expect_equal(label_bias(2.9, 2.0, 4.0, 3), "not material")         # the estimate decides
  expect_equal(label_bias(-3.2, -5.0, -3.1, 3), "clearly material")  # either direction
  expect_equal(label_bias(-3.2, -5.0, 1.0, 3), "material")
  expect_equal(label_bias(3.5, NA, NA, 3), "material")               # no interval: never "clearly"
  expect_true(is.na(label_bias(NA, NA, NA, 3)))
})

test_that("a ratio's bar is 0.10 away from 1, and 0.90 is at the bar despite floating point", {
  expect_true(abs(0.9 - 1) < 0.1)                                    # the trap the tolerance handles
  expect_equal(label_bias(0.90, 0.80, 0.90, 0.10, center = 1), "clearly material")
  expect_equal(label_bias(1.10, 1.10, 1.30, 0.10, center = 1), "clearly material")
  expect_equal(label_bias(1.12, 0.98, 1.30, 0.10, center = 1), "material")
  expect_equal(label_bias(1.05, 1.01, 1.09, 0.10, center = 1), "not material")
})

test_that("RMST is the area under the curve from day 0, as survival computes it", {
  # The second group: nobody enters before day 50. survival won't take a cut-off before its first time.
  cases <- list(list(data.frame(entry = c(0, 10, 0, 0), exit = c(10, 20, 30, 25), event = c(1, 1, 0, 1)), c(28, 365)),
                list(data.frame(entry = c(50, 60, 70, 80), exit = c(100, 200, 300, 400), event = c(1, 1, 0, 1)), 365))
  for (case in cases) {
    fit <- survival::survfit(survival::Surv(entry, exit, event) ~ 1, data = case[[1]])
    for (tau in case[[2]]) expect_equal(rmst_days(fit, tau), summary(fit, rmean = tau)$table[["rmean"]])
  }
  expect_equal(rmst_days(survival::survfit(survival::Surv(c(10, 20, 30, 40), c(1, 1, 0, 1)) ~ 1), 50),
               10 + 10 * 3 / 4 + 20 * 1 / 2)                         # 1, then 3/4, then 1/2 to day 40, then 0
})

test_that("the median is survival's, with the midpoint rule, and its interval uses log-log limits", {
  d <- data.frame(record_id = letters[1:4], genotype = "Wild type", entry_day = 0,
                  exit_day = c(10, 20, 30, 40), event = c(1, 1, 0, 1), in_analysis = TRUE)
  m <- km_summaries(d, "naive")
  expect_equal(m$value[m$group == "All patients" & m$quantity == "median"], 30 / DAYS_PER_MONTH)  # 0.5 from 20 to 40
  fx <- km_summaries(FIXTURE_COHORT, "corrected")
  wt <- FIXTURE_COHORT[FIXTURE_COHORT$genotype == "Wild type", ]
  loglog <- stats::quantile(survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = wt,
                                              conf.type = "log-log"), 0.5)
  plain <- stats::quantile(survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = wt), 0.5)
  got <- fx$value[fx$group == "Wild type" & fx$quantity == "median_lower"] * DAYS_PER_MONTH
  expect_equal(got, unname(loglog$lower))
  expect_false(isTRUE(all.equal(got, unname(plain$lower))))           # survival's default would differ
})

test_that("a median after 5 years counts as not reached", {
  d <- data.frame(record_id = letters[1:4], genotype = "Wild type", entry_day = 0,
                  exit_day = c(100, 2000, 2100, 2200), event = c(1, 1, 1, 0), in_analysis = TRUE)
  m <- km_summaries(d, "naive")
  expect_true(is.na(m$value[m$group == "All patients" & m$quantity == "median"]))  # 2,000 days > 5 years
})

test_that("the contrasts are naive minus corrected, and the HR ratio is naive over corrected", {
  est <- data.frame(pass = rep(c("naive", "corrected"), each = 5),
                    quantity = rep(c("median", "rmst_3y", "rmst_3y", "median", "log_hr"), 2),
                    group = rep(c("Wild type", "Wild type", "RAS-mutant", "RAS-mutant", "RAS-mutant vs wild type"), 2),
                    value = c(30, 27, 28, 32, log(1.2), 26, 25, 27, 30, log(1.0)))
  b <- bias_estimates(est)
  get <- function(q, g) b$value[b$quantity == q & b$group == g]
  expect_equal(get("median_diff", "Wild type"), 4)
  expect_equal(get("rmst_diff", "RAS-mutant"), 1)
  expect_equal(get("hr_ratio", "RAS-mutant vs wild type"), 1.2)
  expect_equal(get("rmst_contrast_change", "RAS-mutant vs wild type"), (28 - 27) - (27 - 25))
  expect_true(is.na(get("median_diff", "BRAF V600E")))                 # no estimates: blank, not an error
})

test_that("the bootstrap repeats exactly with its seed, and a blank resample blanks the interval", {
  a <- bootstrap_bias(FIXTURE_COHORT, resamples = 5)
  b <- bootstrap_bias(FIXTURE_COHORT, resamples = 5)
  expect_identical(a, b)
  expect_false(identical(a, bootstrap_bias(FIXTURE_COHORT, resamples = 5, seed = 1)))
  # Drawn with replacement, resamples differ from each other; without it, each would be the same
  # patients in a new order, and every resample would give the same value.
  expect_gt(stats::sd(a$value[a$quantity == "rmst_diff" & a$group == "All patients"]), 0.01)
  a$value[a$quantity == "median_diff" & a$group == "Wild type"][1] <- NA
  ci <- percentile_ci(a)
  row <- ci[ci$quantity == "median_diff" & ci$group == "Wild type", ]
  expect_true(is.na(row$lower))
  expect_equal(row$resamples_missing, 1)
})

test_that("D1, the positive control and an unreached median set the labels", {
  bias <- data.frame(quantity = c("median_diff", "hr_ratio", "median_diff", "median_diff"),
                     group = c("All patients", "BRAF V600E vs wild type", "Wild type", "RAS-mutant"),
                     value = c(4, 1.5, NA, 5))
  boot <- data.frame(resample = 1, quantity = bias$quantity, group = bias$group, value = c(4, 1.5, 1, 5))
  d1 <- data.frame(comparison = c("RAS-mutant vs wild type", "BRAF V600E vs wild type"),
                   decision = c("compare", "descriptive only"))
  t <- bias_table(bias, boot, d1)
  lab <- stats::setNames(t$label, paste(t$quantity, t$group))
  expect_equal(lab[["hr_ratio BRAF V600E vs wild type"]], "not compared (D1)")
  expect_equal(lab[["median_diff All patients"]], "positive control: described, not labeled")
  expect_match(lab[["median_diff Wild type"]], "RMST is the summary")
  expect_equal(lab[["median_diff RAS-mutant"]], "clearly material")    # one resample: interval 5 to 5
})

test_that("D1 describes a short BRAF V600E group's own bias in the primary analysis", {
  d1 <- data.frame(comparison = c("RAS-mutant vs wild type", "BRAF V600E vs wild type", "S1: MSI-H/dMMR vs MSS/pMMR"),
                   decision = "compare")
  expect_equal(described_groups(d1), character())
  short <- transform(d1, decision = c("compare", "descriptive only", "compare"))
  expect_equal(described_groups(short), "BRAF V600E")
  expect_equal(described_groups(transform(d1, decision = c("compare", "compare", "descriptive only"))), character())
  bias <- data.frame(quantity = c("median_diff", "rmst_diff", "median_diff", "hr_ratio", "rmst_contrast_change"),
                     group = c("BRAF V600E", "BRAF V600E", "RAS-mutant", "BRAF V600E vs wild type", "BRAF V600E vs wild type"),
                     value = c(5, NA, 5, 1.5, 3))
  boot <- data.frame(resample = 1, quantity = bias$quantity, group = bias$group, value = c(5, 1, 5, 1.5, 3))
  lab <- function(t) stats::setNames(t$label, paste(t$quantity, t$group))
  t <- lab(bias_table(bias, boot, short, described = described_groups(short)))
  expect_equal(t[["median_diff BRAF V600E"]], "described, not labeled (D1)")   # plan section 5: reported descriptively
  expect_equal(t[["rmst_diff BRAF V600E"]], "described, not labeled (D1)")     # even with no estimate
  expect_equal(t[["hr_ratio BRAF V600E vs wild type"]], "not compared (D1)")
  expect_equal(t[["rmst_contrast_change BRAF V600E vs wild type"]], "not compared (D1)")
  expect_equal(t[["median_diff RAS-mutant"]], "clearly material")
  # Without `described` (S2 and the sensitivity analyses, plan section 8) only the comparison goes.
  expect_equal(lab(bias_table(bias, boot, short))[["median_diff BRAF V600E"]], "clearly material")
})

test_that("every RMST and RMST difference gets a bootstrap interval from the same resamples", {
  est <- pass_estimates(FIXTURE_COHORT)
  boot <- bootstrap_bias(FIXTURE_COHORT, resamples = 5)
  r <- rmst_table(est, boot)
  expect_setequal(unique(r$pass), PASSES)
  expect_equal(nrow(r), 2 * (1 + 3 + 2))                  # per pass: all patients, 3 groups, 2 comparisons
  expect_true(all(r$lower <= r$value & r$value <= r$upper | is.na(r$lower)))
  v <- function(p, q, g) r$value[r$pass == p & r$quantity == q & r$group == g]
  e <- function(p, g) est$value[est$pass == p & est$quantity == "rmst_3y" & est$group == g]
  expect_equal(v("corrected", "rmst_3y", "BRAF V600E"), e("corrected", "BRAF V600E"))
  expect_equal(v("corrected", "rmst_difference", "BRAF V600E vs wild type"), e("corrected", "BRAF V600E") - e("corrected", "Wild type"))
  # The bias contrasts come from the same resamples, unchanged by the extra rows.
  expect_equal(nrow(boot[boot$quantity == "rmst_diff", ]), 5 * 4)
})

test_that("the plan's numbers are the ones in the code", {
  expect_equal(BOOT_RESAMPLES, 1000L)
  expect_equal(BARS, c(median_diff = 3, rmst_diff = 2, hr_ratio = 0.10, rmst_contrast_change = 2))
  expect_equal(RMST_DAYS, 3 * 365.25)
  expect_equal(MEDIAN_CAP_DAYS, 5 * 365.25)
})

test_that("a median at 4.5 years is still reached", {
  d <- data.frame(record_id = letters[1:4], genotype = "Wild type", entry_day = 0,
                  exit_day = c(100, 1640, 1650, 1700), event = c(1, 1, 1, 0), in_analysis = TRUE)
  m <- km_summaries(d, "naive")
  expect_equal(m$value[m$group == "All patients" & m$quantity == "median"], 1645 / DAYS_PER_MONTH)
})
