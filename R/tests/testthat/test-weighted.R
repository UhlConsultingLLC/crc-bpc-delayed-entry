source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "bias.R"))
source(file.path("..", "..", "adjusted.R"))
source(file.path("..", "..", "weighted.R"))

FRAME <- local({
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  run_sql(con, "04_covariates.sql")
  cohort <- DBI::dbGetQuery(con, "SELECT * FROM analysis_cohort")
  covariates <- DBI::dbGetQuery(con, "SELECT * FROM covariates")
  DBI::dbDisconnect(con, shutdown = TRUE)
  plan <- list(missing_data_rule = "complete case",
               year_bands = list("2012 or earlier" = "2015 or earlier", "2013-2015" = "2015 or earlier",
                                 "2016-2018" = "2016-2018"))
  model_frame(cohort, covariates, plan)
})
W <- iptw(FRAME)

test_that("the weights are stabilized ATE weights, trimmed at the 1st and 99th percentiles", {
  expect_equal(W$estimand, "ATE")
  raw <- WeightIt::weightit(PS_FORMULA, data = FRAME, method = "glm", estimand = "ATE", stabilize = TRUE)$weights
  # WeightIt takes each percentile as one patient's own weight (R's quantile type 3), not a value
  # between two of them (type 7, R's default).
  limits <- stats::quantile(raw, c(0.01, 0.99), names = FALSE, type = 3)
  expect_equal(range(W$weights), limits)                                # nothing beyond the two percentiles
  expect_equal(W$weights[raw > limits[1] & raw < limits[2]], raw[raw > limits[1] & raw < limits[2]])
  # Stabilized: each group's weights add up to about its own size, not to the whole cohort's.
  sums <- as.numeric(tapply(raw, FRAME$group, sum))
  expect_equal(sums, as.numeric(table(FRAME$group)), tolerance = 0.05)
})

test_that("weights of 1 give exactly the unweighted medians, RMST and HRs", {
  ones <- rep(1, nrow(FRAME))
  est <- weighted_estimates(FRAME, ones)
  plain <- rbind(km_summaries(FRAME, "corrected"), cox_hr(FRAME, "corrected"))
  for (q in c("median", "rmst_3y")) for (g in GENOTYPE_LEVELS) {
    expect_equal(est$value[est$pass == "3b corrected" & est$quantity == q & est$group == g],
                 plain$value[plain$quantity == q & plain$group == g], info = paste(q, g))
  }
  for (g in c("RAS-mutant vs wild type", "BRAF V600E vs wild type")) {
    expect_equal(est$value[est$pass == "3b corrected" & est$quantity == "log_hr" & est$group == g],
                 plain$value[plain$quantity == "log_hr" & plain$group == g], tolerance = 1e-9)
  }
})

test_that("the real weights change the estimates, in the curves and in the Cox model", {
  weighted <- weighted_estimates(FRAME, W$weights)
  plain <- weighted_estimates(FRAME, rep(1, nrow(FRAME)))
  pick <- function(e, q, g) e$value[e$pass == "3b corrected" & e$quantity == q & e$group == g]
  expect_false(isTRUE(all.equal(pick(weighted, "rmst_3y", "BRAF V600E"), pick(plain, "rmst_3y", "BRAF V600E"))))
  expect_false(isTRUE(all.equal(pick(weighted, "log_hr", "BRAF V600E vs wild type"),
                                pick(plain, "log_hr", "BRAF V600E vs wild type"))))
})

test_that("balance is checked on every term, and 0.1 itself misses the target", {
  bal <- balance(W)
  expect_true(all(c("age_dx", "age_curve", "sex_Female", "center_MSK", "location_Other", "model_band_2016-2018") %in% bal$term))
  expect_true(all(bal$smd_before >= 0 & bal$smd_after >= 0))
  expect_true(balanced(data.frame(smd_after = c(0.05, 0.0999))))
  expect_false(balanced(data.frame(smd_after = c(0.05, 0.1))))          # "below 0.1": 0.1 is not below
})

test_that("each term names the pair of groups with the largest difference, before and after weighting", {
  bal <- balance(W)
  labels <- c("RAS-mutant vs wild type", "BRAF V600E vs wild type", "BRAF V600E vs RAS-mutant")
  expect_true(all(bal$pair_before %in% labels) && all(bal$pair_after %in% labels))
  per <- cobalt::bal.tab(W, stats = "m", binary = "std", un = TRUE, which.treat = .all)$Pair.Balance
  names(per) <- pair_label(names(per))
  for (i in seq_len(nrow(bal))) {                  # the named pair's difference is the largest one reported
    expect_equal(abs(per[[bal$pair_before[i]]]$Balance[bal$term[i], "Diff.Un"]), bal$smd_before[i], info = bal$term[i])
    expect_equal(abs(per[[bal$pair_after[i]]]$Balance[bal$term[i], "Diff.Adj"]), bal$smd_after[i], info = bal$term[i])
  }
})

test_that("a category one group never has can't be balanced: no BRAF V600E tumor is located 'Other'", {
  expect_equal(sum(FRAME$genotype == "BRAF V600E" & FRAME$location == "Other"), 0)
  bal <- balance(W)
  expect_gt(bal$smd_after[bal$term == "location_Other"], SMD_TARGET)
  expect_false(balanced(bal))
})

test_that("the 3b contrasts are weighted naive minus weighted corrected", {
  est <- data.frame(pass = rep(c("3b naive", "3b corrected"), each = 3), quantity = rep(c("median", "rmst_3y", "rmst_3y"), 2),
                    group = rep(c("Wild type", "Wild type", "RAS-mutant"), 2), value = c(30, 27, 28, 26, 25, 27))
  b <- weighted_bias(est)
  get <- function(q, g) b$value[b$quantity == q & b$group == g]
  expect_equal(get("median_diff", "Wild type"), 4)
  expect_equal(get("rmst_diff", "RAS-mutant"), 1)
  expect_equal(get("rmst_contrast_change", "RAS-mutant vs wild type"), (28 - 27) - (27 - 25))
  expect_false("All patients" %in% b$group)                               # 3b standardizes groups, not the whole
})

test_that("the bootstrap refits the weights in each resample and repeats with its seed", {
  a <- bootstrap_weighted(FRAME, resamples = 3)
  expect_identical(a, bootstrap_weighted(FRAME, resamples = 3))
  v <- a$value[a$pass == "3b corrected" & a$quantity == "rmst_3y" & a$group == "BRAF V600E"]
  expect_gt(stats::sd(v), 0.01)
  # Refitted, not reused: the first resample, done by hand, with weights from its own propensity model.
  set.seed(BOOT_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  xb <- FRAME[sample.int(nrow(FRAME), nrow(FRAME), replace = TRUE), ]
  xb$group <- droplevels(xb$group)
  by_hand <- weighted_estimates(xb, iptw(xb)$weights, robust = FALSE)
  first <- a[a$resample == 1 & a$pass %in% WEIGHTED, ]
  expect_equal(first$value, by_hand$value)
  expect_false(isTRUE(all.equal(iptw(xb)$weights, W$weights[match(xb$record_id, FRAME$record_id)])))
})

test_that("an imperfect balance labels every 3b row; a good one labels none", {
  est <- weighted_estimates(FRAME, W$weights)
  boot <- bootstrap_weighted(FRAME, resamples = 3)
  d1 <- data.frame(comparison = c("RAS-mutant vs wild type", "BRAF V600E vs wild type"), decision = "compare")
  bad <- weighted_tables(est, boot, d1, data.frame(smd_after = 0.2))
  good <- weighted_tables(est, boot, d1, data.frame(smd_after = 0.05))
  expect_true(all(c(bad$curves$note, bad$hrs$note, bad$bias$note) == "imperfectly balanced"))
  expect_true(all(c(good$curves$note, good$hrs$note, good$bias$note) == ""))
  # D1 short of BRAF V600E: its weighted median and RMST bias are described, its comparison not compared.
  short <- weighted_tables(est, boot, transform(d1, decision = c("compare", "descriptive only")),
                           data.frame(smd_after = 0.05))$bias
  expect_equal(unique(short$label[short$group == "BRAF V600E"]), "described, not labeled (D1)")
  expect_equal(unique(short$label[short$group == "BRAF V600E vs wild type"]), "not compared (D1)")
  expect_false(any(grepl("D1", short$label[short$group %in% c("RAS-mutant", "Wild type", "RAS-mutant vs wild type")])))
})

test_that("the plan's numbers are the ones in the code", {
  expect_equal(TRIM_AT, 0.99)
  expect_equal(SMD_TARGET, 0.1)
  expect_equal(all.vars(PS_FORMULA), c("group", "age_dx", "age_curve", "sex", "center", "location", "model_band"))
})
