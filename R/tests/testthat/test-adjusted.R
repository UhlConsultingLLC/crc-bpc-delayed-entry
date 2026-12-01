source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "bias.R"))
source(file.path("..", "..", "adjusted.R"))

FIXTURE <- local({
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  run_sql(con, "04_covariates.sql")
  out <- list(cohort = DBI::dbGetQuery(con, "SELECT * FROM analysis_cohort"),
              covariates = DBI::dbGetQuery(con, "SELECT * FROM covariates"))
  DBI::dbDisconnect(con, shutdown = TRUE)
  out
})
# The decisions python -m crcbpc.design makes on the made-up data (crcbpc.covariates.model_plan).
PLAN <- list(missing_data_rule = "complete case",
             year_bands = list("2012 or earlier" = "2015 or earlier", "2013-2015" = "2015 or earlier",
                               "2016-2018" = "2016-2018"))
FRAME <- model_frame(FIXTURE$cohort, FIXTURE$covariates, PLAN)

test_that("the spline's curved term is 0 below the first knot and straight beyond the last", {
  k <- c(40, 55, 70)
  expect_equal(rcs_term(c(20, 30, 40), k), c(0, 0, 0))
  beyond <- rcs_term(c(80, 90, 100), k)
  expect_equal(diff(diff(beyond)), 0)                                   # equal steps: a straight line
  inside <- rcs_term(c(45, 50, 55, 60), k)
  expect_true(abs(diff(diff(inside))[1]) > 1e-6)                        # curved between the knots
})

test_that("the hand-written spline gives the same model as R's natural spline with the same knots", {
  k <- attr(FRAME, "knots")
  ours <- survival::coxph(adjusted_formula("corrected"), data = FRAME, ties = "efron")
  ns_formula <- stats::as.formula(sprintf(paste(
    "survival::Surv(entry_day, exit_day, event) ~ group +",
    "splines::ns(age_dx, knots = %.17g, Boundary.knots = c(%.17g, %.17g)) + sex + center + location + model_band"),
    k[2], k[1], k[3]))
  theirs <- survival::coxph(ns_formula, data = FRAME, ties = "efron")
  g <- grep("^group", names(stats::coef(ours)), value = TRUE)
  expect_equal(stats::coef(ours)[g], stats::coef(theirs)[g], tolerance = 1e-8)
  expect_equal(ours$loglik, theirs$loglik, tolerance = 1e-10)
})

test_that("the model frame codes the covariates as the plan says", {
  expect_equal(nrow(FRAME), 657)                                        # 658 in the analysis, 1 missing sex
  expect_equal(attr(FRAME, "left_out"), 1)
  expect_equal(attr(FRAME, "knots"), unname(stats::quantile(FRAME$age_dx, c(0.1, 0.5, 0.9))))
  expect_equal(levels(FRAME$center)[1], "MSK")                          # the plan's reference center
  expect_equal(levels(FRAME$model_band), c("2015 or earlier", "2016-2018"))
  expect_equal(levels(FRAME$group)[1], "Wild type")
})

test_that("more than 5% missing stops the run: multiple imputation isn't written yet", {
  expect_error(model_frame(FIXTURE$cohort, FIXTURE$covariates, modifyList(PLAN, list(missing_data_rule = "multiple imputation"))),
               "multiple imputation")
})

test_that("patients with no time at risk are left out of the model", {
  cohort <- FIXTURE$cohort
  cohort$in_analysis[1:10] <- FALSE
  expect_equal(nrow(model_frame(cohort, FIXTURE$covariates, PLAN)), 657 - sum(cohort$record_id[1:10] %in% FRAME$record_id))
})

test_that("both passes give genotype HRs, with robust and model-based SEs", {
  est <- adjusted_estimates(FRAME)
  expect_setequal(unique(est$pass), c("3a naive", "3a corrected"))
  expect_setequal(unique(est$group), c("RAS-mutant vs wild type", "BRAF V600E vs wild type"))
  se <- function(q) est$value[est$quantity == q]
  expect_false(isTRUE(all.equal(se("robust_se"), se("model_se"))))
  ratio <- adjusted_bias(est)
  lhr <- function(p, g) est$value[est$pass == p & est$quantity == "log_hr" & est$group == g]
  expect_equal(ratio$value[ratio$group == "BRAF V600E vs wild type"],
               exp(lhr("3a naive", "BRAF V600E vs wild type") - lhr("3a corrected", "BRAF V600E vs wild type")))
})

test_that("the bootstrap keeps the covariate coding fixed and repeats with its seed", {
  a <- bootstrap_adjusted(FRAME, resamples = 3)
  expect_identical(a, bootstrap_adjusted(FRAME, resamples = 3))
  expect_equal(nrow(a), 3 * 2)
  expect_gt(stats::sd(a$value[a$group == "BRAF V600E vs wild type"]), 0.001)   # drawn with replacement, so they differ
  xb <- FRAME[sample.int(nrow(FRAME), nrow(FRAME), replace = TRUE), ]
  expect_equal(xb$age_curve, rcs_term(xb$age_dx, attr(FRAME, "knots")))  # the knots don't move
})

test_that("the plan's numbers are the ones in the code", {
  expect_equal(KNOT_PROBS, c(0.10, 0.50, 0.90))
  expect_equal(CENTER_REFERENCE, "MSK")
})
