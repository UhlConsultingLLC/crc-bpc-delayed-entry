source(file.path("..", "..", "passes.R"))

Y <- DAYS_PER_YEAR
# Four patients, times in years (the same ones as python/tests/test_passes.py). A dies at year 1.
# B enters at year 1, the day A dies, and dies at year 2. C is followed to year 3. D dies at year 2.5.
TIE <- data.frame(record_id = c("A", "B", "C", "D"), genotype = c("Wild type", "RAS-mutant", "Wild type", "RAS-mutant"),
                  entry_day = c(0, 1, 0, 0) * Y, exit_day = c(1, 2, 3, 2.5) * Y, event = c(1, 1, 0, 1), in_analysis = TRUE)

all_patients <- function(est) {
  x <- est[est$group == ALL_PATIENTS, ]
  stats::setNames(x$value, x$years)
}

test_that("naive KM counts everyone from day 0", {
  expect_equal(all_patients(km_survival(TIE, "naive", years = c(1, 2))), c("1" = 3 / 4, "2" = 3 / 4 * 2 / 3))
})

test_that("corrected KM counts a patient only after entry: (entry, exit]", {
  expect_equal(all_patients(km_survival(TIE, "corrected", years = c(1, 2))), c("1" = 2 / 3, "2" = 2 / 3 * 2 / 3))
})

test_that("the number at risk at a year mark is counted exactly, so the groups add up to all patients", {
  # E enters at year 1.4, before year 1.5. F enters at year 1.6, after it but before the curve's next time
  # point (B's death at year 2), so summary.survfit would count F at year 1.5 too.
  d <- rbind(TIE, data.frame(record_id = c("E", "F"), genotype = c("Wild type", "RAS-mutant"),
                             entry_day = c(1.4, 1.6) * Y, exit_day = c(4, 3.5) * Y, event = 0, in_analysis = TRUE))
  k <- km_survival(d, "corrected", years = 1.5)
  n <- stats::setNames(k$n_risk, k$group)
  expect_equal(unname(n[ALL_PATIENTS]), 4)                         # B (1, 2], C (0, 3], D (0, 2.5], E (1.4, 4]
  expect_equal(unname(n[ALL_PATIENTS]), sum(n[names(n) != ALL_PATIENTS]))
  expect_equal(km_survival(d, "naive", years = 1.5)$n_risk[1], 5)  # everyone but A, who died at year 1
})

test_that("the Cox model gives log hazard ratios and both kinds of standard error", {
  est <- cox_hr(TIE, "corrected")
  expect_equal(est$quantity, c("log_hr", "model_se", "robust_se"))
  expect_equal(est$group, rep("RAS-mutant vs wild type", 3))   # no BRAF V600E patients: no contrast
  expect_equal(est$value[1], 0.7462582, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(est$value[2], est$value[3])))  # robust and model-based differ
})

test_that("only patients in the analysis are used, and an unknown pass is refused", {
  extra <- rbind(TIE, data.frame(record_id = "E", genotype = "Wild type", entry_day = 0, exit_day = 0.5 * Y,
                                 event = 1, in_analysis = FALSE))
  expect_equal(pass_estimates(extra), pass_estimates(TIE))
  expect_error(km_survival(TIE, "adjusted"), "unknown pass")
})

test_that("model-based errors are the plain Cox model's; robust ones are the sandwich", {
  x <- analysis_frame(TIE)
  plain <- survival::coxph(pass_formula("corrected"), data = x, ties = "efron", model = TRUE)
  est <- cox_hr(TIE, "corrected")
  expect_equal(est$value[est$quantity == "model_se"], unname(sqrt(diag(stats::vcov(plain)))))
  dfbeta <- stats::residuals(plain, type = "dfbeta")
  expect_equal(est$value[est$quantity == "robust_se"], sqrt(sum(dfbeta^2)))
})

test_that("the curve steps are survival's own, and agree with the survival at fixed times", {
  for (p in PASSES) {
    curves <- km_curves(TIE, p)
    expect_setequal(unique(curves$group), c("All patients", "Wild type", "RAS-mutant"))
    fixed <- km_survival(TIE, p)
    for (g in unique(curves$group)) {
      d <- curves[curves$group == g, ]
      expect_true(all(diff(d$day) > 0) && all(diff(d$surv) <= 0))       # one row per time, never rising
      for (y in YEARS) {
        at <- d$surv[d$day <= y * DAYS_PER_YEAR]
        expect_equal(if (length(at)) at[length(at)] else 1,
                     fixed$value[fixed$group == g & fixed$years == y], info = paste(p, g, y))
      }
    }
  }
  x <- analysis_frame(TIE)
  fit <- survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = x)
  all_c <- km_curves(TIE, "corrected")
  all_c <- all_c[all_c$group == "All patients", ]
  expect_equal(all_c$n_risk, fit$n.risk)
  expect_equal(all_c$n_event, fit$n.event)
})
