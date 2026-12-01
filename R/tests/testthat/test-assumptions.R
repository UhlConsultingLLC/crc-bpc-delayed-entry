source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "assumptions.R"))

COHORT <- local({
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  x <- DBI::dbGetQuery(con, "SELECT * FROM analysis_cohort")
  DBI::dbDisconnect(con, shutdown = TRUE)
  x
})

# Hand-made groups whose hazards cross: RAS-mutant patients die fast in the first months, but those who
# get past them live longer than wild type. Proportional hazards can't describe that.
crossing <- function() {
  n <- 80
  wt <- data.frame(genotype = "Wild type", exit_day = seq(60, 2500, length.out = n), event = 1)
  ras <- data.frame(genotype = "RAS-mutant", exit_day = c(seq(10, 150, length.out = n / 2), seq(400, 4000, length.out = n / 2)),
                    event = 1)
  d <- rbind(wt, ras)
  d$record_id <- sprintf("p%03d", seq_len(nrow(d)))
  d$entry_day <- 5
  d$in_analysis <- TRUE
  d
}

test_that("SA5 on the made-up data: proportional hazards isn't rejected", {
  ph <- ph_test(COHORT)
  expect_equal(ph$term, c("group", "GLOBAL"))
  expect_equal(ph$p[ph$term == "GLOBAL"], 0.0984, tolerance = 1e-3)
  expect_false(ph_rejected(ph))
})

test_that("SA5 rejects proportional hazards when hazards cross, and the split HRs show how", {
  d <- crossing()
  expect_true(ph_rejected(ph_test(d)))
  s <- split_hrs(d)
  expect_equal(s$period, c("first 12 months", "after 12 months"))
  expect_gt(s$hr[s$period == "first 12 months"], 1)          # RAS-mutant dies faster early
  expect_lt(s$hr[s$period == "after 12 months"], 1)          # and slower later
})

test_that("splitting at 12 months keeps every day at risk and every death", {
  x <- analysis_frame(COHORT)
  f <- stats::as.formula("Surv(entry_day, exit_day, event) ~ .", env = asNamespace("survival"))
  s <- survival::survSplit(f, data = x, cut = SPLIT_DAYS, start = "tstart", end = "tstop", episode = "period")
  expect_equal(sum(s$tstop - s$tstart), sum(x$exit_day - x$entry_day))
  expect_equal(sum(s$event), sum(x$event))
  late <- x$record_id[x$entry_day >= SPLIT_DAYS]
  expect_true(all(s$period[s$record_id %in% late] == 2))       # entered after 12 months: only the second period
})

test_that("Kendall's tau by hand: four patients", {
  # A pair counts only if both were followed at once (the later entry comes before the earlier exit)
  # and the earlier exit is a death. Pairs (1,2), (1,3), (2,4) and (3,4) agree in order, (2,3)
  # disagrees, and (1,4) never overlapped: (4 - 1) / 5 = 0.6.
  d <- data.frame(record_id = sprintf("p%d", 1:4), genotype = "Wild type", entry_day = c(10, 30, 50, 120),
                  exit_day = c(100, 200, 150, 300), event = c(1, 1, 1, 0), in_analysis = TRUE)
  expect_equal(quasi_independence(d)$tau[1], 0.6)
  # Patient 3 censored: (2,3) and (3,4) no longer count, and the three pairs left all agree.
  d$event[3] <- 0
  expect_equal(quasi_independence(d)$tau[1], 1)
})

test_that("SA6 on the made-up data: entry and survival don't look linked in any group", {
  q <- quasi_independence(COHORT)
  expect_equal(q$group, c("All patients", "Wild type", "RAS-mutant", "BRAF V600E"))
  expect_equal(q$tau[q$group == "All patients"], -0.0113, tolerance = 1e-3)
  expect_false(any(q$flagged))
  # A 95% CI: 1.96 SEs each side of tau. It excludes 0 exactly when tranSurv's two-sided p is below 0.05.
  expect_equal(q$upper - q$tau, stats::qnorm(0.975) * q$se)
  expect_equal(q$tau - q$lower, stats::qnorm(0.975) * q$se)
  expect_equal(q$flagged, q$p < 0.05)
})

test_that("SA6 flags a group whose survival is tied to when it entered", {
  # Survival measured from diagnosis ends soon after entry: the later the report, the later the death.
  e <- seq(10, 600, length.out = 60)
  d <- data.frame(record_id = sprintf("p%02d", 1:60), genotype = "Wild type", entry_day = e,
                  exit_day = e + 40 + (seq_len(60) %% 7) * 5, event = 1, in_analysis = TRUE)
  q <- quasi_independence(d)
  expect_true(q$flagged[q$group == "Wild type"])
  expect_gt(q$tau[q$group == "Wild type"], 0)
})

test_that("the median rule on a plain curve matches survival's", {
  expect_equal(median_from_curve(c(10, 20, 40), c(0.75, 0.5, 0)), 30)     # 0.5 from day 20 to day 40
  expect_equal(median_from_curve(c(10, 20, 40), c(0.75, 0.5, 0.5)), 20)   # 0.5 to the end
  expect_true(is.na(median_from_curve(c(10, 20), c(0.9, 0.8))))
  x <- analysis_frame(COHORT)
  fit <- survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = x[x$genotype == "Wild type", ])
  expect_equal(median_from_curve(fit$time, fit$surv), unname(stats::quantile(fit, 0.5)$quantile))
})

test_that("tranSurv's own KM agrees with ours, and its transformation-model median sits beside it", {
  tm <- transformation_medians(COHORT)
  ours <- km_summaries(COHORT, "corrected")
  for (g in GENOTYPE_LEVELS) {
    expect_equal(tm$median_km[tm$group == g], ours$value[ours$quantity == "median" & ours$group == g], info = g)
  }
  expect_true(all(is.finite(tm$a)))
  expect_type(tm$warning, "character")
  # tranSurv 1.2.4's transformation-model medians on the made-up data, in months: lower than KM's in every
  # group, even where a is near 0. If tranSurv changes, these change with it.
  expect_equal(tm$median_transformation, c(25.40, 28.25, 10.71), tolerance = 0.01)
  expect_true(all(tm$median_transformation < tm$median_km))
})

test_that("the plan's numbers are the ones in the code", {
  expect_equal(PH_ALPHA, 0.01)
  expect_equal(SPLIT_DAYS, 365.25)
  expect_equal(TAU_METHOD, "MB")
})
