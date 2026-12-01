source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "bias.R"))
source(file.path("..", "..", "stability.R"))

COHORT <- local({
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  x <- DBI::dbGetQuery(con, "SELECT * FROM analysis_cohort")
  DBI::dbDisconnect(con, shutdown = TRUE)
  x
})
STAB <- stability(COHORT)

# Hand-made: 25 patients, one entering on each of days 1 to 25, all followed to day 1,000.
patients <- function(exit = rep(1000, 25), event = rep(0, 25)) {
  data.frame(record_id = sprintf("p%02d", 1:25), genotype = "Wild type", entry_day = 1:25,
             exit_day = exit, event = event, in_analysis = TRUE)
}

test_that("the risk set at t counts patients who entered before t and are followed to t or later", {
  d <- patients()
  expect_equal(risk_set(d, 20), 19)            # the patient entering on day 20 isn't at risk on day 20
  expect_equal(risk_set(d, 20.5), 20)
  d$exit_day[1] <- 30
  expect_equal(risk_set(d, 30), 25)            # everyone has entered, and the first is still at risk on their exit day
  expect_equal(risk_set(d, 30.5), 24)
})

test_that("t* is the entry day after which 20 patients are at risk", {
  expect_equal(t_star(patients()), 20)
  early_death <- patients(exit = c(5, rep(1000, 24)), event = c(1, rep(0, 24)))
  expect_equal(t_star(early_death), 21)        # one left on day 5, so the 20th at risk comes a day later
  s <- stability(early_death)
  expect_equal(s$deaths_by_t_star, 1)
  expect_true(s$co_primary)
  expect_equal(s$risk_set_at_first_death, 4)   # entered on days 1 to 4: four at risk on day 5
  expect_true(is.na(t_star(patients()[1:19, ])))                 # 19 patients can't reach 20
})

test_that("a death on t* itself comes before the risk set reaches 20", {
  # Two patients enter on day 20, so 20 are at risk just after it even though the first patient dies that
  # day: t* is day 20, the death is on t*, and only 19 were at risk when it happened.
  d <- data.frame(record_id = sprintf("p%02d", 1:24), genotype = "Wild type", entry_day = c(1:19, 20, 20, 21:23),
                  exit_day = c(20, rep(1000, 23)), event = c(1, rep(0, 23)), in_analysis = TRUE)
  s <- stability(d)
  expect_equal(s$t_star_days, 20)
  expect_equal(s$risk_set_at_first_death, 19)
  expect_equal(s$deaths_by_t_star, 1)
})

test_that("a group whose risk set never reaches 20 is unstable throughout: no t*, its bias described", {
  few <- patients(exit = c(5, rep(1000, 24)), event = c(1, rep(0, 24)))[1:19, ]   # 19 patients, one early death
  s <- stability(few)
  expect_true(is.na(s$t_star_days))
  expect_false(s$co_primary)                   # no t*, so no conditional contrast either
  expect_equal(unstable_groups(s), "Wild type")
  expect_equal(unstable_groups(STAB), character())   # every made-up group reaches 20
  bias <- data.frame(quantity = c("median_diff", "rmst_diff", "hr_ratio"),
                     group = c("Wild type", "Wild type", "BRAF V600E vs wild type"), value = c(5, 3, 1.5))
  boot <- data.frame(resample = 1, bias[, c("quantity", "group", "value")])
  none <- data.frame(comparison = character(), decision = character())
  lab <- bias_table(bias, boot, none, unstable = unstable_groups(s))
  expect_equal(unique(lab$label[lab$group == "Wild type"]), "described: corrected risk set never reaches 20 (section 6)")
  expect_equal(lab$label[lab$group == "BRAF V600E vs wild type"], "clearly material")   # comparisons keep theirs
  # D1's description wins where both apply.
  both <- bias_table(bias, boot, none, described = "Wild type", unstable = "Wild type")
  expect_equal(unique(both$label[both$group == "Wild type"]), "described, not labeled (D1)")
})

test_that("on the made-up data only BRAF V600E's conditional contrast is co-primary", {
  expect_equal(STAB$t_star_days, c(24, 22, 132))
  expect_equal(STAB$deaths_by_t_star, c(0, 0, 2))
  expect_equal(STAB$co_primary, c(FALSE, FALSE, TRUE))
  expect_equal(STAB$risk_set_at_first_death[3], 14)
})

test_that("with no death before t*, the conditional curves are the ordinary ones", {
  ce <- conditional_estimates(COHORT, STAB)
  plain <- rbind(km_summaries(COHORT, "naive"), km_summaries(COHORT, "corrected"))
  for (p in PASSES) for (q in c("median", "rmst_3y")) {
    expect_equal(ce$value[ce$pass == paste("conditional", p) & ce$quantity == q & ce$group == "Wild type"],
                 plain$value[plain$pass == p & plain$quantity == q & plain$group == "Wild type"], info = paste(p, q))
  }
})

test_that("a conditional curve is S(t) / S(t*), and its RMST is t* plus the area after t*", {
  x <- analysis_frame(COHORT)
  v <- x[x$genotype == "BRAF V600E", ]
  ts <- STAB$t_star_days[STAB$group == "BRAF V600E"]
  full <- survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = v)
  cond <- survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = condition_on(v, ts, "corrected"))
  at <- c(200, 400, 700)
  ratio <- summary(full, times = at)$surv / summary(full, times = ts)$surv
  expect_equal(summary(cond, times = at)$surv, ratio)
  grid <- sort(unique(c(ts, full$time[full$time > ts & full$time < RMST_DAYS], RMST_DAYS)))
  s_grid <- summary(full, times = grid[-length(grid)], extend = TRUE)$surv / summary(full, times = ts)$surv
  expect_equal(rmst_days(cond), ts + sum(diff(grid) * s_grid))
})

test_that("the naive conditional curve starts everyone at t*", {
  x <- analysis_frame(COHORT)
  v <- x[x$genotype == "BRAF V600E", ]
  n <- condition_on(v, 132, "naive")
  expect_true(all(n$entry_day == 132) && all(n$exit_day > 132))
  expect_equal(nrow(n), sum(v$exit_day > 132))
})

test_that("the bootstrap keeps t* fixed and repeats with its seed", {
  a <- bootstrap_conditional(COHORT, STAB, resamples = 4)
  expect_identical(a, bootstrap_conditional(COHORT, STAB, resamples = 4))
  expect_gt(stats::sd(a$value[a$quantity == "rmst_diff" & a$group == "BRAF V600E"]), 0.01)
  # The first resample by hand, with the analysis cohort's t*: the same numbers.
  set.seed(BOOT_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  x <- analysis_frame(COHORT)
  xb <- x[sample.int(nrow(x), nrow(x), replace = TRUE), ]
  by_hand <- conditional_bias(conditional_estimates(xb, STAB))
  expect_equal(a$value[a$resample == 1], by_hand$value)
  expect_false(isTRUE(all.equal(stability(xb)$t_star_days, STAB$t_star_days)))   # its own t* would differ
  # The bootstrap uses the t* it is given: move BRAF V600E's, and its resampled contrasts move too.
  moved <- STAB
  moved$t_star_days[moved$group == "BRAF V600E"] <- 300
  b <- bootstrap_conditional(COHORT, moved, resamples = 4)
  v600e <- function(x) x$value[x$group == "BRAF V600E"]
  expect_false(isTRUE(all.equal(v600e(a), v600e(b))))
  t <- conditional_table(conditional_bias(conditional_estimates(COHORT, STAB)), a, STAB)
  expect_equal(unique(t$label[t$group != "BRAF V600E"]), "described: no death before t*")
  expect_false(any(t$label[t$group == "BRAF V600E"] == "described: no death before t*"))
  # D1 described BRAF V600E: its conditional contrast is described too, and nothing is co-primary.
  d <- conditional_table(conditional_bias(conditional_estimates(COHORT, STAB)), a, STAB, described = "BRAF V600E")
  expect_equal(unique(d$label[d$group == "BRAF V600E"]), "described, not labeled (D1)")
  expect_equal(unique(d$label[d$group != "BRAF V600E"]), "described: no death before t*")
  expect_false(any(d$co_primary))
})

test_that("the plan's number is the one in the code", {
  expect_equal(STABLE_RISK_SET, 20L)
})
