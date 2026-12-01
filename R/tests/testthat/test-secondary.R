source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))
source(file.path("..", "..", "passes.R"))
source(file.path("..", "..", "bias.R"))
source(file.path("..", "..", "adjusted.R"))
source(file.path("..", "..", "secondary.R"))

BUILT <- local({
  con <- load_raw(file.path(repo_root(), "fixtures", "synthetic_v1"))
  build_analysis_cohort(con)
  invisible(run_sql(con, "04_covariates.sql"))
  build_secondary(con)
  get <- function(sql) DBI::dbGetQuery(con, sql)
  out <- list(cohort = get("SELECT * FROM analysis_cohort ORDER BY record_id"),
              covariates = get("SELECT * FROM covariates ORDER BY record_id"),
              secondary = get("SELECT * FROM secondary ORDER BY record_id"),
              s2 = get("SELECT * FROM s2_cohort ORDER BY record_id"))
  DBI::dbDisconnect(con, shutdown = TRUE)
  out
})
X <- with_secondary(BUILT$cohort, BUILT$secondary)
PLAN <- list(missing_data_rule = "complete case",
             year_bands = list(`2012 or earlier` = "2015 or earlier", `2013-2015` = "2015 or earlier", `2016-2018` = "2016-2018"))

test_that("a grouping is read from its own column: the same groups under another name give the same estimates", {
  renamed <- BUILT$cohort
  renamed$tumor_class <- renamed$genotype
  renamed$genotype <- "not used"
  other <- list(column = "tumor_class", levels = GENOTYPE_LEVELS, reference = "wild type")
  expect_equal(pass_estimates(renamed, other), pass_estimates(BUILT$cohort))
})

test_that("a patient in none of the groups stops the passes", {
  d <- BUILT$cohort
  d$genotype[1] <- "BRAF other"
  expect_error(analysis_frame(d), "aren't in any of the groups")
})

test_that("each analysis keeps the patients the plan says, as Python counted them", {
  n <- function(a, g = SUBSETS[[a]]$grouping) table(factor(subset_for(X, a)[[g$column]], levels = g$levels))
  expect_equal(as.vector(n("S1")), c(441, 40))
  expect_equal(as.vector(n("SA8")), c(441, 38))
  expect_equal(as.vector(n("SA9")), c(487, 41))
  expect_equal(as.vector(n("SA1")), c(183, 192, 28))
  expect_equal(as.vector(n("SA3")), c(296, 320, 38))
  expect_equal(as.vector(n("SA4")), c(289, 324, 38))
  expect_equal(as.vector(n("SA7")), c(283, 296, 37))
  expect_equal(sum(BUILT$s2$in_analysis), 552)
  sa4 <- subset_for(X, "SA4")
  expect_false(any(sa4$genotype == "Wild type" & sa4$braf_other))
  expect_true(any(sa4$genotype == "RAS-mutant" & sa4$braf_other))   # SA4 takes them out of wild type only
})

test_that("D1 on an analysis's own patients, and the check against Python's counts", {
  d <- d1_for(subset_for(X, "SA1"), GENOTYPE)
  expect_equal(d$comparison, c("RAS-mutant vs wild type", "BRAF V600E vs wild type"))
  expect_equal(d$decision, c("compare", "descriptive only"))     # 28 BRAF V600E patients
  python <- data.frame(analysis = "SA1", d)
  expect_silent(check_d1("SA1", subset_for(X, "SA1"), GENOTYPE, python))
  python$n_group[2] <- 29
  expect_error(check_d1("SA1", subset_for(X, "SA1"), GENOTYPE, python), "differ")
  # Exactly 30 is enough; 29 isn't.
  d <- data.frame(genotype = rep(c("Wild type", "RAS-mutant", "BRAF V600E"), c(30, 30, 29)), in_analysis = TRUE)
  expect_equal(d1_for(d, GENOTYPE)$decision, c("compare", "descriptive only"))
})

test_that("S1 compares MSI-H/dMMR with MSS/pMMR, with one HR and its own bias rows", {
  s1 <- run_passes(subset_for(X, "S1"), MSI_MMR, resamples = 20)
  hr <- s1$estimates[s1$estimates$quantity == "log_hr", ]
  expect_setequal(unique(hr$group), "MSI-H/dMMR vs MSS/pMMR")
  expect_setequal(s1$bias$group, c("All patients", "MSS/pMMR", "MSI-H/dMMR", "MSI-H/dMMR vs MSS/pMMR"))
  expect_equal(s1$bias$label[s1$bias$group == "All patients"], rep("positive control: described, not labeled", 2))
  # The RMST contrast, by hand: (naive MSI-H - naive MSS) - (corrected MSI-H - corrected MSS).
  e <- s1$estimates
  r <- function(p, g) e$value[e$pass == p & e$quantity == "rmst_3y" & e$group == g]
  by_hand <- (r("naive", "MSI-H/dMMR") - r("naive", "MSS/pMMR")) - (r("corrected", "MSI-H/dMMR") - r("corrected", "MSS/pMMR"))
  expect_equal(s1$bias$estimate[s1$bias$quantity == "rmst_contrast_change"], by_hand)
})

test_that("an S1 group short of 30 makes all of S1 descriptive, its groups' own bias included", {
  expect_equal(s1_described(data.frame(decision = "compare")), character())
  expect_equal(s1_described(data.frame(decision = "descriptive only")), MSI_MMR$levels)
  p <- subset_for(X, "S1")
  msi_h <- p$record_id[p$msi_mmr == "MSI-H/dMMR"]
  short <- p[p$msi_mmr == "MSS/pMMR" | p$record_id %in% msi_h[1:29], ]   # 29 of the 40 MSI-H/dMMR patients
  d1 <- d1_for(short, MSI_MMR)
  expect_equal(d1$decision, "descriptive only")
  s1 <- run_passes(short, MSI_MMR, resamples = 5, described = s1_described(d1))
  expect_equal(unique(s1$bias$label[s1$bias$group %in% MSI_MMR$levels]), "described, not labeled (D1)")
  expect_equal(unique(s1$bias$label[s1$bias$group == "MSI-H/dMMR vs MSS/pMMR"]), "not compared (D1)")
  # SA8 and SA9 (plan section 8): without `described`, only the comparison goes.
  sa <- run_passes(short, MSI_MMR, resamples = 5)
  expect_false(any(grepl("D1", sa$bias$label[sa$bias$group %in% MSI_MMR$levels])))
})

test_that("section 4b's fallback with no panel sizes: all of S1 is described, its comparison included, in every pass", {
  expect_equal(s1_all_described(), c(MSI_MMR$levels, "MSI-H/dMMR vs MSS/pMMR"))
  p <- subset_for(X, "S1")                                 # both groups have 30 or more: D1 alone would compare them
  expect_equal(d1_for(p, MSI_MMR)$decision, "compare")
  s1 <- run_passes(p, MSI_MMR, resamples = 5, described = s1_all_described(), reason = "section 4b")
  shown <- s1$bias$label[s1$bias$group != "All patients"]
  expect_equal(unique(shown), "described, not labeled (section 4b)")
  r <- run_adjusted(p, BUILT$covariates, PLAN, MSI_MMR, resamples = 3, described = s1_all_described(), reason = "section 4b")
  expect_equal(unique(r$bias$label), "described, not labeled (section 4b)")
  # Without the fallback, the same patients are labeled as usual.
  plain <- run_adjusted(p, BUILT$covariates, PLAN, MSI_MMR, resamples = 3)
  expect_false(any(grepl("described", plain$bias$label)))
})

test_that("pass 3a for S1: the knots come from S1's own patients, and the bootstrap gives one row per resample", {
  p <- subset_for(X, "S1")
  r <- run_adjusted(p, BUILT$covariates, PLAN, MSI_MMR, resamples = 5)
  expect_equal(nrow(r$bias), 1)
  frame <- model_frame(p, BUILT$covariates, PLAN, grouping = MSI_MMR)
  expect_equal(attr(frame, "knots"), age_knots(frame$age_dx))
  expect_equal(levels(frame$group), MSI_MMR$levels)
  b <- bootstrap_adjusted(frame, resamples = 3, grouping = MSI_MMR)
  expect_equal(nrow(b), 3)
  expect_equal(unique(b$group), "MSI-H/dMMR vs MSS/pMMR")
})

test_that("SA2 stratifies by center: no center HRs, and the genotype HRs move", {
  frame <- model_frame(BUILT$cohort, BUILT$covariates, PLAN)
  expect_match(paste(deparse(adjusted_formula("corrected", "stratified")), collapse = ""), "strata(center)", fixed = TRUE)
  fit <- adjusted_cox(frame, "corrected", center = "stratified")
  expect_false(any(grepl("center", names(stats::coef(fit)))))
  sa2 <- adjusted_estimates(frame, center = "stratified")
  main <- adjusted_estimates(frame)
  pick <- function(e) e$value[e$quantity == "log_hr" & e$pass == "3a corrected"]
  expect_false(isTRUE(all.equal(pick(sa2), pick(main))))
  expect_error(adjusted_formula("corrected", "dropped"), "unknown center")
})

test_that("S2's cohort is ready for the passes: entry from the regimen start, never after exit", {
  s2 <- BUILT$s2[BUILT$s2$in_analysis, ]
  expect_true(all(s2$entry_day >= 0 & s2$entry_day < s2$exit_day))
  joined <- merge(s2, BUILT$cohort[, c("record_id", "entry_day", "exit_day")], by = "record_id", suffixes = c("", "_dx"))
  expect_equal(joined$entry_day, pmax(joined$entry_day_dx - joined$start_day, 0))
  expect_equal(joined$exit_day, joined$exit_day_dx - joined$start_day)
  expect_silent(analysis_frame(BUILT$s2))
})

test_that("with_secondary stops if the two tables don't hold the same patients", {
  expect_error(with_secondary(BUILT$cohort, BUILT$secondary[-1, ]), "doesn't match")
})
