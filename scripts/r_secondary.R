# The secondary analyses (plan section 7: S1 and S2) and the sensitivity analyses that rerun the passes
# (section 8: SA1-SA4 and SA7-SA9), on the R build. Run after D4, like the primary passes.
#
# Run from the repository folder:
#   Rscript scripts/r_secondary.R <work folder>
# It writes r_secondary_estimates.parquet (every estimate, by analysis), r_secondary_bias.parquet
# (every naive-minus-corrected contrast, with its interval and label) and r_secondary_rmst.parquet
# (every RMST and RMST difference of passes 1 and 2, with its interval). Each analysis has its own
# 1,000-resample bootstrap, so it takes a few minutes.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript scripts/r_secondary.R <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/passes.R")
source("R/bias.R")
source("R/adjusted.R")
source("R/secondary.R")

work <- check_not_cloud(normalizePath(args[1], winslash = "/", mustWork = TRUE))
for (f in c("d4_audit.csv", "d1_secondary.csv", "covariate_plan.json", "s1_plan.json")) {
  if (!file.exists(file.path(work, f))) stop("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
}
d1_secondary <- utils::read.csv(file.path(work, "d1_secondary.csv"))
plan <- jsonlite::read_json(file.path(work, "covariate_plan.json"))
# Plan section 4b: with more than 30% Unknown and no panel sizes, S1 is descriptive only and SA8 and SA9
# are not run. (With panel sizes, S1 would compare TMB, which isn't written: the design gate stops first.)
s1_plan <- jsonlite::read_json(file.path(work, "s1_plan.json"))
if (identical(s1_plan$s1, "TMB")) stop("plan section 4b: S1 would compare TMB, and that code isn't written")
s1_descriptive <- identical(s1_plan$s1, "descriptive only")

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
read <- function(f) DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", sql_text(file.path(work, f))))
cohort <- read("r_analysis_cohort.parquet")
covariates <- read("r_covariates.parquet")
x <- with_secondary(cohort, read("r_secondary.parquet"))
s2 <- read("r_s2_cohort.parquet")

started <- Sys.time()
results <- list()
warned <- list()
# Run one analysis, keeping its warnings (a model fitted to a small resample can warn) to list below.
keep <- function(a, expr) {
  w <- character()
  results[[a]] <<- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  })
  if (length(w)) warned[[a]] <<- w
}
for (a in if (s1_descriptive) "S1" else c("S1", "SA8", "SA9")) {   # MSI/MMR groups: passes 1, 2 and 3a
  p <- subset_for(x, a)
  g <- SUBSETS[[a]]$grouping
  d1 <- check_d1(a, p, g, d1_secondary)
  if (a == "S1" && s1_descriptive) {                     # section 4b: groups and comparison, every pass
    keep(a, run_passes(p, g, described = s1_all_described(g), reason = "section 4b"))
    keep(paste(a, "3a"), run_adjusted(p, covariates, plan, g, described = s1_all_described(g), reason = "section 4b"))
  } else {
    described <- if (a == "S1") s1_described(d1, g) else character()   # S1 only: plan sections 5 and 8
    keep(a, run_passes(p, g, described = described))
    keep(paste(a, "3a"), run_adjusted(p, covariates, plan, g))
  }
}
if (s1_descriptive) cat("S1 is descriptive only, and SA8 and SA9 are not run (plan section 4b)\n")
check_d1("S2", s2, GENOTYPE, d1_secondary)               # from the start of first-line treatment
keep("S2", run_passes(s2, GENOTYPE))
for (a in c("SA1", "SA3", "SA4", "SA7")) {               # other patients: passes 1 and 2
  p <- subset_for(x, a)
  check_d1(a, p, GENOTYPE, d1_secondary)
  keep(a, run_passes(p, GENOTYPE))
}
keep("SA2", run_adjusted(cohort, covariates, plan, GENOTYPE, center = "stratified"))
cat(sprintf("%d analyses, each with %d bootstrap resamples, in %.0f seconds (seed %d)\n", length(results),
            BOOT_RESAMPLES, as.numeric(difftime(Sys.time(), started, units = "secs")), BOOT_SEED))
for (a in names(warned)) for (m in unique(warned[[a]])) {
  cat(sprintf("%s warned %d times: %s\n", a, sum(warned[[a]] == m), gsub("\\s+", " ", m)))
}

tag <- function(part) do.call(rbind, lapply(names(results)[!vapply(results, function(r) is.null(r[[part]]), TRUE)],
                                             function(a) data.frame(analysis = a, results[[a]][[part]])))
estimates <- tag("estimates")
bias <- tag("bias")
rmst <- tag("rmst")   # passes 1 and 2 only: every RMST and RMST difference, with its bootstrap interval
DBI::dbWriteTable(con, "estimates", estimates, overwrite = TRUE)
DBI::dbWriteTable(con, "bias", bias, overwrite = TRUE)
DBI::dbWriteTable(con, "rmst", rmst, overwrite = TRUE)
write_parquet(con, "SELECT * FROM estimates", file.path(work, "r_secondary_estimates.parquet"))
write_parquet(con, "SELECT * FROM bias", file.path(work, "r_secondary_bias.parquet"))
write_parquet(con, "SELECT * FROM rmst", file.path(work, "r_secondary_rmst.parquet"))
DBI::dbDisconnect(con, shutdown = TRUE)

# A readable summary. Exact estimates: for checking, not for publishing.
cat("\nCorrected hazard ratios (95% CI from robust standard errors):\n")
hrs <- do.call(rbind, lapply(names(results), function(a) data.frame(analysis = a, corrected_hrs(results[[a]]$estimates))))
print(transform(hrs, hr = round(hr, 2), lower = round(lower, 2), upper = round(upper, 2)), row.names = FALSE)
cat("\nNaive minus corrected (95% percentile intervals, 1,000 resamples), with the section 11 labels:\n")
shown <- bias[bias$group != ALL_PATIENTS, c("analysis", "quantity", "group", "estimate", "lower", "upper", "label")]
print(transform(shown, estimate = round(estimate, 2), lower = round(lower, 2), upper = round(upper, 2)), row.names = FALSE)
cat("\nsurvival", as.character(utils::packageVersion("survival")), "\n")
