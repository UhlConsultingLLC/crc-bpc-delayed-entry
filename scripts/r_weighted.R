# Pass 3b of the primary analysis in R (plan section 6): IPTW-standardized survival, weighted naive and
# weighted corrected; balance with cobalt; bootstrap intervals with the weights refitted in each
# resample; and the section 11 labels. Like the other passes, it stops unless D4 has run.
#
# Run from the repository folder, after scripts/r_build.R and python -m crcbpc.design:
#   Rscript scripts/r_weighted.R <work folder>
# It writes r_balance.parquet, r_weighted.parquet (medians, RMST and HRs with their intervals) and
# r_weighted_bias.parquet (the contrasts, labeled).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript scripts/r_weighted.R <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/passes.R")
source("R/bias.R")
source("R/adjusted.R")
source("R/weighted.R")
source("R/stability.R")

work <- check_not_cloud(normalizePath(args[1], winslash = "/", mustWork = TRUE))
for (f in c("d4_audit.csv", "d1.csv", "covariate_plan.json")) {
  if (!file.exists(file.path(work, f))) stop("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
}
d1 <- utils::read.csv(file.path(work, "d1.csv"))
plan <- jsonlite::read_json(file.path(work, "covariate_plan.json"))

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
read <- function(f) DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", sql_text(file.path(work, f))))
cohort <- read("r_analysis_cohort.parquet")
frame <- model_frame(cohort, read("r_covariates.parquet"), plan)
unstable <- unstable_groups(stability(cohort))   # plan section 6: t* comes from the primary analysis
w <- iptw(frame)
bal <- balance(w)
cat(sprintf("Weights: %d patients; after trimming, from %.3f to %.3f\n", nrow(frame), min(w$weights), max(w$weights)))
cat("Balance (largest absolute SMD across the pairs of groups):\n")
print(transform(bal, smd_before = round(smd_before, 3), smd_after = round(smd_after, 3)), row.names = FALSE)
cat(if (balanced(bal)) "Every term is below 0.1.\n" else
    "At least one term is at or above 0.1: 3a stays the main adjusted result, and 3b is labeled imperfectly balanced.\n")

est <- weighted_estimates(frame, w$weights)
started <- Sys.time()
# Warnings from the refitted models are kept and summed up, not hidden.
warned <- character()
boot <- withCallingHandlers(bootstrap_weighted(frame), warning = function(x) {
  warned <<- c(warned, conditionMessage(x))
  invokeRestart("muffleWarning")
})
cat(sprintf("bootstrap: %d resamples in %.0f seconds (seed %d)\n", BOOT_RESAMPLES,
            as.numeric(difftime(Sys.time(), started, units = "secs")), BOOT_SEED))
for (m in unique(warned)) cat(sprintf("  warned %d times: %s\n", sum(warned == m), gsub("\\s+", " ", m)))
tables <- weighted_tables(est, boot, d1, bal, unstable)
for (name in names(tables)) DBI::dbWriteTable(con, name, tables[[name]], overwrite = TRUE)
DBI::dbWriteTable(con, "bal", bal, overwrite = TRUE)
write_parquet(con, "SELECT * FROM bal", file.path(work, "r_balance.parquet"))
write_parquet(con, "SELECT * FROM curves UNION ALL BY NAME SELECT * FROM hrs", file.path(work, "r_weighted.parquet"))
write_parquet(con, "SELECT * FROM bias", file.path(work, "r_weighted_bias.parquet"))
DBI::dbDisconnect(con, shutdown = TRUE)

# A readable summary. Exact estimates: for checking, not for publishing.
r <- function(x) round(x, 3)
cat("\nWeighted medians and 3-year RMST, in months (95% percentile intervals, 1,000 resamples):\n")
print(transform(tables$curves[, c("pass", "quantity", "group", "value", "lower", "upper")],
                value = r(value), lower = r(lower), upper = r(upper)), row.names = FALSE)
cat("\nWeighted hazard ratios against wild type (95% CI from robust standard errors):\n")
print(transform(tables$hrs[, c("pass", "group", "value", "lower", "upper")], value = r(value), lower = r(lower), upper = r(upper)),
      row.names = FALSE)
cat("\nAdjusted bias within 3b:\n")
print(transform(tables$bias[, c("quantity", "group", "estimate", "lower", "upper", "label", "note")],
                estimate = r(estimate), lower = r(lower), upper = r(upper)), row.names = FALSE)
cat("\nWeightIt", as.character(utils::packageVersion("WeightIt")), "; cobalt", as.character(utils::packageVersion("cobalt")), "\n")
