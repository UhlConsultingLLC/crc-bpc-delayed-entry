# Pass 3a of the primary analysis in R (plan section 6): Cox models adjusted for the plan's covariates,
# naive and corrected, on the R build of the analysis cohort; the adjusted HR ratios, their bootstrap
# intervals and the section 11 labels. Like the other passes, it stops unless D4 has run.
#
# Run from the repository folder, after scripts/r_build.R and python -m crcbpc.design:
#   Rscript scripts/r_adjusted.R <work folder>
# It writes r_adjusted.parquet (the adjusted estimates and the labeled HR ratios).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript scripts/r_adjusted.R <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/passes.R")
source("R/bias.R")
source("R/adjusted.R")

work <- check_not_cloud(normalizePath(args[1], winslash = "/", mustWork = TRUE))
for (f in c("d4_audit.csv", "d1.csv", "covariate_plan.json")) {
  if (!file.exists(file.path(work, f))) stop("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
}
d1 <- utils::read.csv(file.path(work, "d1.csv"))
plan <- jsonlite::read_json(file.path(work, "covariate_plan.json"))
cat("Covariate plan:", plan$missing_data_rule, "; year bands:",
    paste(names(plan$year_bands), unlist(plan$year_bands), sep = " -> ", collapse = ", "), "\n")

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
read <- function(f) DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", sql_text(file.path(work, f))))
frame <- model_frame(read("r_analysis_cohort.parquet"), read("r_covariates.parquet"), plan)
cat(sprintf("Model: %d patients (%d left out for a missing covariate), %d deaths; age knots %s\n",
            nrow(frame), attr(frame, "left_out"), sum(frame$event), paste(attr(frame, "knots"), collapse = ", ")))
est <- adjusted_estimates(frame)
ratio <- adjusted_bias(est)
started <- Sys.time()
boot <- bootstrap_adjusted(frame)
cat(sprintf("bootstrap: %d resamples in %.0f seconds (seed %d)\n", BOOT_RESAMPLES,
            as.numeric(difftime(Sys.time(), started, units = "secs")), BOOT_SEED))
table <- bias_table(ratio, boot, d1)
DBI::dbWriteTable(con, "adjusted", est, overwrite = TRUE)
DBI::dbWriteTable(con, "adjusted_table", table, overwrite = TRUE)
write_parquet(con, "SELECT * FROM adjusted", file.path(work, "r_adjusted.parquet"))
write_parquet(con, "SELECT * FROM adjusted_table", file.path(work, "r_adjusted_bias.parquet"))
DBI::dbDisconnect(con, shutdown = TRUE)

# A readable summary. Exact estimates: for checking, not for publishing.
lhr <- est[est$quantity == "log_hr", ]
se <- est$value[est$quantity == "robust_se"]
cat("\nAdjusted hazard ratios against wild type (95% CI from robust standard errors):\n")
print(data.frame(pass = lhr$pass, contrast = lhr$group, hr = round(exp(lhr$value), 3),
                 lower = round(exp(lhr$value - 1.96 * se), 3), upper = round(exp(lhr$value + 1.96 * se), 3)),
      row.names = FALSE)
cat("\nAdjusted bias, HR(naive) / HR(corrected) (95% percentile intervals, 1,000 resamples):\n")
print(transform(table[, c("group", "estimate", "lower", "upper", "label")],
                estimate = round(estimate, 3), lower = round(lower, 3), upper = round(upper, 3)), row.names = FALSE)
