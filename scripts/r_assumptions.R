# The checks of the corrected estimates' assumptions (plan section 8): SA5, proportional hazards, and SA6,
# quasi-independence of entry and survival. Run after D4, on the R build of the analysis cohort.
#
# Run from the repository folder:
#   Rscript scripts/r_assumptions.R <work folder>
# It writes r_sa5.parquet (the Schoenfeld test, and the split HRs when they are added) and r_sa6.parquet
# (each group's Kendall's tau and its transformation-model median).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript scripts/r_assumptions.R <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/passes.R")
source("R/assumptions.R")

work <- check_not_cloud(normalizePath(args[1], winslash = "/", mustWork = TRUE))
if (!file.exists(file.path(work, "d4_audit.csv"))) stop("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
cohort <- DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", sql_text(file.path(work, "r_analysis_cohort.parquet"))))

ph <- ph_test(cohort)
rejected <- ph_rejected(ph)
cat("SA5, proportional hazards (Schoenfeld test on the pass-2 Cox model):\n")
print(transform(ph, chisq = round(chisq, 3), p = signif(p, 3)), row.names = FALSE)
if (rejected) {
  split <- split_hrs(cohort)
  cat("p < 0.01: HRs split at 12 months are added, and RMST differences become the main comparison summary.\n")
  print(transform(split, hr = round(hr, 3), lower = round(lower, 3), upper = round(upper, 3)), row.names = FALSE)
} else {
  split <- data.frame(contrast = character(), period = character(), hr = numeric(), lower = numeric(), upper = numeric())
  cat("p >= 0.01: proportional hazards not rejected; HRs and RMST differences are reported as planned.\n")
}

tau <- quasi_independence(cohort)
tr <- transformation_medians(cohort)
sa6 <- merge(tau, tr, by = "group", all.x = TRUE)
sa6 <- sa6[match(tau$group, sa6$group), ]
cat("\nSA6, quasi-independence (conditional Kendall's tau, method MB, 95% CI):\n")
print(transform(sa6[, c("group", "tau", "lower", "upper", "p", "flagged")], tau = round(tau, 3), lower = round(lower, 3),
                upper = round(upper, 3), p = round(p, 3)), row.names = FALSE)
cat("\nMedians in months, transformation model beside the corrected KM:\n")
print(transform(tr, a = round(a, 3), median_transformation = round(median_transformation, 2), median_km = round(median_km, 2)),
      row.names = FALSE)

DBI::dbWriteTable(con, "ph", data.frame(ph, rejected = rejected), overwrite = TRUE)
DBI::dbWriteTable(con, "sa6", sa6, overwrite = TRUE)
write_parquet(con, "SELECT * FROM ph", file.path(work, "r_sa5.parquet"))
write_parquet(con, "SELECT * FROM sa6", file.path(work, "r_sa6.parquet"))
if (nrow(split)) {
  DBI::dbWriteTable(con, "split", split, overwrite = TRUE)
  write_parquet(con, "SELECT * FROM split", file.path(work, "r_sa5_split.parquet"))
}
DBI::dbDisconnect(con, shutdown = TRUE)
cat("\ntranSurv", as.character(utils::packageVersion("tranSurv")), "; survival", as.character(utils::packageVersion("survival")), "\n")
