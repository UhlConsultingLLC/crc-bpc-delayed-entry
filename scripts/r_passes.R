# Passes 1 and 2 of the primary analysis in R (plan section 6), on the R build of the analysis cohort:
# the estimates of each pass, the naive-minus-corrected contrasts, their bootstrap intervals, and the
# section 11 labels. The plan runs D4 before any outcome is analyzed, so this stops unless D4 has run
# (`python -m crcbpc.design` writes d4_audit.csv and d1.csv to the work folder).
#
# Run from the repository folder:
#   Rscript scripts/r_passes.R <work folder>
# It writes r_passes.parquet (every estimate, for the reconciliation log: `python -m crcbpc.passes`),
# r_bias.parquet (the contrasts with intervals and labels), r_bootstrap.parquet (every resample),
# r_stability.parquet (each group's t*), r_conditional.parquet (the conditional contrasts, labeled),
# r_rmst.parquet (every RMST and RMST difference with its bootstrap interval) and r_curves.parquet
# (every step of every curve, for the published figure: python -m crcbpc.outputs).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript scripts/r_passes.R <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/passes.R")
source("R/bias.R")
source("R/stability.R")

work <- check_not_cloud(normalizePath(args[1], winslash = "/", mustWork = TRUE))
for (f in c("d4_audit.csv", "d1.csv")) {
  if (!file.exists(file.path(work, f))) stop("D4 hasn't run: run python -m crcbpc.design first (plan section 5)")
}
audit <- utils::read.csv(file.path(work, "d4_audit.csv"))
d1 <- utils::read.csv(file.path(work, "d1.csv"))
cat("D4:", paste(audit$check, audit$status, sep = ": ", collapse = "; "), "\n")

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
cohort <- DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", sql_text(file.path(work, "r_analysis_cohort.parquet"))))
est <- pass_estimates(cohort)
bias <- bias_estimates(est)
started <- Sys.time()
boot <- bootstrap_bias(cohort)
cat(sprintf("bootstrap: %d resamples in %.0f seconds (seed %d)\n", BOOT_RESAMPLES,
            as.numeric(difftime(Sys.time(), started, units = "secs")), BOOT_SEED))
described <- described_groups(d1)   # D1: a short BRAF V600E group is reported descriptively

# The stability rule (plan section 6): each group's t*, and the contrasts conditional on surviving to it.
# A group whose corrected risk set never reaches 20 has no t*: its own bias estimates are described.
stab <- stability(cohort)
table <- bias_table(bias, boot, d1, described = described, unstable = unstable_groups(stab))
cond <- conditional_estimates(cohort, stab)
cond_bias <- conditional_bias(cond)
cond_table <- conditional_table(cond_bias, bootstrap_conditional(cohort, stab), stab, described)
long <- rbind(est, bias, stability_rows(stab), cond, cond_bias)
rmst <- rmst_table(est, boot)   # every RMST and RMST difference, with its bootstrap interval
curves <- rbind(km_curves(cohort, "naive"), km_curves(cohort, "corrected"))
for (name in c("long", "table", "boot", "stab", "cond_table", "curves", "rmst")) DBI::dbWriteTable(con, name, get(name), overwrite = TRUE)
write_parquet(con, "SELECT * FROM rmst", file.path(work, "r_rmst.parquet"))
write_parquet(con, "SELECT * FROM long", file.path(work, "r_passes.parquet"))
write_parquet(con, "SELECT * FROM stab", file.path(work, "r_stability.parquet"))
write_parquet(con, "SELECT * FROM cond_table", file.path(work, "r_conditional.parquet"))
write_parquet(con, "SELECT * FROM \"table\"", file.path(work, "r_bias.parquet"))
write_parquet(con, "SELECT * FROM boot", file.path(work, "r_bootstrap.parquet"))
write_parquet(con, "SELECT * FROM curves", file.path(work, "r_curves.parquet"))
DBI::dbDisconnect(con, shutdown = TRUE)

# A readable summary. Exact estimates: for checking, not for publishing.
show <- function(q) {
  x <- est[est$quantity == q, c("pass", "group", "value")]
  w <- reshape(x, idvar = "group", timevar = "pass", direction = "wide")
  names(w) <- sub("^value\\.", "", names(w))
  w
}
cat("\nMedian and 3-year RMST, in months:\n")
m <- merge(show("median"), show("rmst_3y"), by = "group", suffixes = c(" median", " RMST"))
print(m[match(c(ALL_PATIENTS, GENOTYPE_LEVELS), m$group), ], row.names = FALSE, digits = 4)
cat("\nThe contrasts (95% percentile intervals, 1,000 resamples):\n")
print(transform(table[, c("quantity", "group", "estimate", "lower", "upper", "label")],
                estimate = round(estimate, 3), lower = round(lower, 3), upper = round(upper, 3)), row.names = FALSE)
cat("\n3-year RMST and RMST differences, in months (95% percentile intervals, 1,000 resamples):\n")
print(transform(rmst[, c("pass", "quantity", "group", "value", "lower", "upper")],
                value = round(value, 3), lower = round(lower, 3), upper = round(upper, 3)), row.names = FALSE)
cat("\nThe stability rule: t* is when the corrected risk set reaches", STABLE_RISK_SET, "patients\n")
print(stab, row.names = FALSE)
cat("\nContrasts conditional on surviving to t* (co-primary where a death comes at or before t*):\n")
print(transform(cond_table[, c("quantity", "group", "estimate", "lower", "upper", "label")],
                estimate = round(estimate, 3), lower = round(lower, 3), upper = round(upper, 3)), row.names = FALSE)
cat("\nsurvival", as.character(utils::packageVersion("survival")), "\n")
