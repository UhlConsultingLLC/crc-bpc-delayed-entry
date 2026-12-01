# The R half of design check D4 (plan section 5), run before any outcome is analyzed:
# the R build of the analysis cohort (and its covariates), and the genieBPC build. All are saved for
# `python -m crcbpc.design`, which compares them with the Python build.
#
# Run from the repository folder (so renv picks the project's packages):
#   Rscript scripts/r_build.R <clinical folder> <genomic folder> <work folder>
# The work folder receives row-level files: it must be local, not cloud-synced.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript scripts/r_build.R <clinical folder> <genomic folder> <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/geniebpc.R")

clinical <- args[1]
genomic <- args[2]
work <- check_not_cloud(normalizePath(args[3], winslash = "/", mustWork = FALSE))
dir.create(work, recursive = TRUE, showWarnings = FALSE)

con <- load_raw(clinical, genomic)
d2 <- build_analysis_cohort(con)
write_parquet(con, "SELECT * FROM analysis_cohort ORDER BY record_id", file.path(work, "r_analysis_cohort.parquet"))
n <- DBI::dbGetQuery(con, "SELECT count(*) AS n, count(*) FILTER (WHERE in_analysis) AS in_analysis FROM analysis_cohort")
cat(sprintf("R build: D2 counted %d early deaths, so entry is the report + %d days; %d eligible, %d in the analysis\n",
            d2$early_deaths, d2$entry_shift_days, n$n, n$in_analysis))
# The covariates the adjusted models (pass 3a) read, from the same SQL as the Python build.
invisible(run_sql(con, "04_covariates.sql"))
write_parquet(con, "SELECT record_id, age_dx, sex, center, location, year_band FROM covariates ORDER BY record_id",
              file.path(work, "r_covariates.parquet"))
# Who each secondary and sensitivity analysis keeps (R/secondary.R reads these).
build_secondary(con)
write_parquet(con, "SELECT * FROM secondary ORDER BY record_id", file.path(work, "r_secondary.parquet"))
write_parquet(con, "SELECT * FROM s2_cohort ORDER BY record_id", file.path(work, "r_s2_cohort.parquet"))

# genieBPC's warnings are kept and summed up, not hidden: each one is about a patient it couldn't resolve.
warned <- character()
picks <- withCallingHandlers(geniebpc_cohort(clinical), warning = function(w) {
  warned <<- c(warned, conditionMessage(w))
  invokeRestart("muffleWarning")
})
for (m in unique(warned)) cat(sprintf("genieBPC warned %d times: %s\n", sum(warned == m), gsub("\\s+", " ", m)))
DBI::dbWriteTable(con, "geniebpc_cohort", picks)
write_parquet(con, "SELECT * FROM geniebpc_cohort ORDER BY record_id", file.path(work, "geniebpc_cohort.parquet"))
cat(sprintf("genieBPC build: %d patients after the stage and histology steps; a report picked for %d, %d of them at random\n",
            nrow(picks), sum(!is.na(picks$cpt_genie_sample_id)), sum(picks$picked_at_random)))
DBI::dbDisconnect(con, shutdown = TRUE)
