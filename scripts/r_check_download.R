# The R half of the check after downloading. Run it after python -m crcbpc.check_download has passed: it confirms
# that R sees exactly the rows Python saw, both through the loader the R build uses and through the reader the
# genieBPC build uses, and that genieBPC knows every gene panel in the release. It looks at no result.
#
# Run from the repository folder:
#   Rscript scripts/r_check_download.R <clinical folder> <genomic folder> <work folder>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript scripts/r_check_download.R <clinical folder> <genomic folder> <work folder>")
source("R/paths.R")
source("R/cohort.R")
source("R/geniebpc.R")

clinical <- args[1]
genomic <- args[2]
work <- check_not_cloud(normalizePath(args[3], winslash = "/", mustWork = TRUE))
counts_file <- file.path(work, "check_download_counts.csv")
if (!file.exists(counts_file)) stop("no ", counts_file, ": run python -m crcbpc.check_download first")
expected <- utils::read.csv(counts_file)

con <- load_raw(clinical, genomic)
rows <- function(table) as.numeric(DBI::dbGetQuery(con, sprintf("SELECT count(*) AS n FROM %s", table))$n)
problems <- character()

# The loader the R build uses, against Python's.
for (i in seq_len(nrow(expected))) {
  if (rows(expected$table[i]) != expected$rows[i]) problems <- c(problems, sprintf("%s: R's loader and Python's disagree", expected$table[i]))
}
cat(sprintf("R's loader read the same rows as Python's in %d of %d tables\n", nrow(expected) - length(problems), nrow(expected)))

# The reader the genieBPC build uses, against the loader. A difference would mean the two read a quoted line differently.
same_table <- c(pt_char = "raw_patient", ca_dx_index = "raw_cancer", ca_dx_non_index = "raw_cancer_other",
                ca_drugs = "raw_regimen", prissmm_pathology = "raw_pathology", cpt = "raw_report")
tables <- geniebpc_tables(clinical)
n_before <- length(problems)
for (name in names(same_table)) {
  if (nrow(tables[[name]]) != rows(same_table[[name]])) problems <- c(problems, sprintf("%s: genieBPC's reader and the loader disagree", name))
}
cat(sprintf("genieBPC's reader read the same rows in %d of %d files\n", length(same_table) - (length(problems) - n_before), length(same_table)))

# genieBPC drops a tie between panels it doesn't know, so every panel should be on its list.
panels <- DBI::dbGetQuery(con, "SELECT DISTINCT panel FROM raw_panel_gene ORDER BY 1")$panel
known <- unlist(lapply(genieBPC::genie_panels, as.character), use.names = FALSE)   # a panel's ID, in whichever column
unknown <- setdiff(panels, known)
if (length(unknown)) cat("review: genieBPC doesn't list these panels, so D4's first check may list ties on them:", paste(unknown, collapse = ", "), "\n")
DBI::dbDisconnect(con, shutdown = TRUE)

if (length(problems)) {
  cat("STOP:", paste(problems, collapse = "; "), "\n")
  quit(save = "no", status = 1)
}
cat("RESULT: PASSED. R reads the files the same way.\n")
