# The genieBPC build, for D4's first check (plan sections 4 and 5).
#
# genieBPC (CRAN, version 2.2.0 here) builds cohorts from the BPC files with its own code, so it can
# catch mistakes in ours. It can apply the first three steps of the flow diagram: a BPC Project cancer
# (create_analytic_cohort's index_ca_seq = 1), stage IV, and the histology rule. Its
# select_unique_ngs() then picks one NGS report per patient: the earliest, then the largest panel,
# then at random. crcbpc.design.compare_geniebpc() compares the result with the SQL build.
#
# genieBPC reads data only through pull_data_synapse(), which downloads it. To run it on files already
# on disk (the downloaded release, or the made-up fixture), read them the way that function does.
#
#   source("R/geniebpc.R")
#   picks <- geniebpc_cohort("fixtures/synthetic_v1")

# Each table genieBPC's functions read, and its file in the release.
GENIEBPC_FILES <- c(
  pt_char           = "patient_level_dataset.csv",
  ca_dx_index       = "cancer_level_dataset_index.csv",
  ca_dx_non_index   = "cancer_level_dataset_non_index.csv",
  ca_drugs          = "regimen_cancer_level_dataset.csv",
  prissmm_pathology = "pathology_report_level_dataset.csv",
  cpt               = "cancer_panel_test_level_dataset.csv"
)
# create_analytic_cohort() also expects the imaging and oncologist-note tables. The plan uses neither,
# and they don't change which patients or reports are picked, so they are passed in empty.
EMPTY_TABLES <- c("prissmm_imaging", "prissmm_md")
# The plan's histology rule: not squamous cell, small cell carcinoma or sarcoma.
EXCLUDED_HISTOLOGY <- c("Squamous cell", "Small cell carcinoma", "Sarcoma")

# A file read exactly as pull_data_synapse() reads it: utils::read.csv, with blanks and "NA" missing.
read_like_geniebpc <- function(path) {
  if (!file.exists(path)) stop("no file ", path)
  utils::read.csv(path, na.strings = c("", "NA"))
}

# The histology labels the plan keeps, spelled as they are in the file. trimws: the synopsis shows
# "Squamous cell " with a trailing space, and the SQL build trims it too.
kept_histology <- function(labels) {
  labels <- unique(stats::na.omit(labels))
  labels[!trimws(labels) %in% EXCLUDED_HISTOLOGY]
}

# The tables, named as pull_data_synapse() names them.
geniebpc_tables <- function(clinical_dir) {
  tables <- lapply(GENIEBPC_FILES, function(f) read_like_geniebpc(file.path(clinical_dir, f)))
  for (name in EMPTY_TABLES) tables[[name]] <- data.frame(cohort = character(), record_id = character())
  tables
}

# One row per patient genieBPC keeps after its stage and histology filters: the cancer it used
# (ca_seq), the report select_unique_ngs() picked (NA if none) and whether it picked at random.
# `seed` makes a random pick repeatable.
geniebpc_cohort <- function(clinical_dir, seed = 20261108L) {
  tables <- geniebpc_tables(clinical_dir)
  cohort <- genieBPC::create_analytic_cohort(tables, index_ca_seq = 1, stage_dx = "Stage IV",
                                             histology = kept_histology(tables$ca_dx_index$ca_hist_adeno_squamous))
  set.seed(seed)
  picks <- suppressMessages(genieBPC::select_unique_ngs(cohort$cohort_ngs, min_max_time = "min"))
  random <- attr(picks, "random_samples")
  kept <- unique(cohort$cohort_ca_dx[, c("record_id", "ca_seq")])
  out <- merge(kept, unique(picks[, c("record_id", "cpt_genie_sample_id")]), by = "record_id", all.x = TRUE)
  out$picked_at_random <- out$record_id %in% random
  out$ca_seq <- as.integer(out$ca_seq)
  out[order(out$record_id), c("record_id", "ca_seq", "cpt_genie_sample_id", "picked_at_random")]
}
