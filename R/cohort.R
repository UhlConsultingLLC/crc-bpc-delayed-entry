# The R build of the analysis cohort (plan sections 4-6; design check D4).
#
# It reads the same files, with the same column types (sql/00_raw_files.yml), and runs the same SQL
# files as the Python build (crcbpc.db, crcbpc.cohort, crcbpc.design). D4's third check then compares
# the two builds patient by patient, so the R and Python survival passes are known to start from
# the same patients. Nothing here looks at an outcome result: it only builds the cohort.
#
#   source("R/paths.R"); source("R/cohort.R")
#   con <- load_raw("fixtures/synthetic_v1")
#   d2 <- build_analysis_cohort(con)        # cohort rules, then D2, then the analysis cohort
#   DBI::dbGetQuery(con, "SELECT count(*) FROM analysis_cohort")
TWO_YEARS <- 730L  # D2: days after the first NGS report
D2_LIMIT <- 11L    # D2: fewer early deaths than this, and entry moves to report + 730 days

# A string written as SQL text: wrapped in single quotes, with any quote inside doubled.
sql_text <- function(s) paste0("'", gsub("'", "''", s, fixed = TRUE), "'")

# The SQL that makes one raw table from one file (the same statement crcbpc.db.read_table_sql writes).
read_table_sql <- function(table, path, types) {
  delim <- if (grepl("\\.txt$", path)) "\t" else ","
  type_list <- paste(sql_text(names(types)), sql_text(unlist(types)), sep = ": ", collapse = ", ")
  sprintf("CREATE OR REPLACE TABLE %s AS\nSELECT * FROM read_csv(%s, header = true, delim = %s,\n                       nullstr = ['', 'NA'], sample_size = -1,\n                       types = {%s})",
          table, sql_text(normalizePath(path, winslash = "/")), sql_text(delim), type_list)
}

# A gene-panel file ("stable_id: X", "gene_list: A<tab>B<tab>C ...") as its name and genes.
read_panel_file <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  has_key <- grepl(":", lines, fixed = TRUE)
  key <- trimws(sub(":.*$", "", lines[has_key]))
  value <- sub("^[^:]*:", "", lines[has_key])
  fields <- stats::setNames(value, key)
  genes <- trimws(strsplit(fields[["gene_list"]], "\t", fixed = TRUE)[[1]])
  list(panel = trimws(fields[["stable_id"]]), genes = genes[genes != ""])
}

# One raw_ table per file, plus raw_panel_gene (one row per panel and gene), in a new in-memory
# DuckDB database. For the fixture both kinds of file sit in one folder.
load_raw <- function(clinical_dir, genomic_dir = clinical_dir, root = repo_root()) {
  spec <- yaml::read_yaml(file.path(root, "sql", "00_raw_files.yml"))
  folders <- list(clinical = clinical_dir, genomic = genomic_dir)
  # shared_home = FALSE: DuckDB's extension folder is a temporary one, not ~/.duckdb, because R's
  # home folder (~) can be inside OneDrive.
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  for (table in names(spec)) {
    s <- spec[[table]]
    path <- file.path(folders[[s$folder]], s$file)
    if (!file.exists(path)) {
      if (isTRUE(s$optional)) next
      stop(table, ": no file ", path)
    }
    DBI::dbExecute(con, read_table_sql(table, path, s$types))
  }
  panels <- sort(Sys.glob(file.path(genomic_dir, "data_gene_panel_*.txt")))
  if (!length(panels)) stop("no gene-panel files (data_gene_panel_*.txt) in ", genomic_dir)
  DBI::dbExecute(con, "CREATE OR REPLACE TABLE raw_panel_gene (panel VARCHAR, gene VARCHAR)")
  for (path in panels) {
    p <- read_panel_file(path)
    DBI::dbAppendTable(con, "raw_panel_gene", data.frame(panel = p$panel, gene = p$genes))
  }
  con
}

# Run one SQL file from sql/. `params` are named, like Python's; R's DuckDB binds only numbered
# parameters, so each $name becomes $1, $2, ... and is bound by position. The SQL itself is unchanged.
run_sql <- function(con, file, params = list(), root = repo_root(), query = FALSE) {
  sql <- paste(readLines(file.path(root, "sql", file), encoding = "UTF-8", warn = FALSE), collapse = "\n")
  for (i in seq_along(params)) {
    sql <- gsub(paste0("\\$", names(params)[i], "\\b"), paste0("$", i), sql, perl = TRUE)
  }
  left <- regmatches(sql, gregexpr("\\$[A-Za-z_]\\w*", sql))[[1]]
  if (length(left)) stop(file, ": no value given for ", paste(unique(left), collapse = ", "))
  bind <- if (length(params)) unname(params) else NULL
  if (query) DBI::dbGetQuery(con, sql, params = bind) else DBI::dbExecute(con, sql, params = bind)
}

# D2's count: eligible patients who died less than 730 days after their first NGS report
# (sql/d2_early_deaths.sql, the query the Python build runs). Exact; for checking.
early_deaths <- function(con, root = repo_root()) {
  as.integer(run_sql(con, "d2_early_deaths.sql", list(two_years = TWO_YEARS), root, query = TRUE)$early_deaths)
}

# The cohort rules, then D2, then the analysis cohort with D2's entry rule (plan section 5).
# Returns D2's count and the shift it chose.
build_analysis_cohort <- function(con, root = repo_root()) {
  run_sql(con, "02_cohort_rules.sql", root = root)
  n <- early_deaths(con, root)
  shift <- if (n < D2_LIMIT) TWO_YEARS else 0L
  run_sql(con, "05_analysis_cohort.sql", list(entry_shift_days = shift), root)
  list(early_deaths = n, entry_shift_days = shift)
}

# What the secondary analyses need, from the same SQL files as the Python build: MSI/MMR status
# (sql/03_msi_mmr.sql), then sql/06_secondary.sql. Run after build_analysis_cohort. Like crcbpc.msi,
# it stops if a result label isn't one the SQL knows: what it means must be read, never guessed.
build_secondary <- function(con, root = repo_root()) {
  run_sql(con, "03_msi_mmr.sql", root = root)
  unknown <- DBI::dbGetQuery(con, "SELECT DISTINCT test, label FROM msi_mmr_result WHERE reading IS NULL ORDER BY ALL")
  if (nrow(unknown)) {
    stop("result labels the SQL doesn't know; add them to msi_mmr_label: ", paste(unknown$test, unknown$label, collapse = "; "))
  }
  invisible(run_sql(con, "06_secondary.sql", root = root))
}

# Save a table, or a query's result, as a Parquet file: exact doubles, and the column types kept.
write_parquet <- function(con, what, path) {
  sql <- sprintf("COPY (%s) TO %s (FORMAT parquet)", what, sql_text(normalizePath(path, winslash = "/", mustWork = FALSE)))
  invisible(DBI::dbExecute(con, sql))
}
