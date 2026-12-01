source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "cohort.R"))

ROOT <- repo_root()
FIXTURE <- file.path(ROOT, "fixtures", "synthetic_v1")

test_that("the R build loads every file with the shared column types", {
  con <- load_raw(FIXTURE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  types <- DBI::dbGetQuery(con, "SELECT column_name, column_type FROM (DESCRIBE raw_patient)")
  expect_equal(types$column_type[types$column_name == "redacted"], "VARCHAR")   # not guessed as BOOLEAN
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) AS n FROM raw_patient")$n, 1500)
  expect_true("raw_truth" %in% DBI::dbListTables(con))                          # optional, and present here
  genes <- sum(vapply(Sys.glob(file.path(FIXTURE, "data_gene_panel_*.txt")), function(p) length(read_panel_file(p)$genes), 1L))
  expect_equal(DBI::dbGetQuery(con, "SELECT count(*) AS n FROM raw_panel_gene")$n, genes)
})

test_that("the R build of the made-up data matches the Python build's counts", {
  con <- load_raw(FIXTURE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  d2 <- build_analysis_cohort(con)
  expect_equal(d2, list(early_deaths = 292L, entry_shift_days = 0L))
  n <- DBI::dbGetQuery(con, "SELECT genotype, count(*) AS n FROM analysis_cohort WHERE in_analysis GROUP BY 1 ORDER BY 1")
  expect_equal(stats::setNames(n$n, n$genotype), c("BRAF V600E" = 38, "RAS-mutant" = 324, "Wild type" = 296))
})

test_that("named parameters are bound by position, and a missing one stops the run", {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  dir.create(file.path(tempdir(), "sql"), showWarnings = FALSE)
  file.copy(file.path(ROOT, "sql", "00_raw_files.yml"), file.path(tempdir(), "sql"), overwrite = TRUE)
  writeLines("SELECT $shift + $shift_more AS a, $shift AS b", file.path(tempdir(), "sql", "t.sql"))
  got <- run_sql(con, "t.sql", list(shift = 730L, shift_more = 1L), root = tempdir(), query = TRUE)
  expect_equal(c(got$a, got$b), c(731, 730))        # $shift doesn't swallow the start of $shift_more
  expect_error(run_sql(con, "t.sql", list(shift = 730L), root = tempdir(), query = TRUE), "shift_more")
})

test_that("the R loader writes the same SQL as the Python loader", {
  sql <- read_table_sql("raw_x", file.path(FIXTURE, "truth.csv"), list(record_id = "VARCHAR", true_death_day = "INTEGER"))
  expect_match(sql, "CREATE OR REPLACE TABLE raw_x AS\nSELECT * FROM read_csv('", fixed = TRUE)
  expect_match(sql, "', header = true, delim = ',',\n                       nullstr = ['', 'NA'], sample_size = -1,\n                       types = {'record_id': 'VARCHAR', 'true_death_day': 'INTEGER'})", fixed = TRUE)
  expect_equal(sql_text("it's"), "'it''s'")
})

test_that("a cloud-synced folder is refused", {
  expect_error(check_not_cloud("C:/Users/x/OneDrive/Documents/work"), "cloud-synced")
  expect_equal(check_not_cloud("C:/Users/x/Portfolio_Data/work"), "C:/Users/x/Portfolio_Data/work")
})

test_that("D2 moves entry only below 11 early deaths", {
  for (k in c(10L, 11L)) {
    con <- load_raw(FIXTURE)
    run_sql(con, "02_cohort_rules.sql")
    early <- DBI::dbGetQuery(con, "
      SELECT c.record_id FROM cohort AS c
      JOIN first_report AS f ON f.record_id = c.record_id
      JOIN follow_up AS u ON u.record_id = c.record_id
      WHERE c.excluded_at IS NULL AND u.event = 1 AND u.exit_day - f.dx_cpt_rep_days < 730
      ORDER BY 1")$record_id
    duckdb::duckdb_register(con, "drop_ids", data.frame(record_id = early[-seq_len(k)]))
    DBI::dbExecute(con, "DELETE FROM raw_patient WHERE record_id IN (SELECT record_id FROM drop_ids)")
    d2 <- build_analysis_cohort(con)            # runs the cohort rules again, on the patients left
    expect_equal(d2$early_deaths, k)
    expect_equal(d2$entry_shift_days, if (k < 11) 730L else 0L)
    DBI::dbDisconnect(con, shutdown = TRUE)
  }
})
