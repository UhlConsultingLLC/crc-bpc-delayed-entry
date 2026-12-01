source(file.path("..", "..", "paths.R"))
source(file.path("..", "..", "geniebpc.R"))

FIXTURE <- file.path(repo_root(), "fixtures", "synthetic_v1")

test_that("the histology filter drops a label with a trailing space, and keeps the file's spelling of the rest", {
  labels <- c("Adenocarcinoma", "Squamous cell ", "Sarcoma", NA, "Carcinoma ", "Adenocarcinoma")
  expect_equal(kept_histology(labels), c("Adenocarcinoma", "Carcinoma "))
})

# Hand-made release files in a temporary folder. Every patient has one cancer (ca_seq 0) and is
# stage IV adenocarcinoma unless given. A report is (sample number, day, panel); NA = time withheld.
hand_made_release <- function() {
  dir <- file.path(tempdir(), "geniebpc_hand_made")
  dir.create(dir, showWarnings = FALSE)
  cancers <- data.frame(
    record_id = c("clean", "withheld", "tie_unknown_panel", "tie_known_panels", "tie_same_panel", "stage_ii", "squamous",
                  "blank_histology"),
    stage_dx = c("Stage IV", "Stage IV", "Stage IV", "Stage IV", "Stage IV", "Stage II", "Stage IV", "Stage IV"),
    ca_hist_adeno_squamous = c(rep("Adenocarcinoma", 6), "Squamous cell", NA))
  reports <- data.frame(
    record_id = c("clean", "clean", "withheld", "withheld", "tie_unknown_panel", "tie_unknown_panel",
                  "tie_known_panels", "tie_known_panels", "tie_same_panel", "tie_same_panel", "stage_ii", "squamous", "blank_histology"),
    n = c(1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 1),
    dx_cpt_rep_days = c(50, 400, NA, 400, 50, 50, 50, 50, 50, 50, 50, 50, 50),
    cpt_seq_assay_id = c("MSK-IMPACT341", "MSK-IMPACT341", "MSK-IMPACT341", "MSK-IMPACT341",
                         "MADE-UP-1", "MADE-UP-2", "MSK-IMPACT341", "MSK-IMPACT468", "MSK-IMPACT341", "MSK-IMPACT341",
                         "MSK-IMPACT341", "MSK-IMPACT341", "MSK-IMPACT341"))
  ids <- cancers$record_id
  write <- function(d, f) utils::write.csv(cbind(cohort = "CRC", d), file.path(dir, f), row.names = FALSE, na = "")
  write(data.frame(record_id = ids, institution = "MSK"), GENIEBPC_FILES[["pt_char"]])
  write(data.frame(record_id = ids, institution = "MSK", ca_seq = 0, cancers[, -1]), GENIEBPC_FILES[["ca_dx_index"]])
  write(data.frame(record_id = "clean", institution = "MSK", ca_seq = 1), GENIEBPC_FILES[["ca_dx_non_index"]])
  # genieBPC stops if no patient in the cohort has a regimen, so one does.
  write(data.frame(record_id = "clean", institution = "MSK", ca_seq = 0, regimen_number = 1,
                   regimen_drugs = "Capecitabine"), GENIEBPC_FILES[["ca_drugs"]])
  write(data.frame(record_id = ids, institution = "MSK"), GENIEBPC_FILES[["prissmm_pathology"]])
  write(data.frame(record_id = reports$record_id, institution = "MSK", ca_seq = 0,
                   cpt_genie_sample_id = paste0(reports$record_id, "-T0", reports$n),
                   dx_cpt_rep_days = reports$dx_cpt_rep_days, cpt_seq_assay_id = reports$cpt_seq_assay_id,
                   cpt_oncotree_code = "COAD", sample_type = "Primary tumor"), GENIEBPC_FILES[["cpt"]])
  dir
}

test_that("genieBPC 2.2.0 picks reports the way this project expects", {
  got <- suppressWarnings(geniebpc_cohort(hand_made_release()))
  picks <- stats::setNames(got$cpt_genie_sample_id, got$record_id)
  # The stage II and squamous patients are left out by its filters, and so is a blank histology, which
  # our SQL keeps. (A blank read as "" instead of missing would stop genieBPC with an error.)
  expect_setequal(names(picks), c("clean", "withheld", "tie_unknown_panel", "tie_known_panels", "tie_same_panel"))
  expect_equal(picks[["clean"]], "clean-T01")                          # the earliest report
  expect_equal(picks[["tie_known_panels"]], "tie_known_panels-T02")    # same day: the bigger panel (470 genes)
  # Two quiet losses. A withheld report time makes min() blank, so no report is kept; and a tie
  # between panels genieBPC has no size for leaves nothing to choose from.
  expect_true(is.na(picks[["withheld"]]))
  expect_true(is.na(picks[["tie_unknown_panel"]]))
  # Same day, same panel: genieBPC picks at random, and says which patients it did that for.
  expect_equal(got$record_id[got$picked_at_random], "tie_same_panel")
  expect_match(picks[["tie_same_panel"]], "^tie_same_panel-T0[12]$")
})

test_that("a tie genieBPC can't size is the one that warns; the withheld time is silent", {
  dir <- hand_made_release()
  expect_warning(geniebpc_cohort(dir), "no non-missing arguments to max")
  warned <- character()
  withCallingHandlers(geniebpc_cohort(dir), warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(warned, 1)
})

test_that("on the made-up data genieBPC keeps 755 patients and picks a report for 734", {
  got <- suppressWarnings(geniebpc_cohort(FIXTURE))
  expect_equal(nrow(got), 755)
  expect_equal(sum(!is.na(got$cpt_genie_sample_id)), 734)
  expect_equal(anyDuplicated(got$record_id), 0)
})
