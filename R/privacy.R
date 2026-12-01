# Small-cell suppression for aggregate tables (see DATA_POLICY.md). Mirrors python/src/crcbpc/privacy.py.
MIN_CELL <- 11L

suppress_small_cells <- function(table, count_cols, dependent_cols = character(), min_cell = MIN_CELL, label = "<11") {
  out <- as.data.frame(table, stringsAsFactors = FALSE)
  small <- rep(FALSE, nrow(out))
  for (col in count_cols) {
    v <- suppressWarnings(as.numeric(out[[col]]))
    hit <- !is.na(v) & v >= 1 & v < min_cell
    small <- small | hit
    out[[col]] <- as.character(out[[col]])
    out[[col]][hit] <- label
  }
  for (col in dependent_cols) {
    out[[col]] <- as.character(out[[col]])
    out[[col]][small] <- ""
  }
  out
}
