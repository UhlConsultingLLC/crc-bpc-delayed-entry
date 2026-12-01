# Folders: find the repository, and refuse cloud-synced locations for row-level files
# (see DATA_POLICY.md). Mirrors python/src/crcbpc/paths.py.
CLOUD_MARKERS <- c("onedrive", "dropbox", "google drive", "googledrive", "icloud", "box sync")

# The repository folder: the nearest folder, from `start` upward, that holds sql/00_raw_files.yml.
repo_root <- function(start = getwd()) {
  d <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, "sql", "00_raw_files.yml"))) return(d)
    up <- dirname(d)
    if (up == d) stop("no sql/00_raw_files.yml in ", start, " or any folder above it")
    d <- up
  }
}

# Return the folder, or stop if it looks cloud-synced. Every folder that receives row-level data is checked.
check_not_cloud <- function(p) {
  low <- tolower(gsub("\\\\", "/", p))
  hit <- CLOUD_MARKERS[vapply(CLOUD_MARKERS, grepl, logical(1), x = low, fixed = TRUE)]
  if (length(hit)) stop(p, " looks cloud-synced ('", hit[1], "'). Row-level data must stay on local disk only.")
  p
}
