# Where the shared, untracked data lives (priming_data/, item_data/,
# matched_stimuli/, OpenSubtitles dumps, ...).
#
# Set RESEARCH_DATA_DIR in a gitignored .Renviron at the project root (copy
# .Renviron.example) and restart R. The folder layout is described in the
# README at the top of that folder. Load this with source("paths.R") from the
# repo root or source("../paths.R") from data/.
#
# If RESEARCH_DATA_DIR is not set, data_path() falls back to <repo>/data.

.paths_file <- sys.frame(1)$ofile
.paths_repo <- normalizePath(
  if (is.null(.paths_file)) "." else dirname(.paths_file)
)

research_data_dir <- function() {
  d <- Sys.getenv("RESEARCH_DATA_DIR", unset = "")
  if (!nzchar(d)) return(NULL)
  if (!dir.exists(d)) {
    stop("RESEARCH_DATA_DIR is set to '", d, "' but that folder does not ",
         "exist. Is the external drive connected?", call. = FALSE)
  }
  d
}

data_path <- function(...) {
  d <- research_data_dir()
  if (is.null(d)) file.path(.paths_repo, "data", ...) else file.path(d, ...)
}

# Processed SPAML data (v1.0.2): spaml_output("item_data/en_item_data.csv").
spaml_output <- function(...) data_path("spaml", "data_processing", "output_data", ...)
