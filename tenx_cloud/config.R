# Shared configuration for the 10x-cloud path (sourced by the numbered scripts).
# Expects `script_dir` (the folder holding the running script) to be defined by the caller.

project_dir <- dirname(script_dir)

# Input matrix from `cellranger aggr`; override with the SCRNA_DATA environment variable.
data_path <- Sys.getenv("SCRNA_DATA", file.path(project_dir, "data", "filtered_feature_bc_matrix.h5"))
results_root <- file.path(project_dir, "results_tenx_cloud")
run_marker <- file.path(results_root, ".current_run")

# Category order used for plots and tables (control first).
CONDITIONS <- c("ctrl", "treat")
ctrl_label <- CONDITIONS[1]
treat_label <- CONDITIONS[2]

# Barcode suffix added by `cellranger aggr` -> condition label.
# Verify against your own aggregation.csv: the suffix follows the library order in that file.
BARCODE_SUFFIX_TO_CONDITION <- c("1" = "ctrl", "2" = "treat")

# Create results_tenx_cloud/<YYYY-MM-DD>[_n] and point .current_run at it.
start_new_run <- function() {
  base <- format(Sys.Date(), "%Y-%m-%d")
  name <- base
  n <- 2
  while (dir.exists(file.path(results_root, name))) {
    name <- paste0(base, "_", n)
    n <- n + 1
  }
  run_dir <- file.path(results_root, name)
  dir.create(run_dir, recursive = TRUE)
  writeLines(name, run_marker)
  run_dir
}

# Run folder started by 01_load.R.
current_run_dir <- function() {
  if (!file.exists(run_marker)) stop("No results_tenx_cloud/.current_run found; run 01_load.R first.")
  file.path(results_root, readLines(run_marker, n = 1))
}
