# Shared configuration for the Seurat path (sourced by the numbered scripts).
# Expects `script_dir` (the folder holding the running script) to be defined by the caller.

library(ggplot2)

project_dir <- dirname(script_dir)

# Input matrix from `cellranger aggr`; override with the SCRNA_DATA environment variable.
data_path <- Sys.getenv("SCRNA_DATA", file.path(project_dir, "data", "filtered_feature_bc_matrix.h5"))
results_root <- file.path(project_dir, "results_r")
run_marker <- file.path(results_root, ".current_run")

# Category order used for plots and tables (control first).
CONDITIONS <- c("ctrl", "treat")
ctrl_label <- CONDITIONS[1]
treat_label <- CONDITIONS[2]

# Barcode suffix added by `cellranger aggr` -> condition label.
# Verify against your own aggregation.csv: the suffix follows the library order in that file.
BARCODE_SUFFIX_TO_CONDITION <- c("1" = "ctrl", "2" = "treat")

# Create results_r/<YYYY-MM-DD>[_n] and point results_r/.current_run at it.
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

# Run folder started by 01_qc.R.
current_run_dir <- function() {
  if (!file.exists(run_marker)) stop("No results_r/.current_run found; run 01_qc.R first.")
  file.path(results_root, readLines(run_marker, n = 1))
}

# White background, black axis lines and panel border; transparent backgrounds so
# legend keys do not draw opaque boxes.
white_theme <- function() {
  theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background = element_rect(fill = "transparent", color = NA),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      strip.background = element_rect(fill = "transparent", color = "black"),
      strip.text = element_text(color = "black"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black")
    )
}
