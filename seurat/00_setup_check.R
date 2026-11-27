# Smoke test for the Seurat path: confirms the r-seurat conda env can load Seurat and
# read the input matrix.
#
# Run: conda run -n r-seurat Rscript seurat/00_setup_check.R

library(Seurat)

cat("Seurat version:", as.character(packageVersion("Seurat")), "\n")
cat("R version:", R.version.string, "\n")

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))
cat("Reading:", data_path, "\n")

counts <- Read10X_h5(data_path)
cat("Matrix dims (genes x cells):", paste(dim(counts), collapse = " x "), "\n")
cat("OK\n")
