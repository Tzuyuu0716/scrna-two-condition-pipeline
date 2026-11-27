# Step 1 (Seurat path): Load Cell Ranger output, assign condition labels, compute QC metrics.
# Entry point of this path: starts a new dated run folder (results_r/YYYY-MM-DD) and
# points results_r/.current_run at it.
#
# Doublet detection is not part of this path (the Python path runs Scrublet).
#
# QC thresholds are applied in 02_cluster.R, not here; this script keeps every cell so
# the raw checkpoint can be inspected.
#
# Condition labels come from the barcode suffix that `cellranger aggr` appends
# (see BARCODE_SUFFIX_TO_CONDITION in config.R).
#
# Input:  data/filtered_feature_bc_matrix.h5
# Output: results_r/<run>/qc_before_filter.png
#         results_r/<run>/seurat_raw.rds

library(Seurat)
library(ggplot2)
library(patchwork)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- start_new_run()
cat("Starting new run:", results_dir, "\n")

# --- Load ---
counts <- Read10X_h5(data_path)
seu <- CreateSeuratObject(counts = counts, project = "scrna")

# --- Assign condition labels from the barcode suffix ---
suffix <- sub(".*-", "", colnames(seu))
if (!all(suffix %in% names(BARCODE_SUFFIX_TO_CONDITION))) {
  stop("Found barcode suffixes with no entry in BARCODE_SUFFIX_TO_CONDITION (config.R)")
}
seu$condition <- factor(unname(BARCODE_SUFFIX_TO_CONDITION[suffix]), levels = CONDITIONS)
cat("\n=== Condition counts ===\n")
print(table(seu$condition))

# --- QC metrics ---
# mouse mitochondrial genes are prefixed 'mt-' (lowercase); human would be 'MT-'
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")
# ribosomal % is used by 02_cluster.R's ScaleData regression
seu[["percent.ribo"]] <- PercentageFeatureSet(seu, pattern = "^Rp[sl]")

cat("\n=== QC summary before filtering ===\n")
print(summary(seu@meta.data[, c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo")]))

# --- QC plot (before filtering), control left / treat right (factor level order) ---
p <- VlnPlot(seu, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo"),
             group.by = "condition", ncol = 4, pt.size = 0) & white_theme()
ggsave(file.path(results_dir, "qc_before_filter.png"), p, width = 14, height = 4, dpi = 150, bg = "transparent")
cat("Saved", file.path(results_dir, "qc_before_filter.png"), "\n")

saveRDS(seu, file.path(results_dir, "seurat_raw.rds"))
cat("Saved seurat_raw.rds,", ncol(seu), "cells x", nrow(seu), "genes\n")
