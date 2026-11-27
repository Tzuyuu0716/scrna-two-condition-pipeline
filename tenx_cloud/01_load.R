# Step 1 (10x-cloud path): Load Cell Ranger output and assign condition labels.
# No QC filtering: this path mirrors 10x Genomics Cloud Analysis's multi-sample
# "Combine Samples" workflow, which operates on already Cell-Ranger-filtered data
# rather than running a separate QC pass (see tenx_native/01_load.py).
#
# Reference: https://www.10xgenomics.com/support/software/cloud-analysis/latest/tutorials/CA-normalization-batch-correction
#
# Input:  data/filtered_feature_bc_matrix.h5
# Output: results_tenx_cloud/<run>/seurat_raw.rds

library(Seurat)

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

cat("\n=== Loaded (no QC filtering applied, by design) ===\n")
cat(ncol(seu), "cells x", nrow(seu), "genes\n")

saveRDS(seu, file.path(results_dir, "seurat_raw.rds"))
cat("Saved seurat_raw.rds\n")
