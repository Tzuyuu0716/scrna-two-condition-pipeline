# Step 2 (Seurat path): QC filter, normalize, scale, PCA, CCA integration, cluster, t-SNE.
#
# Methodology:
#   - NormalizeData(method = "LogNormalize")
#   - ScaleData(vars.to.regress = c("nCount_RNA", "percent.ribo")): UMI coverage and
#     ribosomal content are regressed out; mitochondrial % is used only as a QC filter
#   - 3,000 variable genes, 20 PCs, clustering resolution 0.5, t-SNE with perplexity 30
#   - Batch alignment of the two conditions (separate 10x runs) with CCA: the RNA layer
#     is split by condition, normalized/HVG/scaled/PCA'd per condition, integrated with
#     IntegrateLayers(method = CCAIntegration) into an `integrated.cca` reduction, and
#     clustering and t-SNE are run on that aligned subspace. JoinLayers then re-merges
#     the layers so downstream per-gene lookups (FetchData, AddModuleScore) see a
#     single expression matrix.
#   - QC filter thresholds (MIN_GENES, MAX_GENES, MAX_PCT_MT) are generic starting
#     points to tune against qc_before_filter.png.
#
# RBC/erythroid contamination is removed before normalization/HVG/PCA/clustering, so
# those cells cannot shape the HVG selection, PCA axes, neighbor graph or cluster
# boundaries. A cell detecting >= 2 of a 12-gene erythroid marker panel (Hba-a1, Hba-a2,
# Hbb-bs, Hbb-bt, Alas2, Fech, Spta1, Slc4a1, Epb41, Epb42, Hbq1b, Bpgm) is dropped;
# the check uses raw counts since normalization has not happened yet.
#
# Input:  results_r/<run>/seurat_raw.rds
# Output: results_r/<run>/rbc_filter_summary.csv
#         results_r/<run>/tsne_clusters.png
#         results_r/<run>/seurat_clustered.rds

library(Seurat)
library(ggplot2)
library(patchwork)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- current_run_dir()

seu <- readRDS(file.path(results_dir, "seurat_raw.rds"))

# --- QC filtering ---
MIN_GENES <- 200
MAX_GENES <- 6000
MAX_PCT_MT <- 15
n_before <- ncol(seu)
seu <- subset(seu, subset = nFeature_RNA > MIN_GENES & nFeature_RNA < MAX_GENES & percent.mt < MAX_PCT_MT)
cat("QC filter:", n_before, "->", ncol(seu), "cells\n")

# --- RBC/erythroid contamination removal (see header) ---
RBC_MARKERS <- c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt", "Alas2", "Fech",
                  "Spta1", "Slc4a1", "Epb41", "Epb42", "Hbq1b", "Bpgm")
rbc_avail <- intersect(RBC_MARKERS, rownames(seu))
rbc_counts <- GetAssayData(seu, assay = "RNA", layer = "counts")[rbc_avail, , drop = FALSE]
n_rbc_detected <- Matrix::colSums(rbc_counts > 0)
is_rbc_contaminated <- n_rbc_detected >= 2
rbc_summary <- data.frame(
  n_before = ncol(seu),
  n_rbc_contaminated_removed = sum(is_rbc_contaminated),
  pct_removed = 100 * sum(is_rbc_contaminated) / ncol(seu),
  n_after = ncol(seu) - sum(is_rbc_contaminated)
)
cat("\n=== RBC/erythroid contamination (>=2 of", length(rbc_avail), "marker genes detected, raw counts) ===\n")
print(rbc_summary, row.names = FALSE)
write.csv(rbc_summary, file.path(results_dir, "rbc_filter_summary.csv"), row.names = FALSE)
seu <- seu[, !is_rbc_contaminated]

# --- Split by condition so normalization/scaling/PCA run per condition,
# a prerequisite for CCA integration ---
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$condition)

# --- Normalize ---
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)

# --- Variable genes ---
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 3000)

# --- Scale, regressing out UMI coverage + % ribosomal ---
seu <- ScaleData(seu, vars.to.regress = c("nCount_RNA", "percent.ribo"))

# --- PCA (per condition, pre-integration) ---
seu <- RunPCA(seu, npcs = 20)

# --- CCA integration across conditions ---
seu <- IntegrateLayers(object = seu, method = CCAIntegration, orig.reduction = "pca",
                        new.reduction = "integrated.cca")
seu <- JoinLayers(seu)

# --- Graph-based clustering on the CCA-integrated subspace ---
seu <- FindNeighbors(seu, reduction = "integrated.cca", dims = 1:20)
seu <- FindClusters(seu, resolution = 0.5)

# --- t-SNE on the CCA-integrated subspace ---
seu <- RunTSNE(seu, reduction = "integrated.cca", dims = 1:20, perplexity = 30)

p1 <- DimPlot(seu[, seu$condition == ctrl_label], reduction = "tsne", label = TRUE) +
  ggtitle(paste(ctrl_label, "- clusters (t-SNE)"))
p2 <- DimPlot(seu[, seu$condition == treat_label], reduction = "tsne", label = TRUE) +
  ggtitle(paste(treat_label, "- clusters (t-SNE)"))
ggsave(file.path(results_dir, "tsne_clusters.png"), (p1 + p2) & white_theme(), width = 14, height = 6, dpi = 150, bg = "transparent")
cat("Saved", file.path(results_dir, "tsne_clusters.png"), "\n")

saveRDS(seu, file.path(results_dir, "seurat_clustered.rds"))
cat("Saved seurat_clustered.rds\n")
