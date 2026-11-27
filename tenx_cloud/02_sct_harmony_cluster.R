# Step 2 (10x-cloud path): SCTransform (per condition) + Harmony batch integration +
# graph-based clustering + t-SNE/UMAP, mirroring 10x Genomics Cloud Analysis's
# "Combine Samples" multi-sample workflow.
#
# Reference: https://www.10xgenomics.com/support/software/cloud-analysis/latest/tutorials/CA-normalization-batch-correction
#   - SCTransform normalizes within each sample using regularized negative binomial
#     regression: the RNA layer is split by condition and SCTransform() fits one model
#     per condition. (The Seurat path uses LogNormalize instead.)
#   - Harmony integrates the samples and removes batch-specific effects:
#     IntegrateLayers(method = HarmonyIntegration), Seurat v5's wrapper around the
#     `harmony` package. (The Seurat path uses CCA instead.)
#
# Not specified by that tutorial (it covers normalization and batch correction only),
# so set here to match the other paths:
#   - PCA dims (20) and clustering resolution (0.5)
#   - FindClusters' default algorithm = 1 (Seurat's original Louvain), which also keeps
#     this path distinct from the other paths' Leiden.
#
# Memory note: SCTransform's per-gene model fitting can need a lot of memory on large
# datasets when run with defaults (even with glmGamPoi). It is run
# with `conserve.memory = TRUE` (SCTransform's chunked-processing option, trading speed
# for peak memory) rather than reducing cells or genes. `return.only.var.genes` stays at
# its default (TRUE).
#
# Input:  results_tenx_cloud/<run>/seurat_raw.rds (from 01_load.R)
# Output: results_tenx_cloud/<run>/seurat_clustered.rds
#         results_tenx_cloud/<run>/umap_clusters.png

library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- current_run_dir()

N_PCS <- 20
RESOLUTION <- 0.5

seu <- readRDS(file.path(results_dir, "seurat_raw.rds"))

# --- SCTransform per condition (split RNA layer first, so each condition gets its own model) ---
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$condition)
seu <- SCTransform(seu, conserve.memory = TRUE, verbose = FALSE)  # see memory note above
gc()

# --- PCA per condition, then Harmony integration across conditions ---
seu <- RunPCA(seu, npcs = N_PCS, verbose = FALSE)
gc()
seu <- IntegrateLayers(seu, method = HarmonyIntegration, normalization.method = "SCT",
                        orig.reduction = "pca", new.reduction = "harmony", verbose = FALSE)
gc()

# --- Graph-based clustering (Louvain, Seurat's default) on the Harmony-integrated space ---
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:N_PCS)
seu <- FindClusters(seu, resolution = RESOLUTION)
cat("\n=== Cluster sizes ===\n")
print(table(seu$seurat_clusters))

# --- t-SNE + UMAP, both on the Harmony-integrated space ---
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:N_PCS)
seu <- RunTSNE(seu, reduction = "harmony", dims = 1:N_PCS)

# --- Re-merge split RNA layers (needed for downstream per-gene / per-condition lookups) ---
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])

p1 <- DimPlot(seu, reduction = "umap", split.by = "condition", label = TRUE) +
  plot_annotation(title = paste(ctrl_label, "/", treat_label, "- Harmony-integrated graph-based (Louvain) clusters"))
ggsave(file.path(results_dir, "umap_clusters.png"), p1, width = 14, height = 6, dpi = 150)
cat("Saved", file.path(results_dir, "umap_clusters.png"), "\n")

saveRDS(seu, file.path(results_dir, "seurat_clustered.rds"))
cat("Saved seurat_clustered.rds\n")
