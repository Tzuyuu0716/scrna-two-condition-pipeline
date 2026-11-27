# Step 4 (Seurat path): CD4 T lineage-state subtyping.
#
# The CD4 pool is re-clustered independently (1,500 variable genes, 20 PCs, resolution
# 1.0) and each sub-cluster is scored against six lineage marker sets with
# AddModuleScore (Seurat's equivalent of scanpy's sc.tl.score_genes):
#   - Naive: Sell, Ccr7, Lef1
#   - Treg:  Foxp3, Il2ra, Ikzf2
#   - Tfh:   Cxcr5, Bcl6
#   - Th1:   Tbx21, Ifng
#   - Th2:   Gata3, Il4
#   - Th17:  Rorc, Il17a
# Each sub-cluster is labeled by its highest mean score, or 'Unresolved' when no score is
# above 0 (module scores are signed, so an all-negative cluster is not cleanly any state).
# Marker sets with diffuse low-level expression across states (for example Gata3) may
# never win a cluster-level argmax. A chi-square test compares the state composition
# between conditions (cell-level, see the README statistics note).
#
# AddModuleScore appends an index to the column name it creates, and objects derived from
# earlier steps already carry score columns, so the column-name -> state map is built at
# scoring time instead of grepping for score columns afterwards.
#
# Input:  results_r/<run>/seurat_annotated.rds
# Output: results_r/<run>/cd4_subtype_composition_test.csv
#         results_r/<run>/cd4_subtype_plots.png
#         results_r/<run>/seurat_cd4_subtypes.rds

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- current_run_dir()

seu <- readRDS(file.path(results_dir, "seurat_annotated.rds"))

cd4 <- subset(seu, subset = cell_type == "CD4 T")
cat("CD4 T subset:", ncol(cd4), "cells\n")
print(table(cd4$condition))

# --- Independent re-clustering of the CD4 pool at higher resolution ---
cd4 <- FindVariableFeatures(cd4, selection.method = "vst", nfeatures = 1500)
cd4 <- ScaleData(cd4, vars.to.regress = c("nCount_RNA", "percent.ribo"))
cd4 <- RunPCA(cd4, npcs = 20)
cd4 <- FindNeighbors(cd4, dims = 1:20)
cd4 <- FindClusters(cd4, resolution = 1.0)
cd4 <- RunTSNE(cd4, dims = 1:20, perplexity = 30)

# --- Lineage-state marker scores ---
CD4_STATE_MARKERS <- list(
  Naive = c("Sell", "Ccr7", "Lef1"),
  Treg = c("Foxp3", "Il2ra", "Ikzf2"),
  Tfh = c("Cxcr5", "Bcl6"),
  Th1 = c("Tbx21", "Ifng"),
  Th2 = c("Gata3", "Il4"),
  Th17 = c("Rorc", "Il17a")
)

score_cols <- character(0)
score_col_to_state <- character(0)
for (state in names(CD4_STATE_MARKERS)) {
  genes <- intersect(CD4_STATE_MARKERS[[state]], rownames(cd4))
  cat(state, "markers found:", genes, "\n")
  if (length(genes) == 0) next
  cd4 <- AddModuleScore(cd4, features = list(genes), name = paste0("cd4score_", state), assay = "RNA")
  col_name <- paste0("cd4score_", state, "1")
  score_cols <- c(score_cols, col_name)
  score_col_to_state[col_name] <- state
}

cluster_scores <- cd4@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(across(all_of(score_cols), mean)) %>%
  as.data.frame()
colnames(cluster_scores)[match(score_cols, colnames(cluster_scores))] <- unname(score_col_to_state[score_cols])
cat("\n=== Mean CD4 state score per sub-cluster ===\n")
print(cluster_scores)

state_names <- unname(score_col_to_state[score_cols])
score_matrix <- as.matrix(cluster_scores[, state_names, drop = FALSE])
best_idx <- apply(score_matrix, 1, which.max)
best_score <- score_matrix[cbind(seq_len(nrow(score_matrix)), best_idx)]
cluster_scores$cd4_state <- ifelse(best_score <= 0, "Unresolved", state_names[best_idx])
cat("\n=== Sub-cluster -> CD4 state ===\n")
print(cluster_scores[, c("seurat_clusters", "cd4_state")])

label_map <- setNames(cluster_scores$cd4_state, as.character(cluster_scores$seurat_clusters))
cd4$cd4_state <- unname(label_map[as.character(cd4$seurat_clusters)])

# --- Composition by condition ---
counts <- table(cd4$cd4_state, cd4$condition)
cat("\n=== CD4 state counts by condition ===\n")
print(counts[, CONDITIONS, drop = FALSE])
chisq <- chisq.test(t(counts))
cat("\n=== Chi-square test (CD4 state x condition) ===\n")
print(chisq)
write.csv(data.frame(test = "chi-square (CD4 state x condition)", statistic = unname(chisq$statistic),
                      p_value = chisq$p.value, dof = unname(chisq$parameter)),
          file.path(results_dir, "cd4_subtype_composition_test.csv"), row.names = FALSE)
cat("Saved", file.path(results_dir, "cd4_subtype_composition_test.csv"), "\n")

# --- Plots: composition bar (control left) + per-condition t-SNE ---
comp <- as.data.frame(prop.table(counts, margin = 2) * 100)
colnames(comp) <- c("cd4_state", "condition", "pct")
comp$condition <- factor(comp$condition, levels = CONDITIONS)
p1 <- ggplot(comp, aes(x = cd4_state, y = pct, fill = condition)) +
  geom_col(position = "dodge") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("% of CD4 T cells") +
  ggtitle(sprintf("CD4 T cell state: %s vs %s (chi-square p=%.3g)", ctrl_label, treat_label, chisq$p.value))

p2 <- DimPlot(cd4[, cd4$condition == ctrl_label], reduction = "tsne", group.by = "cd4_state") + ggtitle(ctrl_label)
p3 <- DimPlot(cd4[, cd4$condition == treat_label], reduction = "tsne", group.by = "cd4_state") + ggtitle(treat_label)
ggsave(file.path(results_dir, "cd4_subtype_plots.png"), (p1 / (p2 + p3)) & white_theme(), width = 12, height = 10, dpi = 150, bg = "transparent")
cat("Saved", file.path(results_dir, "cd4_subtype_plots.png"), "\n")

saveRDS(cd4, file.path(results_dir, "seurat_cd4_subtypes.rds"))
cat("Saved seurat_cd4_subtypes.rds\n")

cat("\n*** CAVEAT: cell-level test; with one sample per condition it cannot separate a\n")
cat("condition effect from sample-to-sample variability. ***\n")
