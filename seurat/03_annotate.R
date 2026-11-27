# Step 3 (Seurat path): Annotate clusters with canonical marker genes.
#
# Marker panel: Emr1/C1qa (macrophages), Cd79a/Cd79b (B cells), Cd3e/Cd3g (T cells),
# Kdr/Pecam1 (endothelial), Pdgfrb/Pdgfa (mesenchymal), Xcr1/Cd24a/Irf8/Batf3 (cDC1),
# Ncr1/Klrb1c (NK cells) and a 12-gene erythroid set (RBC/erythroid). NK and
# erythroid categories are included so those clusters are not argmax'd into another
# type by elimination.
#
# Scoring: AddModuleScore per marker set (Seurat's equivalent of scanpy's
# sc.tl.score_genes: expression compared against a binned control gene set rather than
# a raw mean), per-cluster mean score, argmax label. The marker panel differs from the
# Python path's, by design.
#
# Artifactual aggregate removal: any cell positive for more than one lineage's single
# representative canonical marker (Emr1/Cd79a/Cd3e/Kdr/Pdgfrb) is treated as a
# multi-lineage aggregate and dropped. It runs after cluster-level typing and before the
# CD4/CD8 split, so cluster assignments are not recomputed; only the affected cells are
# excluded from everything downstream.
#
# CD4/CD8 split: a per-cell hard gate on T-lineage cells (Cd8a > 0 -> CD8 T, else
# CD4 T). Cd4 positivity is not required, for robustness to Cd4 dropout.
#
# RBC/erythroid contamination is already removed in 02_cluster.R; this script only runs
# a sanity check on the object it receives.
#
# Input:  results_r/<run>/seurat_clustered.rds
#         results_r/<run>/rbc_filter_summary.csv (written by 02_cluster.R)
# Output: results_r/<run>/celltype_annotation.png
#         results_r/<run>/seurat_annotated.rds

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- current_run_dir()

seu <- readRDS(file.path(results_dir, "seurat_clustered.rds"))

MARKERS <- list(
  Macrophages = c("Emr1", "C1qa"),
  `B cells` = c("Cd79a", "Cd79b"),
  `T cells` = c("Cd3e", "Cd3g"),
  Endothelial = c("Kdr", "Pecam1"),
  Mesenchymal = c("Pdgfrb", "Pdgfa"),
  cDC1 = c("Xcr1", "Cd24a", "Irf8", "Batf3"),
  `NK cells` = c("Ncr1", "Klrb1c"),
  `RBC/erythroid` = c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt", "Alas2", "Fech",
                       "Spta1", "Slc4a1", "Epb41", "Epb42", "Hbq1b", "Bpgm")
)

# Track exactly which columns this loop adds and their state name instead of grepping
# for them afterwards: AddModuleScore appends a trailing index to the column name, and
# objects derived from this one carry these columns forward, so grep-based matching
# picks up stale columns.
score_cols <- character(0)
score_col_to_state <- character(0)
for (name in names(MARKERS)) {
  genes <- intersect(MARKERS[[name]], rownames(seu))
  if (length(genes) == 0) next
  seu <- AddModuleScore(seu, features = list(genes), name = paste0("score_", make.names(name)), assay = "RNA")
  col_name <- paste0("score_", make.names(name), "1")
  score_cols <- c(score_cols, col_name)
  score_col_to_state[col_name] <- name
}

cluster_scores <- seu@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(across(all_of(score_cols), mean)) %>%
  as.data.frame()

score_matrix <- as.matrix(cluster_scores[, score_cols])
best_idx <- apply(score_matrix, 1, which.max)
label_map <- setNames(score_col_to_state[score_cols[best_idx]], as.character(cluster_scores$seurat_clusters))
cat("\n=== Cluster -> cell type ===\n")
print(label_map)

seu$cell_type <- unname(label_map[as.character(seu$seurat_clusters)])

# --- Remove artifactual aggregates (see header) ---
lineage_marker <- c(Macrophages = "Emr1", `B cells` = "Cd79a", `T cells` = "Cd3e",
                     Endothelial = "Kdr", Mesenchymal = "Pdgfrb")
lineage_marker <- lineage_marker[lineage_marker %in% rownames(seu)]
lineage_expr <- FetchData(seu, vars = unname(lineage_marker))
lineage_pos <- lineage_expr > 0
n_lineages_pos <- rowSums(lineage_pos)
is_artifact <- n_lineages_pos > 1
cat("\n=== Artifactual aggregates (multi-lineage-marker-positive cells) ===\n")
cat(sum(is_artifact), "of", ncol(seu), "cells flagged and removed\n")
seu <- seu[, !is_artifact]

# --- Sanity check: the upstream RBC filter should have left ~0 contaminated cells ---
rbc_markers <- intersect(MARKERS[["RBC/erythroid"]], rownames(seu))
rbc_expr <- FetchData(seu, vars = rbc_markers)
n_rbc_detected <- rowSums(rbc_expr > 0)
n_still_contaminated <- sum(n_rbc_detected >= 2)
cat("\nSanity check: cells still detecting >=2 RBC markers after 02_cluster.R's upstream filter:",
    n_still_contaminated, "of", ncol(seu), "(expect ~0)\n")

# --- CD4/CD8 hard gate on T-lineage cells ---
t_lineage <- seu$cell_type == "T cells"
cd8a_expr <- FetchData(seu, vars = "Cd8a")[, 1]
is_cd8 <- cd8a_expr > 0
seu$cell_type[t_lineage] <- ifelse(is_cd8[t_lineage], "CD8 T", "CD4 T")
cat("\n=== T-lineage split ===\n")
print(table(seu$cell_type[t_lineage]))

# --- Composition plot, control left / treat right ---
comp <- as.data.frame(prop.table(table(seu$cell_type, seu$condition), margin = 2) * 100)
colnames(comp) <- c("cell_type", "condition", "pct")
comp$condition <- factor(comp$condition, levels = CONDITIONS)
p1 <- ggplot(comp, aes(x = cell_type, y = pct, fill = condition)) +
  geom_col(position = "dodge") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("% of cells") + ggtitle(paste("Cell type composition:", ctrl_label, "vs", treat_label))

p2 <- DimPlot(seu[, seu$condition == ctrl_label], reduction = "tsne", group.by = "cell_type") + ggtitle(ctrl_label)
p3 <- DimPlot(seu[, seu$condition == treat_label], reduction = "tsne", group.by = "cell_type") + ggtitle(treat_label)
ggsave(file.path(results_dir, "celltype_annotation.png"), (p1 / (p2 + p3)) & white_theme(), width = 12, height = 10, dpi = 150, bg = "transparent")
cat("Saved", file.path(results_dir, "celltype_annotation.png"), "\n")

saveRDS(seu, file.path(results_dir, "seurat_annotated.rds"))
cat("Saved seurat_annotated.rds\n")
