# Step 3 (10x-cloud path): per-cluster marker genes, treat-vs-ctrl differential
# expression, and a cluster-composition test between conditions.
#
# DE method: the Cloud Analysis normalization tutorial does not describe a downstream DE
# test, so this follows Seurat's recommendation for SCTransform-normalized, multi-sample
# data: PrepSCTFindMarkers() to make the per-sample SCT models comparable, then
# FindMarkers/FindAllMarkers with the default Wilcoxon test on the SCT assay.
#
# Runtime note: without the optional `presto` package, Seurat's Wilcoxon test is slow on
# large datasets (testing every detected gene across all clusters can take over an hour).
# Both marker calls are restricted to VariableFeatures(seu), SCTransform's
# variable feature set, which is standard practice for marker work on SCT data.
#
# In the treat-vs-ctrl table, ident.1 = treat, so a positive log2FC means higher in treat.
#
# Input:  results_tenx_cloud/<run>/seurat_clustered.rds (from 02_sct_harmony_cluster.R)
# Output: results_tenx_cloud/<run>/cluster_markers.csv
#         results_tenx_cloud/<run>/<treat>_vs_<ctrl>_deg_stats.csv
#         results_tenx_cloud/<run>/cluster_composition_test.csv
#         results_tenx_cloud/<run>/cluster_composition.png

library(Seurat)
library(ggplot2)

script_arg <- grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
source(file.path(script_dir, "config.R"))

results_dir <- current_run_dir()

seu <- readRDS(file.path(results_dir, "seurat_clustered.rds"))
DefaultAssay(seu) <- "SCT"
seu <- PrepSCTFindMarkers(seu, verbose = FALSE)
var_features <- VariableFeatures(seu)
cat("Testing", length(var_features), "SCT variable features (see runtime note above)\n")

# --- Cluster markers: each cluster vs rest ---
markers <- FindAllMarkers(seu, features = var_features, only.pos = FALSE, verbose = FALSE)
write.csv(markers, file.path(results_dir, "cluster_markers.csv"), row.names = FALSE)
cat("Saved cluster_markers.csv (", nrow(markers), "rows)\n")
cat("\nTop positive marker per cluster (by p_val_adj):\n")
top <- do.call(rbind, lapply(split(markers[markers$avg_log2FC > 0, ], markers[markers$avg_log2FC > 0, ]$cluster),
                              function(d) d[which.min(d$p_val_adj), ]))
print(top[, c("cluster", "gene", "avg_log2FC", "p_val_adj")])

# --- Global treat vs ctrl DE (positive log2FC = higher in treat) ---
Idents(seu) <- "condition"
deg <- FindMarkers(seu, ident.1 = treat_label, ident.2 = ctrl_label, features = var_features, verbose = FALSE)
deg$gene <- rownames(deg)
lfc_col <- paste0("log2FC_", treat_label, "_vs_", ctrl_label)
colnames(deg)[colnames(deg) == "avg_log2FC"] <- lfc_col
deg <- deg[order(deg$p_val_adj), ]
deg_file <- paste0(treat_label, "_vs_", ctrl_label, "_deg_stats.csv")
write.csv(deg, file.path(results_dir, deg_file), row.names = FALSE)
cat("\nSaved", deg_file, "(", nrow(deg), "genes)\n")
cat("Significant (p_val_adj<0.05):", sum(deg$p_val_adj < 0.05), "\n")
print(head(deg[, c("gene", lfc_col, "p_val_adj")], 10))

# --- Cluster-composition test between conditions (chi-square) ---
ct <- table(seu$condition, seu$seurat_clusters)
chi <- chisq.test(ct)
comp <- data.frame(cluster = colnames(ct))
comp[[paste0(ctrl_label, "_n")]] <- as.integer(ct[ctrl_label, ])
comp[[paste0(treat_label, "_n")]] <- as.integer(ct[treat_label, ])
comp[[paste0(ctrl_label, "_pct")]] <- as.numeric(ct[ctrl_label, ] / sum(ct[ctrl_label, ]) * 100)
comp[[paste0(treat_label, "_pct")]] <- as.numeric(ct[treat_label, ] / sum(ct[treat_label, ]) * 100)
comp$chi2_statistic <- unname(chi$statistic)
comp$chi2_p_value <- chi$p.value
write.csv(comp, file.path(results_dir, "cluster_composition_test.csv"), row.names = FALSE)
cat("\nSaved cluster_composition_test.csv (chi-square p=", chi$p.value, ")\n")

# --- Composition bar plot (control left / treat right) ---
comp_long <- data.frame(cluster = rep(comp$cluster, 2),
                         condition = rep(CONDITIONS, each = nrow(comp)),
                         pct = c(comp[[paste0(ctrl_label, "_pct")]], comp[[paste0(treat_label, "_pct")]]))
comp_long$condition <- factor(comp_long$condition, levels = CONDITIONS)
p <- ggplot(comp_long, aes(x = cluster, y = pct, fill = condition)) +
  geom_col(position = "dodge") +
  labs(title = sprintf("Cluster composition, %s vs %s (chi-square p=%.3g)", ctrl_label, treat_label, chi$p.value),
       x = "Harmony-integrated cluster", y = "% of cells") +
  theme_minimal()
ggsave(file.path(results_dir, "cluster_composition.png"), p, width = 8, height = 5, dpi = 150)
cat("Saved", file.path(results_dir, "cluster_composition.png"), "\n")
