"""
Step 3: Annotate clusters with marker genes and compare cell type composition between conditions.

Each cluster is assigned to the marker set with the highest mean score, a quick
first-pass annotation rather than a trained classifier. Its numbers will not
match Cell Ranger/Loupe Browser clustering exactly, since QC thresholds and
clustering parameters differ.

Scoring uses sc.tl.score_genes rather than a raw per-gene-set mean. A raw mean
is biased toward marker sets with more genes (averaging more genes dilutes noise
and adds unweighted signal), so a 3-gene set can out-score a more specifically
expressed 1-gene marker. score_genes compares each gene against an
expression-bin-matched control set and averages the differences, which removes
that bias.

CD4/CD8 hard gate: score_genes only decides the cluster-level winner. Within
clusters that win the T lineage, a per-cell rule decides CD4 vs CD8: any cell
with detectable Cd8a or Cd8b1 is 'CD8 T', every other T-lineage cell is 'CD4 T'.
A cluster-level score cannot handle internally mixed T clusters, for example
effector/memory CD8 T cells that have downregulated Cd8a/Cd8b1. Every T-lineage
cell therefore gets a CD4 T / CD8 T call and no generic 'T cells' label remains.

Input:  results/<run>/adata_clustered.h5ad (from 02_cluster.py)
        results/<run>/adata_raw.h5ad       (from 01_qc.py, for un-scaled expression)
Output: results/<run>/celltype_annotation.png
        results/<run>/celltype_annotation_tsne.png
        results/<run>/adata_annotated.h5ad
"""
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config

RESULTS_DIR = config.current_run_dir()
ctrl, treat = config.CONDITIONS

adata = sc.read_h5ad(RESULTS_DIR / 'adata_clustered.h5ad')

# Reload raw counts (the clustered object is subset to HVGs and scaled, so it is
# not usable for marker lookup) and align to the same cells.
raw = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
raw = raw[adata.obs_names].copy()
sc.pp.normalize_total(raw, target_sum=1e4)
sc.pp.log1p(raw)
raw.obs['leiden'] = adata.obs['leiden'].values

# Mouse marker genes for major immune cell types; extend for finer resolution.
MARKERS = {
    'B cells': ['Cd79a', 'Cd19', 'Ms4a1'],
    'T cells': ['Cd3e', 'Cd3d', 'Cd3g', 'Il7r'],
    'CD4 T': ['Cd4'],
    'CD8 T': ['Cd8a', 'Cd8b1'],
    'NK cells': ['Ncr1', 'Klrb1c'],
    'Macrophages': ['C1qa', 'Emr1', 'Adgre1'],
    'pDC': ['Siglech'],
    'cDC': ['Flt3'],
    'Plasma cells': ['Jchain', 'Igj'],
}

available = {k: [g for g in v if g in raw.var_names] for k, v in MARKERS.items()}
print('Available markers found in data:')
for k, v in available.items():
    print(f'  {k}: {v}')

for ct, genes in available.items():
    if not genes:
        continue
    sc.tl.score_genes(raw, gene_list=genes, score_name=f'score_{ct}', random_state=0)

score_cols = [c for c in raw.obs.columns if c.startswith('score_')]
cluster_scores = raw.obs.groupby('leiden', observed=True)[score_cols].mean()
print()
print('=== Mean marker score per cluster ===')
print(cluster_scores.round(3))

cluster_scores.columns = [c.replace('score_', '') for c in cluster_scores.columns]
assigned = cluster_scores.idxmax(axis=1)
print()
print('=== Cluster -> assigned cell type (score_genes argmax) ===')
print(assigned)

adata.obs['cell_type'] = adata.obs['leiden'].map(assigned).astype(str)

# --- CD4/CD8 hard gate (see module docstring) ---
# Cd4 itself is deliberately not required for the CD4 call: Cd4 dropout is common and
# should not reclassify a real CD4 T cell, whereas a CD8 T cell losing both Cd8a and
# Cd8b1 at once is much less likely.
def _gene_expr(ad, gene):
    if gene not in ad.var_names:
        return np.zeros(ad.n_obs)
    x = ad[:, gene].X
    return np.asarray(x.todense()).flatten() if hasattr(x, 'todense') else np.asarray(x).flatten()

# raw was reindexed to adata.obs_names above, so the two share identical cell order.
is_cd8_positive = (_gene_expr(raw, 'Cd8a') > 0) | (_gene_expr(raw, 'Cd8b1') > 0)
t_lineage_mask = adata.obs['cell_type'].isin(['T cells', 'CD4 T', 'CD8 T']).values

cell_type = adata.obs['cell_type'].values.copy()
cell_type[t_lineage_mask] = np.where(is_cd8_positive[t_lineage_mask], 'CD8 T', 'CD4 T')
adata.obs['cell_type'] = pd.Categorical(cell_type)

print()
print('=== CD4/CD8 hard-gate reassignment within T-lineage clusters ===')
print(pd.Series(cell_type[t_lineage_mask]).value_counts())

counts = pd.crosstab(adata.obs['cell_type'], adata.obs['condition'])
prop = pd.crosstab(adata.obs['cell_type'], adata.obs['condition'], normalize='columns') * 100
# crosstab sorts columns alphabetically; reindex to follow config.CONDITIONS.
counts = counts.reindex(columns=config.CONDITIONS)
prop = prop.reindex(columns=config.CONDITIONS)
print()
print('=== Cell type counts ===')
print(counts)
print()
print('=== Cell type % within each condition ===')
print(prop.round(2))

fig, axes = plt.subplots(1, 3, figsize=(20, 6))
sc.pl.umap(adata[adata.obs['condition'] == ctrl], color='cell_type', ax=axes[0], show=False,
           title=f'{ctrl} - Annotated cell types')
sc.pl.umap(adata[adata.obs['condition'] == treat], color='cell_type', ax=axes[1], show=False,
           title=f'{treat} - Annotated cell types')
prop.plot(kind='bar', ax=axes[2])
axes[2].set_ylabel('% of cells')
axes[2].set_title(f'Cell type composition: {ctrl} vs {treat}')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'celltype_annotation.png', dpi=150)
print(f'Saved {RESULTS_DIR / "celltype_annotation.png"}')

# Same cell-type calls on the t-SNE projection, as a visual cross-check.
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.tsne(adata[adata.obs['condition'] == ctrl], color='cell_type', ax=axes[0], show=False,
           title=f'{ctrl} - Annotated cell types (t-SNE)')
sc.pl.tsne(adata[adata.obs['condition'] == treat], color='cell_type', ax=axes[1], show=False,
           title=f'{treat} - Annotated cell types (t-SNE)')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'celltype_annotation_tsne.png', dpi=150)
print(f'Saved {RESULTS_DIR / "celltype_annotation_tsne.png"}')

adata.write(RESULTS_DIR / 'adata_annotated.h5ad')
print('Saved adata_annotated.h5ad')
