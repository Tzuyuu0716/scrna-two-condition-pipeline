"""
Step 2: QC-filter cells, normalize, run PCA/neighbors/UMAP/Leiden clustering.

Memory note: Harmony batch integration (sce.pp.harmony_integrate) can exhaust
memory on large datasets with limited RAM (~4GB), so this script uses plain PCA. With 16GB+
RAM, enable the commented-out Harmony block for tighter alignment of conditions.

t-SNE is computed from the same PCA representation as the neighbor graph and UMAP,
as a second projection for visually cross-checking cluster structure.

Input:  results/<run>/adata_raw.h5ad (from 01_qc.py)
Output: results/<run>/umap_clusters.png
        results/<run>/tsne_clusters.png
        results/<run>/adata_clustered.h5ad (includes .obsm['X_umap'] and .obsm['X_tsne'])
"""
import scanpy as sc
import numpy as np
import gc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config

RESULTS_DIR = config.current_run_dir()

sc.settings.verbosity = 1

adata = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
n_before = adata.n_obs

# --- QC filtering ---
# Generic starting points; tune them using qc_before_filter.png from step 1.
MIN_GENES = 200
MAX_PCT_MT = 15
MAX_GENES = 6000  # upper bound, catches some doublets but is not a substitute for scrublet

n_doublets = int(adata.obs['predicted_doublet'].sum())
adata = adata[~adata.obs['predicted_doublet']].copy()
sc.pp.filter_cells(adata, min_genes=MIN_GENES)
adata = adata[adata.obs['pct_counts_mt'] < MAX_PCT_MT].copy()
adata = adata[adata.obs['n_genes_by_counts'] < MAX_GENES].copy()
print(f'Cells before filtering: {n_before}, after filtering: {adata.n_obs} '
      f'(excluded {n_doublets} scrublet-flagged doublets)')
print(adata.obs['condition'].value_counts())

adata.X = adata.X.astype(np.float32)

# --- Normalize ---
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# --- Feature selection, scaling, PCA ---
N_HVG = 1500
N_PCS = 20

sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, batch_key='condition', subset=True)
gc.collect()

sc.pp.scale(adata, max_value=10)
gc.collect()

sc.tl.pca(adata, n_comps=N_PCS)
gc.collect()

# --- Optional: batch integration across conditions (needs more RAM) ---
# import scanpy.external as sce
# sce.pp.harmony_integrate(adata, 'condition')
# rep = 'X_pca_harmony'
rep = 'X_pca'

sc.pp.neighbors(adata, n_pcs=N_PCS, use_rep=rep)
gc.collect()

sc.tl.leiden(adata, resolution=0.5, key_added='leiden', flavor='igraph', n_iterations=2)
gc.collect()

sc.tl.umap(adata)

# Same PCA input as the neighbor graph: a second projection, not an independent analysis.
sc.tl.tsne(adata, use_rep=rep)
gc.collect()

print()
print('Number of clusters:', adata.obs['leiden'].nunique())
print(adata.obs['leiden'].value_counts())

# Conditions are plotted as separate panels (control left, treat right) rather than overlaid.
ctrl, treat = config.CONDITIONS
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.umap(adata[adata.obs['condition'] == ctrl], color='leiden', ax=axes[0], show=False,
           legend_loc='on data', title=f'{ctrl} - Leiden clusters')
sc.pl.umap(adata[adata.obs['condition'] == treat], color='leiden', ax=axes[1], show=False,
           legend_loc='on data', title=f'{treat} - Leiden clusters')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'umap_clusters.png', dpi=150)
print(f'Saved {RESULTS_DIR / "umap_clusters.png"}')

fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.tsne(adata[adata.obs['condition'] == ctrl], color='leiden', ax=axes[0], show=False,
           legend_loc='on data', title=f'{ctrl} - Leiden clusters (t-SNE)')
sc.pl.tsne(adata[adata.obs['condition'] == treat], color='leiden', ax=axes[1], show=False,
           legend_loc='on data', title=f'{treat} - Leiden clusters (t-SNE)')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'tsne_clusters.png', dpi=150)
print(f'Saved {RESULTS_DIR / "tsne_clusters.png"}')

adata.write(RESULTS_DIR / 'adata_clustered.h5ad')
print('Saved adata_clustered.h5ad')
