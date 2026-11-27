"""
Step 2 (10x-native path): normalize, PCA, graph-based (Louvain) clustering, k-means
clustering, t-SNE + UMAP, following Cell Ranger's documented secondary-analysis
algorithm as closely as the public docs specify (cr-gex-algorithm and
cr-outputs-secondary-analysis pages). Where the docs are silent, a stated choice is
made and flagged below.

  - Normalization: "The size factor for each cell is the total UMI count in that cell
    divided by the median UMI count per cell (across all cells)". The docs state this
    for the differential-expression step; it is reused here as the general
    normalization. This is median-based size-factor normalization, not scanpy's
    target_sum=1e4 normalize_total. log1p is applied after size-factor division (the
    log base/offset is not documented; log1p is the standard choice).
  - Gene selection: none. The docs describe dispersion-based gene selection only as an
    optional `reanalyze` setting, so PCA runs on every gene that survived 01_load.py's
    >=3-UMI filter.
  - PCA: Cell Ranger uses IRLBA with N=10 components by default. scikit-learn has no
    IRLBA, so this uses scanpy's zero_center=False PCA (sparse-safe truncated SVD via
    ARPACK), the closest available equivalent. This is also required for memory: with
    no HVG subsetting, a dense mean-centered float64 matrix on a large dataset
    would not fit in memory.
  - Graph-based clustering: kNN graph followed by Louvain modularity optimization.
    True Louvain (not Leiden), implemented with networkx's louvain_communities on
    scanpy's neighbor graph because the `louvain` PyPI package needs a C++ compiler.
    The docs say k scales logarithmically with the number of cells but give no formula;
    scanpy's default n_neighbors=15 is used.
  - K-means: K=2..10, best K by Davies-Bouldin Index (both documented defaults).
  - t-SNE and UMAP: exact parameters are not documented; scanpy defaults are used.

Input:  results_tenx_native/<run>/adata_raw.h5ad (from 01_load.py)
Output: results_tenx_native/<run>/adata_clustered.h5ad
        results_tenx_native/<run>/umap_graphclust.png
        results_tenx_native/<run>/umap_kmeans.png
"""
import sys
from pathlib import Path

import scanpy as sc
import numpy as np
import pandas as pd
import networkx as nx
from sklearn.cluster import KMeans
from sklearn.metrics import davies_bouldin_score
import gc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'python'))
import config

RESULTS_DIR = config.current_run_dir(config.PROJECT_DIR / 'results_tenx_native')
ctrl, treat = config.CONDITIONS

sc.settings.verbosity = 1
N_PCS = 10          # documented default
KMEANS_MAX_K = 10   # documented default upper bound for K=2..N

adata = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')

# --- Normalize: median-based size factor (documented formula) + log1p ---
size_factor = np.asarray(adata.X.sum(axis=1)).ravel()
size_factor = size_factor / np.median(size_factor)
adata.obs['size_factor'] = size_factor
adata.layers['counts'] = adata.X.copy()
adata.X = adata.X.multiply(1.0 / size_factor[:, None]).tocsr()
sc.pp.log1p(adata)
gc.collect()

# --- PCA: sparse-safe (no dense centering), all genes, N=10 ---
sc.tl.pca(adata, n_comps=N_PCS, svd_solver='arpack', zero_center=False)
gc.collect()

# --- Graph-based clustering: kNN graph + true Louvain (via networkx) ---
sc.pp.neighbors(adata, n_pcs=N_PCS, use_rep='X_pca')  # n_neighbors=15, scanpy default
G = nx.from_scipy_sparse_array(adata.obsp['connectivities'])
communities = nx.algorithms.community.louvain_communities(G, weight='weight', seed=0)
communities = sorted(communities, key=len, reverse=True)  # cluster 0 = largest, for readable numbering
labels = np.empty(adata.n_obs, dtype=int)
for cluster_id, members in enumerate(communities):
    labels[list(members)] = cluster_id
adata.obs['graphclust'] = pd.Categorical(labels.astype(str), categories=[str(i) for i in range(len(communities))])
print(f'\nGraph-based (Louvain) clusters: {len(communities)}')
print(adata.obs['graphclust'].value_counts())

# --- K-means: K=2..10, best K by Davies-Bouldin Index (lower is better) ---
db_scores = {}
kmeans_labels = {}
for k in range(2, KMEANS_MAX_K + 1):
    km = KMeans(n_clusters=k, random_state=0, n_init=10).fit(adata.obsm['X_pca'])
    kmeans_labels[k] = km.labels_
    db_scores[k] = davies_bouldin_score(adata.obsm['X_pca'], km.labels_)
best_k = min(db_scores, key=db_scores.get)
adata.obs['kmeans'] = pd.Categorical(kmeans_labels[best_k].astype(str))
print(f'\nK-means Davies-Bouldin scores by K: {db_scores}')
print(f'Best K (lowest Davies-Bouldin Index): {best_k}')

# --- t-SNE + UMAP for visualization ---
sc.tl.umap(adata)
sc.tl.tsne(adata, use_rep='X_pca')
gc.collect()

# --- Plots (control left / treat right) ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.umap(adata[adata.obs['condition'] == ctrl], color='graphclust', ax=axes[0], show=False,
           legend_loc='on data', title=f'{ctrl} - graph-based (Louvain) clusters')
sc.pl.umap(adata[adata.obs['condition'] == treat], color='graphclust', ax=axes[1], show=False,
           legend_loc='on data', title=f'{treat} - graph-based (Louvain) clusters')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'umap_graphclust.png', dpi=150)
print(f'Saved {RESULTS_DIR / "umap_graphclust.png"}')

fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.umap(adata[adata.obs['condition'] == ctrl], color='kmeans', ax=axes[0], show=False,
           legend_loc='on data', title=f'{ctrl} - k-means (K={best_k})')
sc.pl.umap(adata[adata.obs['condition'] == treat], color='kmeans', ax=axes[1], show=False,
           legend_loc='on data', title=f'{treat} - k-means (K={best_k})')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'umap_kmeans.png', dpi=150)
print(f'Saved {RESULTS_DIR / "umap_kmeans.png"}')

adata.write(RESULTS_DIR / 'adata_clustered.h5ad')
print('Saved adata_clustered.h5ad')
