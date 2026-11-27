"""
Step 1: Load Cell Ranger output, assign condition labels, compute QC metrics, flag doublets.

This is the entry point of the pipeline: it starts a new dated run folder
(results/YYYY-MM-DD, with a _2/_3/... suffix if the folder exists) and points
results/.current_run at it. Later steps follow that pointer, so one full run
lands in one self-contained folder.

Doublets are scored with scanpy's built-in Scrublet (sc.pp.scrublet,
batch_key='condition' so each condition is scored against its own simulated
doublets). Cells are not dropped here; 02_cluster.py excludes predicted doublets
so the raw checkpoint keeps every cell for inspection. Scrublet is the slowest
part of this script.

Input:  data/filtered_feature_bc_matrix.h5 (see config.DATA_PATH)
Output: results/<run>/qc_before_filter.png
        results/<run>/adata_raw.h5ad
"""
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config

RESULTS_DIR = config.start_new_run()
print(f'Starting new run: {RESULTS_DIR}')

sc.settings.verbosity = 1

# --- Load ---
adata = sc.read_10x_h5(config.DATA_PATH)
adata.var_names_make_unique()

# --- Assign condition labels from the aggregation barcode suffix ---
suffix = adata.obs_names.to_series().str.split('-').str[-1]
unknown = sorted(set(suffix) - set(config.BARCODE_SUFFIX_TO_CONDITION))
if unknown:
    raise SystemExit(f'Barcode suffixes {unknown} are not in BARCODE_SUFFIX_TO_CONDITION (python/config.py)')
adata.obs['condition'] = suffix.map(config.BARCODE_SUFFIX_TO_CONDITION).astype('category')
# astype('category') sorts categories alphabetically; fix the order here so every
# downstream groupby/crosstab/plot follows config.CONDITIONS.
adata.obs['condition'] = adata.obs['condition'].cat.reorder_categories(config.CONDITIONS)
print(adata.obs['condition'].value_counts())

# --- QC metrics ---
# mouse mitochondrial genes are prefixed 'mt-' (lowercase); human would be 'MT-'
adata.var['mt'] = adata.var_names.str.startswith('mt-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

print()
print('=== QC summary before filtering ===')
print(adata.obs[['total_counts', 'n_genes_by_counts', 'pct_counts_mt']].describe())

# --- Doublet detection ---
sc.pp.scrublet(adata, batch_key='condition')
print()
print('=== Doublet detection summary ===')
print(adata.obs['predicted_doublet'].value_counts())
print(adata.obs.groupby('condition', observed=True)['predicted_doublet'].mean().rename('doublet_rate'))

# --- QC plots (before filtering) ---
fig, axes = plt.subplots(1, 4, figsize=(19, 4))
sc.pl.violin(adata, 'total_counts', groupby='condition', ax=axes[0], show=False)
axes[0].set_title('UMI counts per cell')
sc.pl.violin(adata, 'n_genes_by_counts', groupby='condition', ax=axes[1], show=False)
axes[1].set_title('Genes detected per cell')
sc.pl.violin(adata, 'pct_counts_mt', groupby='condition', ax=axes[2], show=False)
axes[2].set_title('% mitochondrial counts')
sc.pl.violin(adata, 'doublet_score', groupby='condition', ax=axes[3], show=False)
axes[3].set_title('Doublet score')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'qc_before_filter.png', dpi=150)
print(f'Saved {RESULTS_DIR / "qc_before_filter.png"}')

adata.write(RESULTS_DIR / 'adata_raw.h5ad')
print(f'Saved adata_raw.h5ad, shape: {adata.shape}')
