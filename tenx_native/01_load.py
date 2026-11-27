"""
Step 1 (10x-native path): Load Cell Ranger output, assign condition labels, and apply
only the gene/barcode filter that precedes PCA in Cell Ranger's own secondary analysis.

This path mirrors the algorithm built into Cell Ranger (`cellranger count`/`aggr`/
`reanalyze`) and exposed by 10x Genomics Cloud Analysis's per-sample analysis step
(see https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm
and .../analysis/outputs/cr-outputs-secondary-analysis).

Unlike the scanpy and Seurat paths, the documented default pipeline applies no
cell-level QC filtering (min/max genes, %mt), no doublet detection and no HVG
selection: the input .h5 is already Cell Ranger's filtered matrix (its own cell calling
has run). The only pre-PCA filter the docs state is that the matrix is "filtered to genes
and barcodes with three or more total UMIs", which is all that is applied here.

Condition labels come from the barcode suffix that `cellranger aggr` appends
(see config.BARCODE_SUFFIX_TO_CONDITION in ../python/config.py).

Input:  data/filtered_feature_bc_matrix.h5 (see config.DATA_PATH)
Output: results_tenx_native/<run>/adata_raw.h5ad
"""
import sys
from pathlib import Path

import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'python'))
import config

ROOT = config.PROJECT_DIR / 'results_tenx_native'
RESULTS_DIR = config.start_new_run(ROOT)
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
adata.obs['condition'] = adata.obs['condition'].cat.reorder_categories(config.CONDITIONS)  # control first
print(adata.obs['condition'].value_counts())

# --- The one documented pre-PCA filter: genes AND barcodes with >=3 total UMIs ---
n_cells_before, n_genes_before = adata.shape
sc.pp.filter_genes(adata, min_counts=3)
sc.pp.filter_cells(adata, min_counts=3)
print(f'\nGenes: {n_genes_before} -> {adata.n_vars} (>=3 total UMIs)')
print(f'Cells: {n_cells_before} -> {adata.n_obs} (>=3 total UMIs)')
print('\n=== Post-filter summary (no other QC applied, by design) ===')
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(adata.obs[['total_counts', 'n_genes_by_counts']].describe())

adata.write(RESULTS_DIR / 'adata_raw.h5ad')
print(f'Saved adata_raw.h5ad, shape: {adata.shape}')
