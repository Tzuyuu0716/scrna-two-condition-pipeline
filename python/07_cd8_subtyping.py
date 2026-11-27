"""
Step 7: Sub-cluster CD8 T cells into Naive / Tcm / Tem-Teff / Tex states.

CD8 T cells are re-clustered and each sub-cluster is scored against markers of
CD8 differentiation states:
  - Naive:    Sell, Ccr7
  - Tcm  (central memory):   Cd44, Ccr7
  - Tem/Teff (effector/effector memory): Cd44, Gzmb, Prf1, Nkg7
  - Tex  (exhausted): Pdcd1, Tox, Lag3, Tigit
Each sub-cluster is labeled by argmax across these 4 sc.tl.score_genes scores (the
same scoring method as 03_annotate.py), or 'Unresolved' when no score is above 0
(score_genes scores are signed, so an all-negative cluster is not cleanly any state).
A chi-square test compares the state composition between conditions.

The composition test is cell-level (see the README statistics note).

Input:  results/<run>/adata_annotated.h5ad (from 03_annotate.py)
        results/<run>/adata_raw.h5ad       (from 01_qc.py, for un-scaled expression)
Output: results/<run>/cd8_subtype_composition_test.csv
        results/<run>/adata_cd8.h5ad
"""
import scanpy as sc
import numpy as np
import pandas as pd
import gc
from scipy import stats

import config

RESULTS_DIR = config.current_run_dir()

sc.settings.verbosity = 1

adata = sc.read_h5ad(RESULTS_DIR / 'adata_annotated.h5ad')

# --- Subset to the CD8 T bucket from step 3 (per-cell CD4/CD8 hard-gated) ---
cd8_mask = adata.obs['cell_type'] == 'CD8 T'
cd8cells = adata[cd8_mask].copy()
print(f'CD8 T subset: {cd8cells.n_obs} cells (from {adata.n_obs} total)')
print(cd8cells.obs['condition'].value_counts())

# --- Rebuild expression from raw counts (the whole-dataset HVGs and scaling from
#     steps 2/3 are the wrong gene set and scale for re-clustering a subset) ---
raw = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
raw = raw[cd8cells.obs_names].copy()
raw.obs['cell_type'] = cd8cells.obs['cell_type'].values

sc.pp.normalize_total(raw, target_sum=1e4)
sc.pp.log1p(raw)

sc.pp.highly_variable_genes(raw, n_top_genes=1500, batch_key='condition', subset=True)
gc.collect()

sc.pp.scale(raw, max_value=10)
sc.tl.pca(raw, n_comps=20)
gc.collect()

sc.pp.neighbors(raw, n_pcs=20)
gc.collect()

sc.tl.leiden(raw, resolution=1.0, key_added='cd8_subcluster', flavor='igraph', n_iterations=2)
sc.tl.umap(raw)

print()
print('Number of CD8 T sub-clusters:', raw.obs['cd8_subcluster'].nunique())
print(raw.obs['cd8_subcluster'].value_counts())

# --- Score each sub-cluster for Naive/Tcm/Tem-Teff/Tex markers using un-scaled log-norm expr ---
expr = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
expr = expr[raw.obs_names].copy()
sc.pp.normalize_total(expr, target_sum=1e4)
sc.pp.log1p(expr)
expr.obs['cd8_subcluster'] = raw.obs['cd8_subcluster'].values
expr.obs['condition'] = raw.obs['condition'].values

CD8_STATE_MARKERS = {
    'Naive': ['Sell', 'Ccr7'],
    'Tcm': ['Cd44', 'Ccr7'],
    'Tem_Teff': ['Cd44', 'Gzmb', 'Prf1', 'Nkg7'],  # underscore, not '/' -- h5ad can't have '/' in an obs column name
    'Tex': ['Pdcd1', 'Tox', 'Lag3', 'Tigit'],
}
available_markers = {k: [g for g in v if g in expr.var_names] for k, v in CD8_STATE_MARKERS.items()}
print()
print('CD8 state markers found in data:')
for k, v in available_markers.items():
    print(f'  {k}: {v}')

for state, genes in available_markers.items():
    if not genes:
        continue
    sc.tl.score_genes(expr, gene_list=genes, score_name=f'score_{state}', random_state=0)

score_cols = [f'score_{s}' for s in available_markers if available_markers[s]]
subcluster_scores = expr.obs.groupby('cd8_subcluster', observed=True)[score_cols].mean()
print()
print('=== Mean CD8 state score per sub-cluster ===')
print(subcluster_scores.round(3))

# Label by argmax across the state scores; a sub-cluster whose best score is still <= 0
# is left 'Unresolved' rather than force-labeled.
def label_cd8_state(row):
    best = row.idxmax()
    if row[best] <= 0:
        return 'Unresolved'
    return best.replace('score_', '')

subcluster_scores['cd8_state'] = subcluster_scores.apply(label_cd8_state, axis=1)
print()
print('=== Sub-cluster -> CD8 state ===')
print(subcluster_scores[['cd8_state']])

raw.obs['cd8_state'] = raw.obs['cd8_subcluster'].map(subcluster_scores['cd8_state']).astype('category')
for state in available_markers:
    if f'score_{state}' in expr.obs.columns:
        raw.obs[f'score_{state}'] = expr.obs[f'score_{state}'].values

# --- Composition by condition ---
counts = pd.crosstab(raw.obs['cd8_state'], raw.obs['condition'])
prop = pd.crosstab(raw.obs['cd8_state'], raw.obs['condition'], normalize='columns') * 100
counts = counts.reindex(columns=config.CONDITIONS)
prop = prop.reindex(columns=config.CONDITIONS)
print()
print('=== CD8 state counts by condition ===')
print(counts)
print()
print('=== CD8 state % within CD8 T cells by condition ===')
print(prop.round(2))

chi2, p_chi2, dof, _ = stats.chi2_contingency(pd.crosstab(raw.obs['condition'], raw.obs['cd8_state']))
composition_test = pd.DataFrame([{'test': 'chi-square (CD8 state x condition)', 'statistic': chi2, 'p_value': p_chi2, 'dof': dof}])
print()
print('=== CD8 state composition test between conditions ===')
print(composition_test.to_string(index=False))
composition_test.to_csv(RESULTS_DIR / 'cd8_subtype_composition_test.csv', index=False)
print(f'\nSaved {RESULTS_DIR / "cd8_subtype_composition_test.csv"}')

raw.write(RESULTS_DIR / 'adata_cd8.h5ad')
print('Saved adata_cd8.h5ad')

print('\n*** CAVEAT: cell-level test; with one sample per condition it cannot separate a')
print('condition effect from sample-to-sample variability. ***')
