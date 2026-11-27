"""
Step 9: Sub-cluster CD4 T cells into a Naive / Treg / Tfh / Th1 / Th2 / Th17 panel.

Lineage marker sets:
  - Naive: Sell, Ccr7, Lef1
  - Treg (regulatory):        Foxp3, Il2ra, Ikzf2
  - Tfh  (follicular helper): Cxcr5, Bcl6
  - Th1  (inflammatory):      Tbx21, Ifng
  - Th2  (allergic):          Gata3, Il4
  - Th17:                     Rorc, Il17a
Each sub-cluster is labeled by argmax across the 6 sc.tl.score_genes scores, or
'Unresolved' when no score is above 0 (scores are signed). Same method and structure
as 07_cd8_subtyping.py, with the CD4 marker set. Marker sets with diffuse low-level
expression across states (for example Gata3) may never win a cluster-level argmax.
A chi-square test compares the state composition between conditions (cell-level, see
the README statistics note).

Input:  results/<run>/adata_annotated.h5ad (from 03_annotate.py)
        results/<run>/adata_raw.h5ad       (from 01_qc.py, for un-scaled expression)
Output: results/<run>/cd4_subtype_composition_test.csv
        results/<run>/adata_cd4_subtypes.h5ad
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

# --- Subset to the CD4 T bucket from step 3 (per-cell CD4/CD8 hard-gated) ---
cd4_mask = adata.obs['cell_type'] == 'CD4 T'
cd4cells = adata[cd4_mask].copy()
print(f'CD4 T subset: {cd4cells.n_obs} cells (from {adata.n_obs} total)')
print(cd4cells.obs['condition'].value_counts())

# --- Rebuild expression from raw counts ---
raw = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
raw = raw[cd4cells.obs_names].copy()
raw.obs['cell_type'] = cd4cells.obs['cell_type'].values

sc.pp.normalize_total(raw, target_sum=1e4)
sc.pp.log1p(raw)

sc.pp.highly_variable_genes(raw, n_top_genes=1500, batch_key='condition', subset=True)
gc.collect()

sc.pp.scale(raw, max_value=10)
sc.tl.pca(raw, n_comps=20)
gc.collect()

sc.pp.neighbors(raw, n_pcs=20)
gc.collect()

sc.tl.leiden(raw, resolution=1.0, key_added='cd4_subcluster', flavor='igraph', n_iterations=2)
sc.tl.umap(raw)

print()
print('Number of CD4 T sub-clusters:', raw.obs['cd4_subcluster'].nunique())
print(raw.obs['cd4_subcluster'].value_counts())

# --- Score each sub-cluster for Naive/Treg/Tfh/Th1/Th2/Th17 markers using un-scaled log-norm expr ---
expr = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
expr = expr[raw.obs_names].copy()
sc.pp.normalize_total(expr, target_sum=1e4)
sc.pp.log1p(expr)
expr.obs['cd4_subcluster'] = raw.obs['cd4_subcluster'].values
expr.obs['condition'] = raw.obs['condition'].values

CD4_STATE_MARKERS = {
    'Naive': ['Sell', 'Ccr7', 'Lef1'],
    'Treg': ['Foxp3', 'Il2ra', 'Ikzf2'],
    'Tfh': ['Cxcr5', 'Bcl6'],
    'Th1': ['Tbx21', 'Ifng'],
    'Th2': ['Gata3', 'Il4'],
    'Th17': ['Rorc', 'Il17a'],
}
available_markers = {k: [g for g in v if g in expr.var_names] for k, v in CD4_STATE_MARKERS.items()}
print()
print('CD4 state markers found in data:')
for k, v in available_markers.items():
    print(f'  {k}: {v}')

for state, genes in available_markers.items():
    if not genes:
        continue
    sc.tl.score_genes(expr, gene_list=genes, score_name=f'score_{state}', random_state=0)

score_cols = [f'score_{s}' for s in available_markers if available_markers[s]]
subcluster_scores = expr.obs.groupby('cd4_subcluster', observed=True)[score_cols].mean()
print()
print('=== Mean CD4 state score per sub-cluster ===')
print(subcluster_scores.round(3))

# Label by argmax across the state scores; a sub-cluster whose best score is still <= 0
# is left 'Unresolved' rather than force-labeled.
def label_cd4_state(row):
    best = row.idxmax()
    if row[best] <= 0:
        return 'Unresolved'
    return best.replace('score_', '')

subcluster_scores['cd4_state'] = subcluster_scores.apply(label_cd4_state, axis=1)
print()
print('=== Sub-cluster -> CD4 state ===')
print(subcluster_scores[['cd4_state']])

raw.obs['cd4_state'] = raw.obs['cd4_subcluster'].map(subcluster_scores['cd4_state']).astype('category')
for state in available_markers:
    if f'score_{state}' in expr.obs.columns:
        raw.obs[f'score_{state}'] = expr.obs[f'score_{state}'].values

# --- Composition by condition ---
counts = pd.crosstab(raw.obs['cd4_state'], raw.obs['condition'])
prop = pd.crosstab(raw.obs['cd4_state'], raw.obs['condition'], normalize='columns') * 100
counts = counts.reindex(columns=config.CONDITIONS)
prop = prop.reindex(columns=config.CONDITIONS)
print()
print('=== CD4 state counts by condition ===')
print(counts)
print()
print('=== CD4 state % within CD4 T cells by condition ===')
print(prop.round(2))

chi2, p_chi2, dof, _ = stats.chi2_contingency(pd.crosstab(raw.obs['condition'], raw.obs['cd4_state']))
composition_test = pd.DataFrame([{'test': 'chi-square (CD4 state x condition)', 'statistic': chi2, 'p_value': p_chi2, 'dof': dof}])
print()
print('=== CD4 state composition test between conditions ===')
print(composition_test.to_string(index=False))
composition_test.to_csv(RESULTS_DIR / 'cd4_subtype_composition_test.csv', index=False)
print(f'\nSaved {RESULTS_DIR / "cd4_subtype_composition_test.csv"}')

raw.write(RESULTS_DIR / 'adata_cd4_subtypes.h5ad')
print('Saved adata_cd4_subtypes.h5ad')

print('\n*** CAVEAT: cell-level test; with one sample per condition it cannot separate a')
print('condition effect from sample-to-sample variability. ***')
