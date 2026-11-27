"""
Step 4: Genome-wide differential expression between conditions within one cell type.

No gene panel is presupposed: a Wilcoxon test (sc.tl.rank_genes_groups) is run
across all genes with non-trivial expression in the chosen cell type, treat vs ctrl.
The ranked list can be passed to 05_pathway_enrichment.py.

The cell type defaults to 'CD4 T' and can be changed on the command line:
    python 04_condition_de.py "CD8 T"

Caveat: every test treats individual cells as independent samples, which tests whether
cells differ between the two groups, not whether the condition causes the difference
(see the README statistics note). Treat the list as hypothesis-generating.

Input:  results/<run>/adata_annotated.h5ad (from 03_annotate.py)
        results/<run>/adata_raw.h5ad       (from 01_qc.py)
Output: results/<run>/condition_de_results.csv
"""
import sys
import scanpy as sc
import numpy as np
import pandas as pd

import config

RESULTS_DIR = config.current_run_dir()
ctrl, treat = config.CONDITIONS
CELL_TYPE = sys.argv[1] if len(sys.argv) > 1 else 'CD4 T'

adata = sc.read_h5ad(RESULTS_DIR / 'adata_annotated.h5ad')
sub = adata[adata.obs['cell_type'] == CELL_TYPE].copy()
print(f'{CELL_TYPE} pool: {sub.n_obs} cells')
print(sub.obs['condition'].value_counts())

raw = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
raw = raw[sub.obs_names].copy()
raw.obs['condition'] = sub.obs['condition'].values
sc.pp.normalize_total(raw, target_sum=1e4)
sc.pp.log1p(raw)

# Only test genes with non-trivial expression; ultra-rare genes (detected in a
# handful of cells) produce noisy, uninterpretable fold changes.
sc.pp.filter_genes(raw, min_cells=50)
print(f'Testing {raw.n_vars} genes with >=50 expressing cells')

sc.tl.rank_genes_groups(raw, groupby='condition', groups=[treat], reference=ctrl,
                         method='wilcoxon', pts=True)

de = sc.get.rank_genes_groups_df(raw, group=treat)
de = de.rename(columns={
    'names': 'gene', 'logfoldchanges': f'log2fc_{treat}_vs_{ctrl}', 'pvals': 'p_value',
    'pvals_adj': 'p_adj_fdr', 'pct_nz_group': f'pct_expr_{treat}',
})
# With a specific reference group, scanpy's pts reports only the tested group's
# detection rate; compute the reference group's here.
ctrl_mask = raw.obs['condition'] == ctrl
pct_expr_ctrl = pd.Series(
    np.asarray((raw[ctrl_mask, de['gene']].X > 0).mean(axis=0)).ravel(), index=de['gene'].values,
)
de[f'pct_expr_{ctrl}'] = de['gene'].map(pct_expr_ctrl)
de = de.sort_values('p_adj_fdr').reset_index(drop=True)
de['rank'] = de.index + 1

print(f'\n=== Top 20 genes by adjusted p-value ({treat} vs {ctrl}, {CELL_TYPE}) ===')
print(de.head(20)[['rank', 'gene', f'log2fc_{treat}_vs_{ctrl}', f'pct_expr_{ctrl}',
                   f'pct_expr_{treat}', 'p_value', 'p_adj_fdr']].to_string(index=False))

n_sig = (de['p_adj_fdr'] < 0.05).sum()
print(f'\n{n_sig} / {len(de)} genes significant at FDR < 0.05')

de.to_csv(RESULTS_DIR / 'condition_de_results.csv', index=False)
print(f'\nSaved {RESULTS_DIR / "condition_de_results.csv"}')

print('\n*** CAVEAT: cell-level tests; with one sample per condition they cannot separate')
print('a condition effect from sample-to-sample or batch variability. ***')
