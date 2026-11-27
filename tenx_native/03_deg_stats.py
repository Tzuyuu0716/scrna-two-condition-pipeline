"""
Step 3 (10x-native path): per-cluster marker genes, treat-vs-ctrl differential
expression, and a cluster-composition test between conditions.

Cell Ranger's own DE step (cr-gex-algorithm page) uses "the exact negative binomial
test proposed by the authors of the sSeq method... switching to the fast asymptotic
negative binomial test used in edgeR" for large datasets. Per feature and group it
reports a mean expression (total UMIs for the feature in the group / sum of per-cell
size factors in the group, a ratio-of-sums estimator), a log2 fold-change
(pseudocount 1) and a p-value.

No Python port of sSeq or edgeR exists, so the p-value here is a from-scratch fast
asymptotic negative-binomial Wald test: an NB mean-variance model (Var = mu + phi*mu^2)
with phi estimated per gene by method-of-moments across all cells (not sSeq's per-gene
shrinkage estimator) gives a standard error for each group's mean, followed by a
two-sample z-test. Mean expression and log2FC match the documented formulas; the
p-value is an approximation. BH FDR correction is applied per comparison.

In the treat-vs-ctrl table, group a = treat and group b = ctrl, so a positive log2FC
means higher in treat.

Input:  results_tenx_native/<run>/adata_clustered.h5ad (from 02_cluster.py)
Output: results_tenx_native/<run>/cluster_markers.csv
        results_tenx_native/<run>/<treat>_vs_<ctrl>_deg_stats.csv
        results_tenx_native/<run>/cluster_composition_test.csv
        results_tenx_native/<run>/cluster_composition.png
"""
import sys
from pathlib import Path

import scanpy as sc
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'python'))
import config

RESULTS_DIR = config.current_run_dir(config.PROJECT_DIR / 'results_tenx_native')
ctrl, treat = config.CONDITIONS

adata = sc.read_h5ad(RESULTS_DIR / 'adata_clustered.h5ad')
counts = adata.layers['counts']  # raw UMI counts, pre-normalization
size_factor = adata.obs['size_factor'].to_numpy()

# --- Per-gene NB dispersion, method-of-moments across all cells ---
norm = counts.multiply(1.0 / size_factor[:, None]).tocsc()
gene_mean = np.asarray(norm.mean(axis=0)).ravel()
gene_var = np.asarray(norm.power(2).mean(axis=0)).ravel() - gene_mean ** 2
phi = np.clip((gene_var - gene_mean) / np.maximum(gene_mean, 1e-12) ** 2, 0, None)  # Poisson floor at 0


def nb_group_test(mask_a, mask_b, min_cells=3):
    """Ratio-of-sums mean expression + log2FC (pseudocount 1) + asymptotic NB Wald p-value."""
    n_a, n_b = mask_a.sum(), mask_b.sum()
    if n_a < min_cells or n_b < min_cells:
        return None
    mean_a = np.asarray(counts[mask_a].sum(axis=0)).ravel() / size_factor[mask_a].sum()
    mean_b = np.asarray(counts[mask_b].sum(axis=0)).ravel() / size_factor[mask_b].sum()
    log2fc = np.log2(mean_a + 1) - np.log2(mean_b + 1)
    var_a = (mean_a + phi * mean_a ** 2) / n_a
    var_b = (mean_b + phi * mean_b ** 2) / n_b
    se = np.sqrt(var_a + var_b)
    with np.errstate(invalid='ignore', divide='ignore'):
        z = np.where(se > 0, (mean_a - mean_b) / se, 0.0)
    pval = np.where(se > 0, 2 * stats.norm.sf(np.abs(z)), 1.0)
    return pd.DataFrame({'gene': adata.var_names, 'mean_group_a': mean_a, 'mean_group_b': mean_b,
                          'log2fc': log2fc, 'pval': pval})


# --- Cluster markers: each graphclust cluster vs rest ---
marker_rows = []
for cl in adata.obs['graphclust'].cat.categories:
    mask_cl = (adata.obs['graphclust'] == cl).to_numpy()
    res = nb_group_test(mask_cl, ~mask_cl)
    if res is None:
        continue
    res['cluster'] = cl
    res['p_adj_fdr'] = multipletests(res['pval'], method='fdr_bh')[1]
    marker_rows.append(res.rename(columns={'mean_group_a': 'mean_in_cluster', 'mean_group_b': 'mean_rest'}))
markers = pd.concat(marker_rows, ignore_index=True)
markers = markers.sort_values(['cluster', 'p_adj_fdr'])
markers.to_csv(RESULTS_DIR / 'cluster_markers.csv', index=False)
print(f'Saved cluster_markers.csv ({len(markers)} rows)')
print('\nTop marker per cluster (by p_adj_fdr, log2fc > 0):')
top = markers[markers['log2fc'] > 0].sort_values('p_adj_fdr').groupby('cluster').first()
print(top[['gene', 'log2fc', 'p_adj_fdr']])

# --- Global treat vs ctrl DE (positive log2FC = higher in treat) ---
is_treat = (adata.obs['condition'] == treat).to_numpy()
deg = nb_group_test(is_treat, ~is_treat).rename(columns={
    'mean_group_a': f'mean_{treat}', 'mean_group_b': f'mean_{ctrl}', 'log2fc': f'log2fc_{treat}_vs_{ctrl}'})
deg['p_adj_fdr'] = multipletests(deg['pval'], method='fdr_bh')[1]
deg = deg.sort_values('p_adj_fdr')
deg_file = f'{treat}_vs_{ctrl}_deg_stats.csv'
deg.to_csv(RESULTS_DIR / deg_file, index=False)
print(f'\nSaved {deg_file} ({len(deg)} genes)')
print(f'Significant (FDR<0.05): {(deg["p_adj_fdr"] < 0.05).sum()}')
print(deg.head(10)[['gene', f'log2fc_{treat}_vs_{ctrl}', 'p_adj_fdr']])

# --- Cluster-composition test between conditions (chi-square) ---
ct = pd.crosstab(adata.obs['condition'], adata.obs['graphclust']).reindex(config.CONDITIONS)
chi2, p_chi2, dof, _ = stats.chi2_contingency(ct)
comp = pd.DataFrame({'cluster': ct.columns, f'{ctrl}_n': ct.loc[ctrl].values, f'{treat}_n': ct.loc[treat].values,
                      f'{ctrl}_pct': (ct.loc[ctrl] / ct.loc[ctrl].sum() * 100).values,
                      f'{treat}_pct': (ct.loc[treat] / ct.loc[treat].sum() * 100).values})
comp['chi2_statistic'] = chi2
comp['chi2_p_value'] = p_chi2
comp.to_csv(RESULTS_DIR / 'cluster_composition_test.csv', index=False)
print(f'\nSaved cluster_composition_test.csv (chi-square p={p_chi2:.3g})')

# --- Composition bar plot (control left / treat right) ---
fig, ax = plt.subplots(figsize=(8, 5))
x = np.arange(len(comp))
ax.bar(x - 0.2, comp[f'{ctrl}_pct'], width=0.4, label=ctrl)
ax.bar(x + 0.2, comp[f'{treat}_pct'], width=0.4, label=treat)
ax.set_xticks(x)
ax.set_xticklabels(comp['cluster'])
ax.set_xlabel('Graph-based (Louvain) cluster')
ax.set_ylabel('% of cells')
ax.set_title(f'Cluster composition, {ctrl} vs {treat} (chi-square p={p_chi2:.3g})')
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'cluster_composition.png', dpi=150)
print(f'Saved {RESULTS_DIR / "cluster_composition.png"}')
