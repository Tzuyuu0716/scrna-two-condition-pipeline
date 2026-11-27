"""
Step 6: Compare per-cell sequencing depth and QC metrics between conditions.

A systematic difference in UMI counts, genes detected or %mito between the two
conditions (for example from separate 10x runs) is a technical confound for any
downstream expression comparison. This script tests it with Mann-Whitney U on
the pre-filter QC metrics, for all cells and for one cell type (default 'CD4 T';
pass another name as the first command-line argument).

It only uses what is embedded in the count matrix (UMI counts, genes detected,
%mito per cell). Cell Ranger's per-sample metrics_summary.csv (mapping rate,
sequencing saturation, valid barcode rate) is not available from the aggregated
.h5, so upstream sequencing QC is not assessed.

Input:  results/<run>/adata_raw.h5ad       (from 01_qc.py, pre-filter QC metrics)
        results/<run>/adata_annotated.h5ad (from 03_annotate.py, for cell_type)
Output: results/<run>/qc_condition_comparison.csv
        results/<run>/qc_condition_comparison.png
"""
import sys
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config

RESULTS_DIR = config.current_run_dir()
ctrl, treat = config.CONDITIONS
CELL_TYPE = sys.argv[1] if len(sys.argv) > 1 else 'CD4 T'

raw = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
annotated = sc.read_h5ad(RESULTS_DIR / 'adata_annotated.h5ad')
ct_cells = annotated.obs[annotated.obs['cell_type'] == CELL_TYPE].index
raw_ct = raw[raw.obs_names.isin(ct_cells)]

QC_METRICS = ['total_counts', 'n_genes_by_counts', 'pct_counts_mt']
rows = []


def compare(adata, scope, label):
    print(f'=== {ctrl} vs {treat}: per-cell QC metrics, {label} ===')
    for metric in QC_METRICS:
        ctrl_vals = adata.obs.loc[adata.obs['condition'] == ctrl, metric].values
        treat_vals = adata.obs.loc[adata.obs['condition'] == treat, metric].values
        _, p = stats.mannwhitneyu(ctrl_vals, treat_vals, alternative='two-sided')
        rows.append({'scope': scope, 'metric': metric,
                     f'median_{ctrl}': np.median(ctrl_vals), f'median_{treat}': np.median(treat_vals),
                     f'mean_{ctrl}': ctrl_vals.mean(), f'mean_{treat}': treat_vals.mean(), 'p_value': p})
        print(f'{metric}: {ctrl} median={np.median(ctrl_vals):.1f}, {treat} median={np.median(treat_vals):.1f}, '
              f'{ctrl} mean={ctrl_vals.mean():.1f}, {treat} mean={treat_vals.mean():.1f}, p={p:.4g}')
    print()


compare(raw, 'all_cells_prefilter', 'ALL cells pre-filter')
compare(raw_ct, CELL_TYPE.replace(' ', '_'), f'{CELL_TYPE} only')

qc_df = pd.DataFrame(rows)
qc_df.to_csv(RESULTS_DIR / 'qc_condition_comparison.csv', index=False)
print(f'Saved {RESULTS_DIR / "qc_condition_comparison.csv"}')

# --- Plots ---
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
for ax, metric in zip(axes, QC_METRICS):
    ctrl_vals = raw.obs.loc[raw.obs['condition'] == ctrl, metric].values
    treat_vals = raw.obs.loc[raw.obs['condition'] == treat, metric].values
    ax.violinplot([ctrl_vals, treat_vals], showmedians=True)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([ctrl, treat])
    ax.set_title(metric)
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'qc_condition_comparison.png', dpi=150)
print(f'Saved {RESULTS_DIR / "qc_condition_comparison.png"}')
