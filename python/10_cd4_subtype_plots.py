"""
Step 10: CD4 T cell state plots: composition bar chart, UMAP by state, and marker
violin plots (Naive/Treg/Tfh/Th1/Th2/Th17). Mirrors 08_cd8_subtype_plots.py.

Input:  results/<run>/adata_cd4_subtypes.h5ad            (from 09_cd4_subtyping.py)
        results/<run>/adata_raw.h5ad                     (from 01_qc.py)
        results/<run>/cd4_subtype_composition_test.csv   (from 09_cd4_subtyping.py)
Output: results/<run>/cd4_state_composition.png
        results/<run>/cd4_state_umap.png
        results/<run>/cd4_state_marker_violin.png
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

cd4 = sc.read_h5ad(RESULTS_DIR / 'adata_cd4_subtypes.h5ad')

expr = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
expr = expr[cd4.obs_names].copy()
sc.pp.normalize_total(expr, target_sum=1e4)
sc.pp.log1p(expr)
expr.obs['condition'] = cd4.obs['condition'].values
expr.obs['cd4_state'] = cd4.obs['cd4_state'].values

STATE_ORDER = ['Naive', 'Treg', 'Tfh', 'Th1', 'Th2', 'Th17', 'Unresolved']
state_order = [s for s in STATE_ORDER if s in cd4.obs['cd4_state'].cat.categories]

# ============================================================
# Composition bar chart, control left / treat right per state
# ============================================================
composition_test = pd.read_csv(RESULTS_DIR / 'cd4_subtype_composition_test.csv')
chi2_p = composition_test.loc[0, 'p_value']

prop = pd.crosstab(cd4.obs['condition'], cd4.obs['cd4_state'], normalize='index') * 100
prop = prop[state_order]

fig, ax = plt.subplots(figsize=(10, 6))
x = np.arange(len(state_order))
width = 0.35
ctrl_vals = prop.loc[ctrl].values
treat_vals = prop.loc[treat].values
ax.bar(x - width/2, ctrl_vals, width, label=ctrl, color='#4C72B0')
ax.bar(x + width/2, treat_vals, width, label=treat, color='#DD8452')
ax.set_xticks(x)
ax.set_xticklabels(state_order)
ax.set_ylabel('% of CD4 T cells')
ax.set_title(f'CD4 T cell state: {ctrl} vs {treat}\n(chi-square p={chi2_p:.3g})')
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'cd4_state_composition.png', dpi=150)
print(f'Saved {RESULTS_DIR / "cd4_state_composition.png"}')
plt.close()

# ============================================================
# UMAP colored by CD4 state, one panel per condition (control left)
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.umap(cd4[cd4.obs['condition'] == ctrl], color='cd4_state', ax=axes[0], show=False,
           title=f'{ctrl} - CD4 T cell states')
sc.pl.umap(cd4[cd4.obs['condition'] == treat], color='cd4_state', ax=axes[1], show=False,
           title=f'{treat} - CD4 T cell states')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'cd4_state_umap.png', dpi=150)
print(f'Saved {RESULTS_DIR / "cd4_state_umap.png"}')
plt.close()

# ============================================================
# Marker violin plot by CD4 state, one panel per gene (multi_panel=True) so genes at
# different expression magnitudes are not squashed onto a shared y-axis.
# ============================================================
MARKER_GENES = ['Sell', 'Ccr7', 'Lef1', 'Foxp3', 'Il2ra', 'Ikzf2', 'Cxcr5', 'Bcl6',
                 'Tbx21', 'Ifng', 'Gata3', 'Il4', 'Rorc', 'Il17a']
MARKER_GENES = [g for g in MARKER_GENES if g in expr.var_names]
expr.obs['cd4_state'] = pd.Categorical(expr.obs['cd4_state'], categories=state_order, ordered=True)
sc.pl.violin(expr, MARKER_GENES, groupby='cd4_state', multi_panel=True, show=False)
plt.savefig(RESULTS_DIR / 'cd4_state_marker_violin.png', dpi=150, bbox_inches='tight')
plt.close()
print(f'Saved {RESULTS_DIR / "cd4_state_marker_violin.png"}')

print('\nAll CD4 subtype plots generated.')
