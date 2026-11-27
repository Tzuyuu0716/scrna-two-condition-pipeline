"""
Step 8: CD8 T cell state plots: composition bar chart, UMAP by state, and marker
violin plots (Naive/Tcm/Tem-Teff/Tex).

Input:  results/<run>/adata_cd8.h5ad                     (from 07_cd8_subtyping.py)
        results/<run>/adata_raw.h5ad                     (from 01_qc.py)
        results/<run>/cd8_subtype_composition_test.csv   (from 07_cd8_subtyping.py)
Output: results/<run>/cd8_state_composition.png
        results/<run>/cd8_state_umap.png
        results/<run>/cd8_state_marker_violin.png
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

cd8 = sc.read_h5ad(RESULTS_DIR / 'adata_cd8.h5ad')

expr = sc.read_h5ad(RESULTS_DIR / 'adata_raw.h5ad')
expr = expr[cd8.obs_names].copy()
sc.pp.normalize_total(expr, target_sum=1e4)
sc.pp.log1p(expr)
expr.obs['condition'] = cd8.obs['condition'].values
expr.obs['cd8_state'] = cd8.obs['cd8_state'].values

STATE_ORDER = ['Naive', 'Tcm', 'Tem_Teff', 'Tex', 'Unresolved']
state_order = [s for s in STATE_ORDER if s in cd8.obs['cd8_state'].cat.categories]

# ============================================================
# Composition bar chart, control left / treat right per state.
# Built with explicit .loc indexing so column order cannot silently flip alphabetically.
# ============================================================
composition_test = pd.read_csv(RESULTS_DIR / 'cd8_subtype_composition_test.csv')
chi2_p = composition_test.loc[0, 'p_value']

prop = pd.crosstab(cd8.obs['condition'], cd8.obs['cd8_state'], normalize='index') * 100
prop = prop[state_order]

fig, ax = plt.subplots(figsize=(8, 6))
x = np.arange(len(state_order))
width = 0.35
ctrl_vals = prop.loc[ctrl].values
treat_vals = prop.loc[treat].values
ax.bar(x - width/2, ctrl_vals, width, label=ctrl, color='#4C72B0')
ax.bar(x + width/2, treat_vals, width, label=treat, color='#DD8452')
ax.set_xticks(x)
ax.set_xticklabels(state_order)
ax.set_ylabel('% of CD8 T cells')
ax.set_title(f'CD8 T cell state: {ctrl} vs {treat}\n(chi-square p={chi2_p:.3g})')
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'cd8_state_composition.png', dpi=150)
print(f'Saved {RESULTS_DIR / "cd8_state_composition.png"}')
plt.close()

# ============================================================
# UMAP colored by CD8 state, one panel per condition (control left)
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sc.pl.umap(cd8[cd8.obs['condition'] == ctrl], color='cd8_state', ax=axes[0], show=False,
           title=f'{ctrl} - CD8 T cell states')
sc.pl.umap(cd8[cd8.obs['condition'] == treat], color='cd8_state', ax=axes[1], show=False,
           title=f'{treat} - CD8 T cell states')
plt.tight_layout()
plt.savefig(RESULTS_DIR / 'cd8_state_umap.png', dpi=150)
print(f'Saved {RESULTS_DIR / "cd8_state_umap.png"}')
plt.close()

# ============================================================
# Marker violin plot by CD8 state, one panel per gene (multi_panel=True) so genes at
# different expression magnitudes are not squashed onto a shared y-axis.
# ============================================================
MARKER_GENES = ['Sell', 'Ccr7', 'Cd44', 'Gzmb', 'Prf1', 'Nkg7', 'Pdcd1', 'Tox', 'Lag3', 'Tigit']
MARKER_GENES = [g for g in MARKER_GENES if g in expr.var_names]
expr.obs['cd8_state'] = pd.Categorical(expr.obs['cd8_state'], categories=state_order, ordered=True)
sc.pl.violin(expr, MARKER_GENES, groupby='cd8_state', multi_panel=True, show=False)
plt.savefig(RESULTS_DIR / 'cd8_state_marker_violin.png', dpi=150, bbox_inches='tight')
plt.close()
print(f'Saved {RESULTS_DIR / "cd8_state_marker_violin.png"}')

print('\nAll CD8 subtype plots generated.')
