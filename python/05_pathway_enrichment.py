"""
Step 5: Pathway enrichment on the condition DE gene list from 04_condition_de.py.

Genes that are significant (FDR < 0.05) with |log2FC| > 0.25 are split into up- and
down-regulated sets and tested against GO/KEGG/Reactome via Enrichr (gseapy), so
enriched pathways surface without presupposing any. Requires internet access.

The same cell-level caveat as 04_condition_de.py applies.

Input:  results/<run>/condition_de_results.csv (from 04_condition_de.py)
Output: results/<run>/pathway_enrichment_results.csv
        results/<run>/pathway_enrichment.png
"""
import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config

RESULTS_DIR = config.current_run_dir()
ctrl, treat = config.CONDITIONS

de = pd.read_csv(RESULTS_DIR / 'condition_de_results.csv')
lfc_col = f'log2fc_{treat}_vs_{ctrl}'

# Require both statistical significance and a non-trivial effect size: many genes pass
# FDR < 0.05 alone with fold changes too small to interpret at the pathway level.
sig = de[(de['p_adj_fdr'] < 0.05) & (de[lfc_col].abs() > 0.25)]
up = sig[sig[lfc_col] > 0]['gene'].tolist()
down = sig[sig[lfc_col] < 0]['gene'].tolist()
print(f'Significant + |log2FC|>0.25: {len(sig)} genes ({len(up)} up in {treat}, {len(down)} down in {treat})')

GENE_SETS = ['GO_Biological_Process_2023', 'KEGG_2019_Mouse', 'Reactome_2022']
enrich_results = []

for direction, genes in [(f'up_in_{treat}', up), (f'down_in_{treat}', down)]:
    if len(genes) < 5:
        print(f'Skipping {direction}: too few genes ({len(genes)})')
        continue
    try:
        enr = gp.enrichr(gene_list=genes, gene_sets=GENE_SETS, organism='mouse', outdir=None)
        res = enr.results.copy()
        res['direction'] = direction
        enrich_results.append(res)
        print(f'\n=== Top 10 enriched terms, {direction} (n={len(genes)} genes) ===')
        print(res.sort_values('Adjusted P-value').head(10)[['Gene_set', 'Term', 'Overlap', 'Adjusted P-value']].to_string(index=False))
    except Exception as e:
        print(f'Enrichr call failed for {direction}: {e}')

if enrich_results:
    enrich_df = pd.concat(enrich_results, ignore_index=True)
    enrich_df.to_csv(RESULTS_DIR / 'pathway_enrichment_results.csv', index=False)
    print(f'\nSaved {RESULTS_DIR / "pathway_enrichment_results.csv"}')

    # Plot the top 15 terms by adjusted p-value. KEGG's pathogen/disease-named pathways
    # (Measles, Influenza A, ...) are defined around shared immune-signaling gene
    # modules; the enrichment is correct but the names read as misleading, so they are
    # left out of the plot only. The CSV keeps every term.
    KEGG_DISEASE_NAME_DENYLIST = [
        'Measles', 'Influenza A', 'Hepatitis', 'Tuberculosis', 'Herpes', 'COVID-19',
        'Human papillomavirus', 'Human immunodeficiency virus', 'Human T-cell leukemia',
        'Human cytomegalovirus', 'Epstein-Barr virus', 'Coronavirus', 'Malaria', 'Legionellosis',
        'Salmonella', 'Toxoplasmosis', 'Chagas', 'Leishmaniasis', 'Pertussis', 'Shigellosis',
    ]
    plot_pool = enrich_df[~(
        (enrich_df['Gene_set'] == 'KEGG_2019_Mouse') &
        enrich_df['Term'].str.contains('|'.join(KEGG_DISEASE_NAME_DENYLIST), case=False, regex=True)
    )]
    top = plot_pool.sort_values('Adjusted P-value').head(15).iloc[::-1]
    labels = [t[:60] + (' (' + gs.replace('_2023', '').replace('_2019', '').replace('_2022', '') + ')')
              for t, gs in zip(top['Term'], top['Gene_set'])]
    fig, ax = plt.subplots(figsize=(14, 8))
    colors = ['#DD8452' if d == f'up_in_{treat}' else '#4C72B0' for d in top['direction']]
    ax.barh(labels, -np.log10(top['Adjusted P-value'].clip(lower=1e-300)), color=colors)
    ax.set_xlabel('-log10(adjusted p-value)')
    ax.set_title(f'Top enriched pathways: {treat} vs {ctrl}\n(orange = up in {treat}, blue = down in {treat})')
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / 'pathway_enrichment.png', dpi=150)
    print(f'Saved {RESULTS_DIR / "pathway_enrichment.png"}')
else:
    print('No enrichment results to plot.')
