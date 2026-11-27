# scrna-two-condition-pipeline

Analysis scripts for a 10x Genomics 5' (gene expression) single-cell RNA-seq dataset that
compares two conditions (`ctrl` vs `treat`), aggregated with `cellranger aggr`. The
reference genome assumed by the marker lists and QC patterns is mouse (GRCm39 style gene
symbols, `mt-` mitochondrial prefix); adapt them for other species.

Three independent paths share the same input and write to separate results folders:

| Path | Folder | Tooling | Purpose |
|---|---|---|---|
| scanpy | `python/` | Python / scanpy | QC + doublets, Leiden clustering, marker-based annotation, CD4/CD8 subtyping, per-cell-type DE, pathway enrichment |
| Seurat | `seurat/` | R / Seurat 5 | LogNormalize + CCA integration, t-SNE, marker-based annotation, CD4 lineage-state subtyping |
| 10x-style | `tenx_native/`, `tenx_cloud/` | Python/scanpy and R/Seurat | Re-implementations of 10x Genomics' own secondary analysis (Cell Ranger algorithm) and Cloud Analysis "Combine Samples" (SCTransform + Harmony) |

## Install

Python (system or virtualenv):

```bash
pip install -r requirements.txt
```

R, in a conda environment:

```bash
conda create -n r-seurat -c conda-forge -c bioconda r-base r-seurat
conda install -n r-seurat -c conda-forge r-hdf5r r-harmony
conda install -n r-seurat -c conda-forge -c bioconda bioconductor-glmgampoi
```

`r-hdf5r` is needed by `Read10X_h5()`, `r-harmony` and `bioconductor-glmgampoi` by
`tenx_cloud/`. The external `scrublet` PyPI package is not needed (scanpy's built-in
`sc.pp.scrublet` only needs `scikit-image`).

## Data

Place the `cellranger aggr` output at `data/filtered_feature_bc_matrix.h5`, or point the
`SCRNA_DATA` environment variable at it. `data/` is git-ignored.

## Configuration

- `python/config.py` (also used by `tenx_native/`), `seurat/config.R`, `tenx_cloud/config.R`:
  condition labels and their plotting order (`CONDITIONS`), the barcode-suffix to condition
  map (`BARCODE_SUFFIX_TO_CONDITION`), and the data path.
- **Verify the suffix map.** `cellranger aggr` appends `-1`, `-2`, ... to barcodes in the
  row order of your `aggregation.csv`. Edit the map in each config to match your own file.

## Run

Each path's first script starts a dated run folder (`results/YYYY-MM-DD`, with `_2`, `_3`
suffixes for repeats) and records it in `.current_run`; later scripts follow that pointer.

scanpy (`python/`; run from that folder or by path):

```bash
python 01_qc.py                  # QC metrics, doublet flags
python 02_cluster.py             # filter, PCA, Leiden, UMAP, t-SNE
python 03_annotate.py            # marker-based cell types + CD4/CD8 hard gate
python 04_condition_de.py        # genome-wide ctrl vs treat DE in one cell type (default "CD4 T")
python 05_pathway_enrichment.py  # Enrichr GO/KEGG/Reactome (needs internet)
python 06_qc_condition_comparison.py
python 07_cd8_subtyping.py
python 08_cd8_subtype_plots.py
python 09_cd4_subtyping.py
python 10_cd4_subtype_plots.py
```

Steps 04-10 only read earlier checkpoints, so they can be rerun independently after 03.

Seurat (`seurat/`, results in `results_r/`):

```bash
conda run -n r-seurat Rscript seurat/00_setup_check.R   # optional smoke test
conda run -n r-seurat Rscript seurat/01_qc.R
conda run -n r-seurat Rscript seurat/02_cluster.R
conda run -n r-seurat Rscript seurat/03_annotate.R
conda run -n r-seurat Rscript seurat/04_cd4_subtyping.R
```

10x-style paths (results in `results_tenx_native/` and `results_tenx_cloud/`):

```bash
python tenx_native/01_load.py && python tenx_native/02_cluster.py && python tenx_native/03_deg_stats.py
conda run -n r-seurat Rscript tenx_cloud/01_load.R
conda run -n r-seurat Rscript tenx_cloud/02_sct_harmony_cluster.R
conda run -n r-seurat Rscript tenx_cloud/03_deg_stats.R
```

Long runs are better launched detached (`setsid nohup ... &`) and polled, especially in
WSL, where long foreground commands can be killed.

## Statistics caveat

All tests here treat individual cells as independent samples. With one sample per
condition, a significant result means the two samples differ, not that the condition
caused the difference: sample-to-sample variability and batch effects between the two
10x runs cannot be separated from a condition effect. Cell-level p-values are
pseudoreplicated. Condition-level inference needs multiple biological replicates per
condition and pseudobulk (or mixed-effects) statistics; treat the outputs here as
hypothesis-generating.

## License

MIT, see `LICENSE`.
