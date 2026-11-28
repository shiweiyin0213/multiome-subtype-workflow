# Single-cell RNA discovery

A reusable skill for three tasks: per-capture quality control, broad cell-type annotation, and subgroup discovery within each broad lineage. The default workflow discovers groups from the user's own RNA counts and generates an English report. It supports single cells, isolated nuclei and the RNA component of multiome data.

```bash
python scripts/run_dataset.py --input /data/sample/outs/filtered_feature_bc_matrix.h5 \
  --input-kind cellranger --assay whole-cell --sample library1 --out /project/discovery
```

Open **index.html**. Use `--input` for a 10x H5, Matrix Market directory, gene-by-cell CSV/TSV, AnnData H5AD, or Seurat/SingleCellExperiment RDS containing raw RNA counts. Use `--libraries` for multiple captures. For CellBender corrected counts use `--input-kind cellbender`. For other sources specify the platform and count unit from the experiment record. [Input formats, methodology and annotation review](SKILL.md).

| Decision | Evidence in the report |
|---|---|
| Which cells passed QC? | An accounting per capture and per barcode, RNA complexity and mitochondrial measurements, applicable doublet and droplet assessments, exclusion reasons. |
| Which broad types are present? | Data-derived clusters, UMAPs, marker expression and co-detection, competing identities, automated proposals and an editable review table. |
| Which finer groups are supported? | A fresh fit within each parent, local UMAPs, resolution sensitivity, within-parent positive markers and a supported, unsupported or insufficient-data result. |

Known UMI counts use SCT. Conventional read counts use log normalization. Human and mouse have small starter panels of common lineages. The analyst can supply a custom marker panel for any tissue or organism. Unknown populations retain their observed markers and an unresolved identity. After the RNA fits, CellTypist and SingleR annotate retained profiles using compatible references. The default human CellTypist model covers immune compartments. SingleR checks broad human or mouse identities. Install the matching environments or select `--annotations none` for an expression-only run. [Setup, model scope and interpretation](references/automatic_annotation.md).

The report starts with barcode filtering, RNA quality distributions, depth–complexity and mitochondrial plots, and available doublet and droplet diagnostics. It includes ranked-marker heatmaps for broad clusters and evaluable within-lineage partitions, side-by-side reference calls by RNA cluster, and per-barcode scores and abstentions. Each RNA overview pairs the UMAP with population counts and a grouped marker dot plot. Positive-marker tables link the displayed genes to their expression, detection and rank. Each fitted lineage has a local figure, and the report distinguishes supported splits from diagnostic graph groups. Figures are embedded and available as PDF beside downloadable tables. Full positive-marker rankings include up to 50 genes per contrast. Each figure provides representative genes and the reason for their selection. New biological types require further evidence beyond a single library.

## Environment

Use Python 3 with numpy, scipy, pandas, h5py, matplotlib, and anndata for H5AD. Use R with Seurat 5, sctransform, glmGamPoi, Matrix, hdf5r and SingleCellExperiment. Droplet UMI doublet assessment uses scDblFinder, xgboost and BiocParallel. Whole-cell nuclear-fraction analysis optionally uses DropletQC and a matched indexed RNA BAM. Optional raw-droplet diagnostics use DropletUtils.

Run `python scripts/run_dataset.py --help` for dataset inputs and `python scripts/run_discovery.py --help` for staged runs. Keep source data and reports in private project space. [MIT license](LICENSE)

## Try it with simulated data

Run `python examples/make_synthetic_counts.py --out demo`. The resulting H5AD contains two simulated captures with known groups. Ground truth is kept in a separate TSV and is never read by the workflow.

```bash
python scripts/run_dataset.py --input demo/cohort.h5ad --layer counts \
  --barcode-field raw_barcode --capture-field library_id --assay whole-cell \
  --platform plate --count-unit reads --min-features 50 --out demo/report
```

The small synthetic gene universe motivates the lower feature cutoff in this example. Use the QC distributions of actual samples to review thresholds. The included tests also exercise missing mitochondrial annotations, transformed input rejection, raw-count RDS conversion, group ambiguity, sparse marker statistics and subgroup resampling.
