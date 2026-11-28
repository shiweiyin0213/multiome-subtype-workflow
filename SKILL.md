---
name: multiome-subtype-workflow
description: Analyze Cell Ranger or CellBender RNA counts from single-cell, single-nucleus or multiome libraries. Perform per-library QC, doublet and droplet assessment, de novo SCT clustering, marker-based annotation and within-lineage reclustering. Generate an English paper-style report with UMAPs, marker expression and downloadable tables. Supports optional cross-library, atlas and ATAC comparisons.
---

# Discover cell populations from their own RNA

Use the user's computing environment for analysis. Keep counts, cell identifiers, annotation review files and reports in their private project. Run the default discovery workflow one capture at a time. A capture is the droplet loading unit used for doublet estimation. When multiplexing is documented, preserve the donor assignments separately.

## Start a run

From the repository root, on a compute node with the dependencies listed in the README, run:

```bash
python scripts/run_discovery.py \
  --h5 /project/sample/outs/filtered_feature_bc_matrix.h5 \
  --input-kind cellranger --assay whole-cell --sample sample1 \
  --tissue sarcoma --context "Human sarcoma, whole-cell RNA" \
  --panel assets/example_lineage_panels_human_tumor.tsv \
  --out /project/discovery/sample1
```

For a CellBender-corrected, filtered H5 use `--input-kind cellbender`. For nuclei use `--assay nuclei`. Species identification uses the H5 feature metadata and Ensembl identifiers. Use `--species` to supply a documented human or mouse species when the header has no informative species metadata. Confirm tissue from the sample record. The bundled lineage panels cover human tumors and mouse inner ear; for other tissues you can supply a two-column TSV (`lineage`, `gene`). With no suitable panel, the graph and marker rankings still run. Inspect the markers and supply broad names through the review TSV. A small panel may leave a genuine population unnamed. Read its de novo markers before extending the panel.

## From counts to the report

1. **Establish the starting barcodes.** A Cell Ranger filtered matrix contains the vendor's cell calls. A CellBender filtered matrix contains the model's calls and background-corrected counts. Record the choice. To run CellBender itself, supply the matching raw droplet counts and run `remove-background` first. For ARC input, analyze the Gene Expression features and save the barcode identity alongside the library. A filtered matrix alone cannot quantify the empty-droplet background.
2. **Review RNA quality and multiplets.** Record UMI, detected genes, mitochondrial fraction, and the number remaining after each gate. Run scDblFinder on the eligible barcodes from each capture and remove predicted doublets. Inspect the score distribution, exclusions, and per-barcode disposition. Defaults of 200 genes and mitochondrial fraction below 20% are starting settings; record the actual thresholds for each run.
3. **Assess droplets with matched evidence.** For whole cells, supply the same capture's region-tagged GEX BAM or barcode-level nuclear fractions when available. Report the number of evaluable barcodes, empty calls removed, and damage candidates flagged. Nuclear fraction is a whole-cell damage measure. For isolated nuclei use nucleus-appropriate QC. Record any unavailable inputs. Preserve the raw and corrected count provenance.
4. **Cluster and annotate broad lineages.** Fit SCTransform on the retained singlets, select variable genes, run PCA, build a shared nearest-neighbor graph and run Louvain. Place the resulting clusters on UMAP for display. Rank positive RNA markers for each cluster against the other cells in that capture. Examine detection inside and outside, same-cell co-detection of lineage markers, RNA depth and competing lineages. The automatic label is a proposal. Save the reviewer’s label and rationale, including unresolved clusters.
5. **Discover within each reviewed parent lineage.** Start from that lineage’s own count matrix and repeat SCT, variable feature selection, PCA, graph construction and clustering. Examine the resolution table, partition sizes and distinguishing genes against the other cells *within the same parent*. Report weak or technical splits explicitly. In tumors, separate lineage, proliferation, interferon or stress programs, and inferred malignancy. A cluster marker or UMAP position alone does not establish malignancy.
6. **Publish an English report.** Include a cohort and QC accounting, broad UMAP colored by cluster and lineage using identical coordinates, marker dot plots, parent-specific UMAPs and marker tables, method parameters, and an interpretation with limitations. Link the complete positive-marker rankings (up to 50 per group). The subset of genes on a dot plot is selected for readability. Identify what each color, point area and percentage represents.

## Review and rerun

The `--stage` option can run `qc`, `broad`, `subgroups`, `labels`, or `report` separately. For a reviewed analysis, run through `broad`, inspect the outputs, and then continue. Example:

```bash
python scripts/run_discovery.py --stage subgroups --sample sample1 \
  --panel assets/example_lineage_panels_human_tumor.tsv --broad-review broad_review.tsv \
  --out /project/discovery/sample1
python scripts/run_discovery.py --stage labels --sample sample1 \
  --subgroup-review subgroup_review.tsv --out /project/discovery/sample1
python scripts/run_discovery.py --stage report --sample sample1 --out /project/discovery/sample1
```

Broad review TSV columns are `cluster, broad_label, reason` and subgroup review columns are `parent, cluster, subgroup_label, reason` (tab-separated). Retain numeric IDs alongside the proposed and reviewed names. After changing broad labels, rerun `subgroups` so each parent is fitted again with the correct cells. Use `labels` for subgroup naming changes only. The run directory contains `qc/`, `analysis/`, `report/report.html`, the input metadata, and the driver command log.

## Optional follow-up analyses

For reference-free comparisons across captures, resampling stability analyses, marker conservation, or independent clustering algorithms, see [extended modules](references/extended_modules.md). When the user requests a published-reference or ATAC comparison, perform it after the RNA discovery labels have been recorded. Keep its predictions alongside the discovery results. A routine RNA discovery run requires no external reference, network download or cell-label transfer.
