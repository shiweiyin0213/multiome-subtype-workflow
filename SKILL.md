---
name: multiome-subtype-workflow
description: Perform RNA quality control, de novo broad cell-type annotation, and within-lineage subgroup discovery on single-cell or single-nucleus count datasets. Accepts Cell Ranger, CellBender, Matrix Market, AnnData and raw-count Seurat or SingleCellExperiment inputs. Adds CellTypist and SingleR reference annotations and produces English reports with QC plots, UMAPs, marker dot plots, heatmaps and ranked genes.
---

# Single-cell RNA discovery

Deliver three results for each capture: the cells retained by QC, broad cell identities with expression evidence, and the finer groups distinguishable within each reviewed parent. Keep counts, barcodes and reports in the user's private project. The default run fits the user's own RNA graphs, then compares the resulting identities with CellTypist and SingleR. Install the reference software and select a model appropriate to the species and tissue. See [reference annotation, setup and interpretation](references/automatic_annotation.md).

## Establish the inputs

Identify capture, preparation, count unit and platform from experiment metadata. A capture, a donor and a condition may represent different units. Use physical captures for droplet doublet estimation. Preserve the original barcode and library identity. For public datasets, record the accession and count layer.

| Input | How to use it |
|---|---|
| Called Cell Ranger or CellBender H5 | Specify `--input-kind cellranger` or `cellbender`. CellBender correction itself needs a matched unfiltered droplet matrix upstream. |
| CSV/TSV raw counts | Supply a gene-by-cell table (optionally gzipped). For pooled tables use a barcode-keyed metadata TSV and capture field. |
| Matrix Market | Pass the directory containing matrix, features/genes and barcodes. Gzipped inputs are accepted. |
| AnnData | Supply the documented raw counts using `--layer counts`, `X` or `raw.X`. Use `--barcode-field` for original barcodes and `--gene-symbol-field` to select gene symbols. |
| Seurat or SingleCellExperiment | Pass the RDS with raw counts. The converter preserves the cell order. |
| Multiple libraries | Use `--capture-field` on cell metadata, or `--libraries` with a TSV of sample and input paths. Each capture receives its own QC and report. |
| Scaled or normalized expression only | Request the corresponding raw counts for this workflow. Sequencing depth and raw-count doublet assessment cannot be reconstructed from scaled expression. |

Automated species checks use genome and feature metadata. For other organisms supply the documented species and, where available, mitochondrial gene identifiers. Common human and mouse lineages have starter panels. A user-supplied marker TSV (`lineage` and `gene`) can cover any tissue, organism or lineage. With no suitable panel, retain the graph groups and their highest-ranked genes for review. Do not assign a species from gene capitalization or assign missing mitochondrial measurements a value of zero.

## Run

```bash
python scripts/run_dataset.py --input /project/lib/outs/filtered_feature_bc_matrix.h5 \
  --input-kind cellranger --sample library1 --assay whole-cell --out /project/discovery
```

```bash
python scripts/run_dataset.py --input /project/study.h5ad --layer counts \
  --capture-field library_id --assay whole-cell --platform droplet --count-unit umi \
  --panel /project/lineage_markers.tsv --out /project/discovery
```

For a manifest, the required columns are `sample` and `input`. Optional columns include `assay`, `input_kind`, `platform`, `count_unit`, `species`, `panel`, `layer`, and `capture_field`. Relative input and panel paths resolve alongside the manifest.

## The three analytical decisions

1. **Quality control.** Give starting and retained counts per capture and each exclusion reason. Inspect feature count and mitochondrial distributions before accepting the configurable starting gates (200 genes and below 20% mitochondrial RNA if measurable). Estimate doublets for droplet UMI captures. For whole cells with matching nuclear-fraction evidence, assess residual empty droplets and flag possible damage. Distinguish upstream cell calling, ambient RNA correction, multiplet filtering and possible damage. For a technology where a test is inapplicable, say so.
2. **Broad identity.** For known UMI counts fit SCT followed by variable features, PCA, shared nearest neighbors and Louvain. For conventional read counts or unknown units fit log normalization, variable features, scaling and PCA. Inspect resolution sensitivity. Rank positive markers against all other cells in that library and check same-cell co-detection, detection in competing lineages, RNA quality and depth. Record the proposed and reviewed identity, supporting genes and conflicting evidence. Preserve ambiguous groups for review.
3. **Within-parent identity.** Start again with the reviewed parent's count matrix. Refit normalization, select within-parent variable genes, run PCA, build a new graph and compare resolutions. Contrast the candidate group's RNA with the other cells in its own parent. Record size, distinguishing genes and resolution agreement. By default, also resample 80% of the parent ten times in its own PCA space, rebuild neighbors and recluster. Report median ARI and per-cluster best-match Jaccard with the fit; the default support cutoffs are 0.70 and 0.60 respectively. Examine depth, mitochondrial/ribosomal expression and damage before attributing a split to cell identity. Assess recurrence in independent libraries when available. Retain a single parent when an informative split is unsupported.

## Review and deliver

Open `index.html` for the capture reports. Inspect the per-barcode QC flow and distributions, depth–complexity and mitochondrial scatterplots, and available doublet and empty-droplet evidence. Use the broad and local ranked-marker heatmaps with their underlying expression matrices. Examine the two reference UMAPs, cluster-wise predicted-label distributions, score definitions, scope and per-barcode calls. An unresolved tissue population can receive a closest healthy reference label while its working identity remains unresolved. An English report includes QC, a broad identity UMAP paired with its population composition and marker expression, per-parent plates pairing local groups with within-lineage marker evidence, methods and downloadable tables. For each plate export the counts, displayed genes and underlying dot values. Color shows gene-wise relative expression and dot area shows detection. Preserve native embedding coordinates and include unresolved identities. Keep failed local splits labeled as diagnostic graph groups. State dot-size and color scales. Keep up to 50 qualifying positive genes per contrast, with rank, fold change, detection inside and outside, and adjusted P. A cell-level P value from cells in a fitted cluster does not establish replication across individuals.

For staged review, inspect `analysis/broad_annotations.tsv`, `broad_panel_evidence.tsv` and `broad_markers.tsv`. Record broad revisions in a TSV with `cluster`, `broad_label`, `reason`. Subgroup revisions use `parent`, `cluster`, `subgroup_label`, `reason`. Keep the original proposals. Changing a broad identity changes the cells eligible for the corresponding local fits.

```bash
python scripts/run_discovery.py --stage subgroups --sample library1 --out /project/discovery --broad-review broad_review.tsv
python scripts/run_discovery.py --stage labels --sample library1 --out /project/discovery --subgroup-review subgroup_review.tsv
python scripts/run_discovery.py --stage annotate --sample library1 --out /project/discovery --annotations both
python scripts/run_discovery.py --stage report --sample library1 --out /project/discovery
```

Record the revision, inputs, parameters, capture IDs and command logs with the outputs. Report how many graph clusters received each label and distinguish a reproducible marker-defined subtype from a provisional expression program.
