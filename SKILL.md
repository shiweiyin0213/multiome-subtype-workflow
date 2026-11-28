---
name: multiome-subtype-workflow
description: "Find and validate cell types and subtypes in single-cell or single-nucleus RNA and 10x multiome data. Use for species detection and published reference selection, ambient RNA and QC, broad-class annotation, stability-tested subtype clustering, cross-group marker discovery, independent atlas comparisons and same-nucleus ATAC evidence. Includes analysis figures and reports."
---

# Multiome subtype workflow

A workflow for answering "what cell types / subtypes are in my data, are they real, are they new?" in any tissue.
It encodes rules that matter more than any single tool: discover in your own data before reading the literature,
never integrate across the groups you want to compare, demand stability and recurrence, measure in deep cells,
run a positive control before trusting a negative result, and report every version you tried.

Read `references/decision_rules.md` before running anything (all thresholds and why), and `references/lessons.md`
before interpreting results. Do not put the user's data, results or sample names into any skill, memory or shared file.

## Modules (run in order; each writes tables the next one reads)

| # | Module | Script(s) | Where |
|---|---|---|---|
| 0 | Ambient RNA, per-library QC, integration for broad classes | `cluster/prepare_cellbender_input.py`, external CellBender command, `cluster/qc_library.R`, `cluster/integrate_broad.R` | HPC |
| 1 | Depth audit and broad classes | `broad_classes.py` | HPC or local |
| 1→2 | Cohort for subtype work | `select_cohort.py build` | local |
| 2 | Per-group stability clustering + merge rule | `run_clustering.py` | local / HPC |
| 3 | Two-level markers, cross-group panels, programme scores, shape tests | `run_markers.py` | local |
| 4 | Independent checks | `select_cohort.py export` → `validate.R` | local R |
| 5 | Comparison with published types, grading | `compare_reference.py` (+ `validate.R` with reference cells) | local |
| 6 | Same-nucleus ATAC programme tests | `atac_gene_activity.py` (HPC), `atac_programme_tests.py` (local) | HPC + local |
| 7 | Figures | `figures.py` (import) | local |
| 8 | Report | `assets/report_template.md` → `build_report.py` | local |

Run commands from the appropriate repository directory (the commands below assume `scripts/`,
or `scripts/cluster/` for module 0). Use a project work/scratch directory for analysis outputs.

## Before starting: ask, don't assume
Inspect each library's 10x H5 and save a reference plan. Supply the sample's actual tissue or histology.
Add a lineage argument only when checking a previously established lineage. For example, from `scripts/`:

```bash
python select_references.py --h5 /path/outs/filtered_feature_bc_matrix.h5 \
    --tissue sarcoma --lineage T --lineage NK --out "$WORK/reference_plan.json"
```

This reads only RNA feature metadata. The JSON records the assembly, Ensembl ID evidence, selected accessions and
their scope. Use `--species human` or `mouse` for an independently confirmed species when metadata are missing.
Separate mixed-species inputs before QC. For other tumors, supply `--context tumor` along with the tissue.
An empty reference list means the versioned catalog has no applicable entry. Select an appropriate published atlas
or leave the comparison unassessed. Read the plan before downloading references. Retain original discovery
labels and report unknown calls, coverage and held-out reference performance when mapping.

Ask the user (one question at a time, plain language) only what the data cannot tell you:
1. What is the replicate unit to cluster separately (age, donor, condition)? Never integrate across it for subtypes.
2. Which published atlases / papers should the groups be compared with afterwards, and which genes define their labels
   (these are excluded from discovery)?
3. Where do raw files live (cluster paths), and where may outputs go (a work/scratch path, never home)?
4. Is there ATAC in the same nuclei (10x multiome fragments)?
Then state the plan as a short table and start.

## Environments
- Python (local): `scanpy anndata leidenalg python-igraph scikit-misc scikit-learn statsmodels diptest h5py`
  plus `pandoc python-docx beautifulsoup4` for the report. Create a dedicated env; do not install into a shared one.
- R (local): `MetaNeighbor SingleR scuttle SummarizedExperiment SingleCellExperiment data.table mclust`;
  optional `scrattch.hicat` (GitHub AllenInstitute/scrattch.hicat).
- HPC: CellBender 0.4.0 container (apptainer), R with `Seurat scCustomize scDblFinder DropletQC glmGamPoi`,
  python with `numpy pandas scipy h5py` for the ATAC counter. Put `module load` lines and partitions in the sbatch
  headers the user's cluster expects; ask for their usual header once.

## Module 0 - ambient RNA and QC (HPC)
```bash
# Run on a scheduler allocation or container suitable for your CellBender version.
python prepare_cellbender_input.py /path/outs "$WORK/SAMPLE/cellbender" SAMPLE
# Run CellBender remove-background on the prepared RNA H5 file (see CellBender docs).
# Supply its filtered output path to --h5 below; a site-specific Slurm script is not bundled.
Rscript qc_library.R --h5 $WORK/SAMPLE/cellbender/cellbender_filtered.h5 --sample SAMPLE --out $WORK/SAMPLE/qc \
        --max-mt 10
Rscript integrate_broad.R --samples samples.tsv --out $WORK/integration --task SAMPLE   # one per library
Rscript integrate_broad.R --samples samples.tsv --out $WORK/integration --task joint
```
Check after each step: CellBender report converged; qc_summary.tsv per library (how many removed and why);
`barcode_filter_audit.tsv.gz` reasons table. Tell the user these counts before moving on.
When only a 10x filtered H5 is available, begin at RNA QC with `--input-kind 10x` and record that ambient
correction could not be assessed. QC calls the shared species detector with `python3`; use `--python` for another
interpreter with h5py. It writes `species.json`. Choose marker symbols and panels for the resolved species and tissue.

## Module 1 - depth audit and broad classes
```bash
python broad_classes.py --pca integration/pca.tsv.gz --meta integration/meta_umap.tsv.gz --counts-dir integration \
       --reference-plan "$WORK/reference_plan.json" --out broad/
```
Read `depth_neighbours.tsv` first. If any clumping ratio is well above 1, the sweep-vs-floor verdicts decide which
clusters are real; `depth_defined` clusters are not cell types. Report lineage calls with their evidence tier.
Check `panel_coverage.tsv` for the number of requested genes found per lineage. Example panels cover human tumor
microenvironment lineages and mouse inner ear. Supply `--panels lineage_panels.tsv` to override them or handle
another tissue. A broad-cluster assignment is a candidate parent lineage; check lineage-specific gene coexpression
before comparing a subset with a single-lineage atlas. For unresolved cells, start with a whole-tissue atlas.

## Module 1→2 - cohort
```bash
python select_cohort.py build --counts-dir integration --broad broad/broad_labels.tsv --lineage <Lineage> \
       --group-map sample_to_group.tsv --min-umi 3000 --max-mt 5 --out cohort.h5ad [--keep-cells identity_ok.txt]
```
Use a stricter, published per-nucleus QC for the subtype cohort if one exists for the tissue, and cite it.
If the target cells could come from more than one origin, add an identity check (reference mapping / signature) and
pass the cells that pass it with `--keep-cells`.

## Module 2 - stability clustering
```bash
python run_clustering.py --h5ad cohort.h5ad --group-col group --out clus/ --exclude-genes published_label_genes.txt
```
`sweep.tsv` shows ARI / Jaccard per resolution; `chosen_by = fallback_highest_ARI` means NO stable structure in that
group. `merges.txt` lists merges; `de_pairs_final.tsv` the DE counts that kept groups apart.

## Module 3 - markers, panels, shape
1. Make `labels.tsv` (cell, group, label = group:cluster) from `clus/clusters.tsv`; run `run_markers.py`.
2. Read `cross_group_match.tsv` and `auto_names.tsv`; give matching clusters one name in every group (name by marker
   rule, e.g. the top two conserved genes); rerun `run_markers.py` with the harmonised labels.
3. `shape_tests.tsv`: bimodal = discrete split; unimodal = graded or unresolved. Compare levels: a strong first split
   that is bimodal next to a unimodal second level is a common and important pattern.
```bash
python run_markers.py --h5ad cohort.h5ad --labels labels.tsv --out mk/ --exclude-genes published_label_genes.txt
```

## Module 4 - independent checks
```bash
python select_cohort.py export --h5ad cohort.h5ad --labels labels.tsv --out r_in/
Rscript validate.R --in r_in --out r_out --steps metaneighbor[,hicat,singler] --panels mk/panels.tsv \
        --exclude-genes published_label_genes.txt [--ref-dir ref_in --ref-label-col origin]
```

## Module 5 - published types
Compare only now. Run MetaNeighbor between our labels and (a) unsupervised clusters of the reference / adult cells
(label-free, primary) and (b) published labels with label genes removed (label-based). Put both AUROC tables in long
form (group, label, ref_type, auroc) and grade:
```bash
python compare_reference.py grade --label-free lf.tsv --label-based lb.tsv --out grades.tsv
python compare_reference.py enrich --markers mk/markers.tsv --reference paper_markers.tsv --universe genes.txt --out enrich.tsv
```
Then read each paper (the PDF, not memory) and fill the "reported before?" column.

For a per-cell check against a selected atlas, save one linear expression profile per reference donor and author
label. The TSV has columns `donor`, `label`, `n_cells` and gene symbols; expression values are mean per-cell CP10k.

```bash
python map_atlas_profiles.py --query raw.h5ad --profiles donor_profiles.tsv.gz --out mapping/
```

Supply untransformed query RNA counts in `X`. Optional `--label-map` (TSV with `label`, `family`) groups subtypes
into broad lineages; `--exclude-genes` removes discovery markers to test their influence. The nearest label and
runner-up gap describe relative agreement in the available reference. Hold out entire reference donors when
checking acceptance rules, corroborate the parent lineage, and retain `unknown` for weak or unsupported calls.
Report counts for every original label including unknown, with the cells used as denominator.

## Module 6 - ATAC in the same nuclei
1. Write `contrasts.tsv` first (see the script docstring): one positive control (the strongest RNA split) and the tests.
2. On the HPC: `python atac_gene_activity.py --cells cells.tsv --libraries libraries.tsv --gtf genes.gtf.gz --out $WORK/atac`
   (cells.tsv: cell, library, barcode; libraries.tsv: library, fragments, metrics). Check the printed TSS enrichment.
   Before the real run, dry-run the counter on a small mock (a GTF with a few genes, a few hundred fragments) and
   recount by brute force; a mismatch is a bug, not noise.
3. Locally: `python atac_programme_tests.py --counts atac/ --rna-scores mk/rna_programme_scores.tsv --panels mk/panels.tsv --contrasts contrasts.tsv --out atac_tests/`
4. Read `interpretation.txt`. Positive control failed → negative results are uninformative. Report all windows and
   panel versions; gene-body signal = transcription-linked accessibility.

## Module 7 - figures
Load the `figure-style` skill if present, then in python: `import figures as F; F.set_style("cell")` (or "nature").
Build each figure with `F.layout("AB;CD", width="double", height_mm=...)` and the panel helpers
(`sweep_panel`, `embedding_panel`, `dotplot_panel`, `heatmap_panel`, `continuity_panel`, `depth_audit_panel`,
`workflow_panel`). Use one `F.palette(labels)` dict for the whole paper. Look at every figure before using it.
Typical set: Fig 1 workflow with software badges; Fig 2 groups (UMAP per group + hierarchy + dotplot);
Fig 3 reproducibility (stability, cross-group AUROC, co-clustering, other algorithms, reference mapping);
Fig 4 comparison with published types (graded links); Fig 5 ATAC (positive control, test, continuity);
supplementary: depth audit, cohort, panels, candidates, coverage tracks.

## Module 8 - report
Copy `assets/report_template.md`, fill it from the saved tables (copy numbers, never retype), insert figures with
`::: figure Figure N | path` blocks, then:
```bash
python build_report.py --md report.md --out report/ --stem <name>
```
Fix every ERROR (missing image, duplicate image in two slots, non-sequential numbering) and read every warning; open
`figure_manifest.tsv` and check each legend against its image. Run the `humanizer` skill over the prose. No
affiliation line unless the user asks. Deliver HTML + docx + md.

## Talking to the user
Explain each step in plain language in the user's language: what it does, why, the threshold, and what came out.
Separate "found in our data" from "matches published work". Give a verdict table (question / answer / how sure) rather
than a dense paragraph. When a result is weak, say so and say what experiment would decide it.
