# Optional cross-library analyses

These are separate analyses for already reviewed cell populations. Commands in this page assume the legacy export layout and working directory `scripts/`. They do not consume the per-library discovery tables directly. Atlas comparisons and ATAC analyses require a separate explicit request. Thresholds in the examples describe particular applications.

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
