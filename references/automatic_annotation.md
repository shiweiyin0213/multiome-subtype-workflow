# CellTypist and SingleR in the RNA discovery workflow

The default run fits the broad and within-lineage graphs from the capture's RNA. It then runs both classifiers and compares their per-barcode calls with the working identities on those same coordinates. An analyst can revise an identity in the review table, rerun the affected local fits and repeat annotation. The report preserves the earlier marker proposal, the reviewed name and each predictor's result.

| Component | Default reference and population | What a call means |
|---|---|---|
| CellTypist | Human `Immune_All_Low.pkl` on marker-labeled immune candidates. The Low model has fine immune classes. Unknown or unresolved compartments stay outside this default scope. | The workflow uses prob-match mode, no majority voting, and accepts exactly one model class scoring above 0.5. Zero qualifying classes are unassigned; multiple classes are ambiguous. The score is the maximum one-versus-rest sigmoid score. It is specific to this model. |
| SingleR | Human `hpca` or mouse `mouse_rnaseq`, celldex release `2024-02-26`, on retained profiles. | Rank-based comparison to labeled primary-cell profiles, with fine tuning and pruning. Main and fine annotation are fitted separately when both reference fields exist. The table gives the raw winner, retained label, initial score of the winner, and fine-tuning margin. |
| Other organisms | Supply a compatible labeled SingleR RDS or an appropriate trusted CellTypist model. | Missing species coverage, insufficient gene overlap, out-of-scope cells, model ambiguity and pruned calls are recorded. The RNA clustering and marker evidence are still available. |

Both classifiers run on the user's computer or cluster. The first use of an official model or celldex reference downloads reference data. Private expression profiles remain on the analysis host. For disconnected compute nodes, populate each environment's reference cache on a connected node or pass the local reference files. Software versions and reference identity are saved with the result.

## Environment and execution

Install CellTypist in the Python environment that can import scipy, h5py, numpy, pandas, scanpy and anndata.

```bash
python -m pip install celltypist
python -c 'from celltypist import models; models.download_models(model=["Immune_All_Low.pkl"])'
```

Install SingleR with a compatible Bioconductor release. The built-in adapter uses the versioned celldex fetchReference API. Gene-ID conversion, if needed for human or mouse, also uses the corresponding org.Hs.eg.db or org.Mm.eg.db package.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SingleR", "celldex", "SummarizedExperiment"))
celldex::fetchReference("hpca", "2024-02-26", realize.assays = TRUE)
# For a mouse capture, substitute "mouse_rnaseq" above.
```

```bash
python scripts/run_discovery.py --stage annotate --sample library1 --out /project/discovery \
  --annotations both --celltypist-python /env/celltypist/bin/python --singler-rscript /env/bioc/bin/Rscript
python scripts/run_discovery.py --stage report --sample library1 --out /project/discovery
```

Set `--annotations celltypist`, `singler`, or `none` to select methods. A trusted local CellTypist model takes `--celltypist-model /path/model.pkl` and an explicit population scope (`all` for a model covering the entire capture, or `immune`). For SingleR set `--singler-reference /path/reference.rds`. Supply a SummarizedExperiment with logcounts, gene IDs, and label.main in colData; label.fine is optional. Check reference species and tissue. For mouse, the default runs SingleR and records the coverage limit for CellTypist. Provide a tissue-appropriate mouse model to use both. Multiple captures can set methods, models and scopes independently in their manifest.

## Reading the report

1. Inspect the filtering counts, input/retained RNA distributions, depth against detected genes and mitochondrial fraction, and the applicable doublet and droplet diagnostics. A damage flag and an exclusion are separate fields. The report states when DropletQC lacked the required whole-cell evidence.
2. Read the broad UMAP alongside the marker dot plot. Dot area gives the fraction expressing a gene. Inspect the ranked-marker heatmap to compare that same gene across clusters. Each page displays up to 25 genes. Positive markers are drawn from each cluster's ranked genes with adjusted P below 0.05 and higher within-cluster detection. The display allocates up to five distinct genes per cluster. Colors are gene-wise z-scores of log1p mean normalized RNA across the graph clusters and saturate at ±2. Download the unscaled means, detection rates, unclipped z-scores and up to 50 eligible ranked genes per contrast.
3. Read each tool's annotation UMAP, within-cluster percentages and per-cell predictions next to the marker-reviewed labels. The denominator includes all retained cells in the cluster. Use the paired-label table for the profiles called by both tools. Compare at a common biological level before evaluating concordance. Differences can reflect reference coverage, label granularity, continuous programs, disease-specific phenotypes or a working label that needs revision.
4. Within each parent, inspect its own graph, gene contrasts and stability. SingleR fine calls and CellTypist labels can support an interpretation. Replication across captures, when available, strengthens a subtype claim.

For example, a transcriptomic program described as neural-associated in sarcoma summarizes expressed genes. To assign a lineage, inspect competing markers, scope and independent evidence. A healthy reference can assign its closest normal population to an out-of-reference tumor phenotype.

The annotation stage writes method logs and versioned outputs under `annotations/`. A failed method is visible in the report and can be retried. Changing the retained population, input record or broad-label file invalidates the old comparison until annotation is repeated. The HTML embeds all displayed figures and table downloads.

Sources: [CellTypist model catalog](https://www.celltypist.org/models), [CellTypist classification API](https://www.celltypist.org/tutorials/onlineguide), [SingleR annotation diagnostics](https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html), [celldex references](https://bioconductor.org/packages/release/data/experiment/html/celldex.html).
