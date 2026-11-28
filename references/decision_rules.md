# Decision rules and why they exist

Defaults are what the scripts use. Change them when the tissue demands it, and write the change and the reason into Methods.
Rules decided after seeing a first result must be labelled as such in the report ("set after the first run").

## Module 0 - ambient RNA and QC (per library)
| Rule | Default | Why |
|---|---|---|
| CellBender remove-background | v0.4.0, default settings | Ambient RNA from abundant cell types leaks into every droplet; without removal, marker panels light up everywhere. Inspect the report: the learning curve should flatten. If it diverges, halve the learning rate. |
| min.features / min.cells | 200 / 3 | Common floor. A deeper floor is applied later only where needed (subtypes), so broad classes keep low-RNA cell types. |
| mitochondrial % | < 10 (nuclei; use the published value for your tissue if one exists) | Nuclei should carry little mt RNA; high values mean cytoplasmic contamination or damage. |
| Doublets | scDblFinder, flag only | Removed after integration, at cluster level and individually. |
| Damaged / empty | DropletQC nuclear fraction (needs the BAM), flag only | Designed for whole cells; in nuclei the calls are noisy, so use them only at cluster majority level. Rescue known low-RNA types (e.g. erythroid) before calling empty drops. |
| Cluster-level removal | drop integrated clusters (res 3) with > 50% doublets or > 50% damaged | A cluster made mostly of artefacts is an artefact; single noisy calls inside a real cluster are not. |

## Module 1 - broad classes and depth
| Rule | Default | Why |
|---|---|---|
| Shallow / deep | < 500 genes shallow, >= 1,000 genes deep (diagnostic lines, not inclusion thresholds) | Shallow nuclei are dominated by ambient RNA and share it, so they neighbour each other. |
| Neighbour test | clumping ratio = shallow fraction among neighbours of shallow nuclei / sample's shallow share | A ratio well above 1 means the graph groups by depth; a weak PC-depth correlation does NOT rule this out (SCTransform removes depth globally, not locally). |
| Sweep vs floor | same PCs; clusters on all nuclei vs on deep nuclei only | Presence of shallow nuclei is the only difference, so any cluster that exists only in the sweep is depth-made. |
| Verdict | holds (frac_shallow <= 0.5, cohesion >= 0.5); depth_defined (> 0.5, < 0.5); shallow_but_cohesive (> 0.5, >= 0.5); deep_but_split (<= 0.5, < 0.5) | depth_defined clusters are not cell types; shallow_but_cohesive can be a real low-RNA type - review markers. |
| Lineage call | panel hit = >= half the panel genes detected; called lineage beats the panel's ambient floor by >= 0.30 and the runner-up by >= 0.15, measured in deep nuclei only | Measuring in deep nuclei removes the depth bias; the ambient floor removes leakage. |
| Shallow nuclei | kNN from 15 deep called neighbours, confident >= 0.70, reported as a separate evidence tier | kNN agreement is consistency in the same PC space, not accuracy. Never pool kNN-inferred nuclei into subtype analyses. |

## Module 2 - subtype clustering (per group, never integrated across groups that differ biologically)
| Rule | Default | Why |
|---|---|---|
| Unit | cluster each age / donor / condition on its own | Integrating across ages removes developmental differences, i.e. the signal. Integration is allowed only for a display UMAP. |
| Gene exclusions | technical genes + the published label genes you will later compare against | Groups must not be found because of the genes used to name published types; otherwise the later comparison is circular. |
| Embedding | 2,000 HVG (seurat_v3), z-scored, 20 PCs (15 used), k = 10, Leiden | Small cohorts; recomputed from scratch for every subsample. |
| Stability | 30 subsamples of 80%, each re-embedded; mean ARI >= 0.75, every cluster's mean best-match Jaccard >= 0.60, every cluster >= 10 cells | ARI checks the whole partition, Jaccard the weakest cluster, the size floor stops single-digit "types". |
| Choice | most clusters among acceptable resolutions (tie: higher min Jaccard) | Finest structure that is still stable. If no resolution passes: the group has no stable substructure at this n - report that, do not pick the best of the failures as a result. |
| Merge | two clusters stay separate only with >= 3 DE genes each way and >= 10 in total (Wilcoxon padj < 0.05, log2FC >= 1, detected >= 30%, >= 20 points above the other) | Stable but transcriptionally trivial splits are merged. Report the borderline pairs and what a different total threshold would give. |

## Module 3 - markers, panels, shape
| Rule | Default | Why |
|---|---|---|
| Two-level markers | vs the rest of the group AND vs the closest cluster (centroid correlation); padj < 0.05 both (0.01 = strict tier), log2FC >= 1, detected >= 40%, >= 25 points | "vs rest" finds genes of the branch, "vs closest" finds genes that separate siblings. |
| Panels | top 10 by the smaller of the two log fold changes; fill with effect-size-only genes and flag them | Fixed size makes scores comparable between groups. |
| Scoring group g | panel built from the OTHER groups ('for-g <label>') | Selecting genes on the same cells you score is circular; cross-group panels are not. |
| Shape | Hartigan dip test on the score difference of two sibling labels; P < 0.05 = bimodal | A clustering algorithm splits a continuum anyway; the dip test asks whether there is a gap. Unimodal with n < ~50 means "graded or unresolved", not "proven continuous". |

## Module 4 - independent checks (each uses a different gene source)
| Check | Default | Passes when |
|---|---|---|
| MetaNeighbor across groups | variable genes, then variable genes minus panel genes | the same-named group is the best match in every other group, AUROC >= 0.80 (one-vs-best >= 0.60) |
| scrattch.hicat consensus | 100 x 80%, de.score 150 (strict) and 80 (lenient) | the same top split appears; report at which threshold the finer split appears |
| Other algorithms | Ward, correlation linkage, consensus k-means, Leiden at another resolution | ARI with the groups; disagreement shows where the structure is weak |
| SingleR | against a reference of the expected origin vs alternatives | each group called as the expected origin |

## Module 5 - comparison with published types
| Rule | Default | Why |
|---|---|---|
| Order | discovery first, literature second | Prevents fitting the data to the paper. Write the report in this order too. |
| Label-free comparison | MetaNeighbor against UNSUPERVISED clusters of the reference / adult data, stable cells only | Uses no published labels at all. Primary evidence. |
| Label-based comparison | against published labels, label-defining genes removed | Secondary; partly circular, say so. |
| Marker-list overlap | fold over expectation (n_ours x n_ref / universe), hypergeometric, BH | A long reference list overlaps everything; raw counts mislead. |
| Grades | strong: label-free >= 0.80 in every group, >= 0.15 above next, label-based >= 0.65; exploratory: label-free >= 0.60 and highest in every group; unresolved otherwise | Set for this workflow; state that. |
| Novelty | a candidate is "new" only if it passes Module 2 rules, recurs across groups, and matches no published group | Otherwise it is "reported" or "not supported at this n". A preprint's re-analysis of data you also used is not independent support. |

## Module 6 - ATAC in the same nuclei
| Rule | Default | Why |
|---|---|---|
| Unit of signal | programme (8-10 genes), not one locus | Single loci at a few thousand fragments per nucleus are mostly zeros; one promoter tells nothing. |
| Counting | Tn5 cut sites from fragments; gene body + 2 kb upstream (primary) and TSS +/- 1 kb (secondary) | Peak matrices miss loci without a called peak (missing, not zero). |
| Verification | recount a sample of nucleus x gene values independently; TSS enrichment of pooled cuts > 5 | Catches wrong coordinates, strand errors and genome-build mismatches. |
| Pre-registration | write contrasts.tsv before opening the counts | The test set and the positive control are fixed in advance. |
| Positive control | a split that is strong in RNA must also separate in ATAC | If it fails, all negative results are uninformative at this depth. |
| Nulls | label permutation within depth tertiles + random panels matched for gene length and accessibility | Long, open genes separate groups by chance more often. |
| Shape | Spearman ATAC vs RNA (partial on depth), AIC step vs slope, within-side slopes | Step = discrete; slope with within-group correlation = graded programme. |
| Reporting | every panel version run, both windows | Choosing the best panel after the fact inflates the result. Gene-body signal means transcription-linked accessibility, not regulatory elements. |
