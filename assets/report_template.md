# <Cell type> subtypes in <tissue> at <groups>: <the main finding as one clause>

<p class="meta">Report date <DATE>. Data: <modalities and libraries>. Companion reports: <if any>.</p>

<!-- No affiliation line. Every number below must be copied from a results table, never retyped from memory. -->

<div class="box">

## Main conclusions

We first looked for groups in our own data without published labels, and only then asked whether others had reported them.

| Question | Answer | How sure | Reported before? |
|---|---|---|---|
| Which groups do the <cells> form at each <group>? | <...> | strong / exploratory / unresolved, and why in one phrase | <yes: who / no> |
| Do the groups recur across <groups>? | <...> | <...> | <...> |
| Is each level discrete or graded? | <shape test + ATAC continuity result> | <...> | <...> |
| Which published type does each group resemble? | <graded links> | <...> | <...> |
| Is anything new? | <...> | <...> | <...> |

One-sentence verdict: <...>. Under the rules used (<state the acceptance rules>), <new / no additional stable subtypes>.

</div>

## Highlights

- <finding 1, one line>
- <finding 2>
- <finding 3>
- <what is not supported>

## Summary

<150-250 words: question, data, approach (own data first), main result with key numbers, how sure, relation to published work.>

## Introduction

<What is known (cite), what gap these data fill (ages / modality / lab), the questions in the order the Results answer them.>

## Results

### Groups were found within our data and compared with published data afterwards
<Workflow (Figure 1). Which steps used published information and which did not.>

::: figure Figure 1 | figs/fig1_workflow.png
**Figure 1. Workflow.** Steps, thresholds and the software used at each step. Blue, discovery within our data; orange, comparison with published data.
:::

### <One claim per heading, e.g. "<cells> form <k> groups in two levels">
<Evidence, with n, statistics and the figure panel for each sentence.>

### <The groups are reproducible across subsamples, groups and algorithms>

### <Chromatin in the same nuclei: what the ATAC programme tests show>
<Positive control first; then the test; then the shape (step vs slope). Report every panel version that was run.>

### <Comparison with published types (graded links)>

### <Candidates that did not pass>

### Every group we found has / has not been reported before

## Discussion
<What the data add; how the result fits or conflicts with published work; what would distinguish the remaining hypotheses (concrete experiments).>

### Limitations of the study
- Replicates: <libraries per group; nuclei are not animals>.
- Depth: <median genes / fragments; which results depend on shallow nuclei>.
- Rules set after the first run: <list them>.
- Circularity: <which comparisons used labels or genes from the reference>.
- Preprints cited: <and what changes if they change>.

## STAR Methods

### Ambient RNA removal and per-library QC
<CellBender version and settings; min features / cells; mitochondrial cut; doublet and damage calls; cluster-level removal rule.>

### Integration and broad classes
<SCTransform, anchors, PCs; depth audit (neighbour test, sweep vs floor); lineage panels; kNN tiers.>

### Cohort
<Lineage, evidence tiers allowed, subtype QC thresholds and their source, identity checks.>

### Clustering and stability
<Per group; HVGs; PCs; k; resolution grid; subsamples; acceptance rule; merge rule.>

### Markers, panels and programme scores
<Two-level markers; thresholds; panels from other groups; shape tests.>

### Independent checks
<MetaNeighbor gene sets; hicat parameters; SingleR reference.>

### Comparison with published types
<Label-free vs label-based; list-length-corrected enrichment; grading criteria and that they were set for this study.>

### Same-nucleus chromatin accessibility
<Counting windows; annotation; normalisation; panels; tests; nulls; continuity models; verification (recount, TSS enrichment).>

### Software and reproducibility
<Versions; where each step ran; scripts in run order.>

## References
1. <Author A, Author B, et al. Title. Journal. Year;Vol:pages.>

## Supplementary figures

::: figure Figure S1 | figs/figS1_cohort.png
**Figure S1. <Title>.** <Legend.>
:::

## Supplementary tables
<Table S1 ...>

## Data and files
- <file>: <what it contains>.
