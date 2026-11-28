# multiome-subtype-workflow

A tissue-agnostic workflow for finding and validating cell subtypes in single-nucleus / single-cell RNA-seq or
10x multiome (RNA + ATAC) data. It is written as an agent skill (`SKILL.md`), but every script also runs on its own
from the command line.

## Modules

| # | Step | Script(s) |
|---|---|---|
| 0 | Ambient RNA removal (CellBender), per-library QC (scDblFinder, DropletQC), SCTransform integration | `scripts/cluster/` |
| 1 | Sequencing-depth audit and broad cell classes | `scripts/broad_classes.py` |
| 1→2 | Cohort selection | `scripts/select_cohort.py` |
| 2 | Per-group stability clustering with a DE merge rule | `scripts/run_clustering.py` |
| 3 | Two-level markers, cross-group panels, discrete-vs-graded shape tests | `scripts/run_markers.py` |
| 4 | Independent checks (MetaNeighbor; optional scrattch.hicat, SingleR) | `scripts/validate.R` |
| 5 | Graded comparison with published types | `scripts/compare_reference.py` |
| 6 | Same-nucleus ATAC programme tests with a positive control | `scripts/atac_gene_activity.py`, `scripts/atac_programme_tests.py` |
| 7 | Journal-style multi-panel figures | `scripts/figures.py` |
| 8 | Mini-paper report (HTML + Word + Markdown) with a figure audit | `assets/report_template.md`, `scripts/build_report.py` |

Thresholds and the reasons for them are in `references/decision_rules.md`; common pitfalls in `references/lessons.md`.

## Getting started

Read [SKILL.md](SKILL.md) for the run order, input formats, and command examples.
Start with `python scripts/select_cohort.py --help` after installing the Python requirements.
For a new library run `python scripts/select_references.py --h5 INPUT.h5 --tissue TISSUE --out plan.json`.
The router checks RNA genome metadata and Ensembl IDs for human/mouse, then selects compatible entries in
[`assets/reference_catalog.json`](assets/reference_catalog.json). Its initial catalog covers human sarcoma tissue
and human tumor T, NK or myeloid comparisons. Specify each target lineage with `--lineage`.
Run heavy QC and ATAC steps in project scratch space. Module 0 requires a separate CellBender
installation and a scheduler setup appropriate to your cluster; no site-specific job file is included.

Only code, example marker panels, and templates are included. Do not commit sample sheets,
private inputs, or generated outputs to this repository.

## Requirements

- Python: scanpy, anndata, leidenalg, python-igraph, scikit-misc, scikit-learn, statsmodels, diptest, h5py;
  pandoc, python-docx and beautifulsoup4 for the report.
- R: MetaNeighbor, SummarizedExperiment, data.table, Matrix; optional SingleR, scuttle, SingleCellExperiment,
  scrattch.hicat, mclust.
- HPC (module 0): CellBender 0.4 container; R with Seurat, scDblFinder, DropletQC, glmGamPoi.

## Status

The revised species router, broad-label workflow, subgroup clustering and reference-profile mapping have also been exercised on human single-cell RNA data. Other modules retain their original validation status. The scrattch.hicat and SingleR branches of `validate.R` still require separate testing.

## License

Released under the [MIT License](LICENSE).
