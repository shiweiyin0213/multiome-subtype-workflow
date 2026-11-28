# multiome-subtype-workflow

Go from a Cell Ranger or CellBender filtered matrix to a report on the cell populations in one library. The default workflow discovers groups from the sample's own RNA, proposes lineage names from marker evidence, accepts documented manual revisions, and repeats the analysis within each lineage.

## Run

```bash
python scripts/run_discovery.py --h5 /data/sample/filtered_feature_bc_matrix.h5 \
  --input-kind cellranger --assay whole-cell --sample sample1 \
  --panel assets/example_lineage_panels_human_tumor.tsv --out /project/sample1
```

For other tissues you can supply a panel TSV with `lineage` and `gene` columns. Separate libraries by capture for doublet calling. See [the skill guide](SKILL.md) for a staged analyst review, starting with CellBender, and nucleus-specific guidance.

| Stage | Outputs |
|---|---|
| RNA QC | Per-cell UMI, feature count and mitochondrial fraction, scDblFinder class and score, droplet assessment where possible, retention table |
| Broad discovery | SCT graph clusters, UMAP coordinates, candidate labels, panel coexpression and top positive markers |
| Subgroup discovery | Fresh SCT fit in each eligible parent, resolution sensitivity, UMAP, evidence for each split, reviewable subgroup names and ranked markers |
| English report | Self-contained HTML with figures, legends, methods and results, plus separate figures and tables |

## Software

Use a project environment with Python 3, h5py, numpy, pandas, scipy and matplotlib. The R stage uses Seurat 5, sctransform, glmGamPoi, hdf5r, Matrix, SingleCellExperiment, scDblFinder and BiocParallel. DropletQC and alignment-reading tools are needed for applicable whole-cell droplet diagnostics. CellBender can generate corrected input separately. Use the same package versions and seed for comparisons.

Run `python scripts/run_discovery.py --help` for CLI options. [Optional modules](references/extended_modules.md) cover multi-library comparisons, validation, external mapping and multiome follow-up. Keep data and private run outputs outside the source repository.

[MIT license](LICENSE)
