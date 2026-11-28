"""Reproducible three-lineage smoke example; simulated marker counts are intentionally strong."""

from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite
import gzip
import argparse

parser = argparse.ArgumentParser(
    description="Generate two synthetic captures with held-out broad and subgroup identities."
)
parser.add_argument("--out", type=Path, required=True)
root = parser.parse_args().out
root.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(798)
ma = [
    ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1"],
    ["CD79A", "CD79B", "MS4A1", "CD19", "PAX5"],
    ["PECAM1", "CDH5", "VWF", "CLDN5", "KDR"],
]
genes = (
    sum(ma, [])
    + [f"Marker{g:03d}" for g in range(114)]
    + [f"Gene{g:03d}" for g in range(350)]
    + ["MT-CO1", "MT-ND1"]
)
records = []
arrays = []
for sample in ("replicateA", "replicateB"):
    for k, type_ in enumerate(["T cell", "B cell", "Endothelial"]):
        for child in (0, 1):
            for i in range(45):
                depth = rng.uniform(0.75, 1.3)
                means = np.full(len(genes), 0.5)
                means[5 * k : 5 * k + 5] = 14
                means[15 + k * 20 : 15 + k * 20 + 20] = 8
                means[75 + (2 * k + child) * 9 : 75 + (2 * k + child + 1) * 9] = 3.0
                x = rng.poisson(means * depth)
                records.append(
                    (sample, f"cell{k}{child}{i:03d}", type_, f"{k}_{child}")
                )
                arrays.append(x)
data = pd.DataFrame(
    records, columns=["library_id", "raw_barcode", "truth_lineage", "truth_subgroup"]
)
data.to_csv(root / "truth.tsv", sep="\t", index=False)
idx = pd.Index(data.library_id + "_" + data.raw_barcode)
obs = pd.DataFrame(
    dict(library_id=data.library_id.values, raw_barcode=data.raw_barcode.values),
    index=idx,
)
vt = pd.DataFrame(
    dict(gene_ids=[f"ENSG{i + 10000:011d}" for i in range(len(genes))]), index=genes
)
mat = sparse.csr_matrix(np.asarray(arrays))
a = ad.AnnData(sparse.csr_matrix(mat.shape), obs=obs, var=vt)
a.layers["counts"] = mat
a.write_h5ad(root / "cohort.h5ad")
g = root / "mex"
g.mkdir(exist_ok=True)
with gzip.open(g / "matrix.mtx.gz", "wb") as f:
    mmwrite(f, mat[:270].T)
pd.DataFrame({"id": vt.gene_ids, "symbol": genes, "type": "Gene Expression"}).to_csv(
    g / "features.tsv.gz", sep="\t", index=False, header=False
)
pd.Series(data.raw_barcode.head(270)).to_csv(
    g / "barcodes.tsv.gz", sep="\t", index=False, header=False
)
