"""Extract unfiltered RNA from an ARC run and check it against ARC cell calls."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import matplotlib
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

matplotlib.use("Agg")
from matplotlib import pyplot as plt


def read_matrix(group):
    return csc_matrix(
        (group["data"][:], group["indices"][:], group["indptr"][:]),
        shape=tuple(group["shape"][:]),
    )


def extract_rna(raw, target):
    source = raw["matrix"]
    features = source["features"]
    gene_mask = features["feature_type"][:] == b"Gene Expression"
    if not gene_mask.any():
        raise ValueError("No Gene Expression features in raw matrix")
    rna = read_matrix(source)[gene_mask, :].tocsc()
    with h5py.File(target, "w") as out:
        out.attrs.update(raw.attrs)
        matrix = out.create_group("matrix")
        matrix.attrs.update(source.attrs)
        source.copy("barcodes", matrix)
        for field in ("data", "indices", "indptr", "shape"):
            matrix.create_dataset(field, data=getattr(rna, field), compression="gzip")
        genes = matrix.create_group("features")
        genes.attrs.update(features.attrs)
        for key, field in features.items():
            if key == "_all_tag_keys":
                features.copy(key, genes)
            else:
                if field.shape != gene_mask.shape:
                    raise ValueError(f"Unsupported ARC feature field: {key}")
                gene_field = genes.create_dataset(
                    key, data=field[:][gene_mask], dtype=field.dtype, compression="gzip"
                )
                gene_field.attrs.update(field.attrs)
    return rna, features["id"][:][gene_mask]


def barcode_rank(totals, called, target, sample):
    positive = np.flatnonzero(totals > 0)
    ordered = positive[np.argsort(-totals[positive], kind="stable")]
    ranks = np.arange(1, len(ordered) + 1)
    fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
    ax.plot(ranks, totals[ordered], color="#667788", lw=1.7, label="All RNA-positive barcodes")
    mark = called[ordered]
    ax.scatter(ranks[mark], totals[ordered][mark], s=4, color="#ad4b20",
               label="ARC-called nuclei", zorder=3, rasterized=True)
    ax.set(xscale="log", yscale="log", xlabel="Barcode rank by RNA UMI count",
           ylabel="RNA UMIs per barcode", title=f"{sample} | Unfiltered RNA")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.savefig(target, dpi=180)
    plt.close(fig)


def prepare(outs, output, sample):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as work:
        work = Path(work)
        exported = work / "raw_rna_feature_bc_matrix.h5"
        with h5py.File(outs / "raw_feature_bc_matrix.h5") as raw:
            rna, gene_ids = extract_rna(raw, exported)
            barcodes = pd.Index(raw["matrix/barcodes"][:])
        with h5py.File(exported) as result:
            saved = result["matrix"]
            np.testing.assert_array_equal(saved["barcodes"][:], barcodes.to_numpy())
            np.testing.assert_array_equal(saved["features/id"][:], gene_ids)
            if (read_matrix(saved) != rna).nnz:
                raise ValueError("RNA counts changed during export")
        with h5py.File(outs / "filtered_feature_bc_matrix.h5") as filtered:
            matrix = filtered["matrix"]
            columns = pd.Index(matrix["barcodes"][:])
            if not barcodes.is_unique or not columns.is_unique:
                raise ValueError("Duplicate barcodes in ARC matrix")
            positions = barcodes.get_indexer(columns)
            if (positions < 0).any():
                raise ValueError("Filtered barcode missing from raw matrix")
            genes = matrix["features/feature_type"][:] == b"Gene Expression"
            np.testing.assert_array_equal(matrix["features/id"][:][genes], gene_ids)
            if (rna[:, positions] != read_matrix(matrix)[genes, :]).nnz:
                raise ValueError("ARC raw and filtered RNA counts disagree")
        totals = np.asarray(rna.sum(axis=0, dtype=np.int64)).ravel()
        called = np.zeros(len(totals), dtype=bool)
        called[positions] = True
        other = totals[~called]
        positive_other = other[other > 0]
        lines = [
            f"Genes: {rna.shape[0]:,}",
            f"Raw barcodes: {rna.shape[1]:,}",
            f"ARC-called barcodes: {called.sum():,}",
            f"Other barcodes: {len(other):,}",
            f"Other barcodes with RNA: {len(positive_other):,}",
            f"Other barcodes with 1-10 UMIs: {np.count_nonzero((other >= 1) & (other <= 10)):,}",
            f"All RNA UMIs: {totals.sum():,}",
            f"ARC-called RNA UMIs: {totals[called].sum():,}",
            f"Other RNA UMIs: {other.sum():,}",
            f"Median RNA UMIs (ARC-called): {np.median(totals[called]):g}",
        ]
        if len(positive_other):
            lines.append(f"Median RNA UMIs (other, RNA-positive): {np.median(positive_other):g}")
        lines.append("Verified all exported RNA counts and all ARC-filtered RNA counts.")
        report = "\n".join(lines) + "\n"
        (work / "input_check.txt").write_text(report, encoding="utf-8")
        barcode_rank(totals, called, work / "barcode_rank.png", sample)
        for item in work.iterdir():
            item.replace(output / item.name)
        print(report, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sample")
    args = parser.parse_args()
    prepare(args.outs, args.output, args.sample)
