import argparse
import gzip
from pathlib import Path
import sys
import tempfile
import unittest

import anndata
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from prepare_dataset import from_source, load_anndata, load_mex
from select_references import inspect_h5


class InputAdapters(unittest.TestCase):
    def test_h5ad_keeps_raw_library_and_barcode(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            obs = pd.DataFrame(
                {"library_id": ["A", "B", "A"], "original": ["bc1", "bc1", "bc2"]},
                index=["one", "two", "three"],
            )
            var = pd.DataFrame(
                {
                    "gene_symbols": ["MYOG", "MT-CO1"],
                    "gene_ids": ["ENSG00000000001", "ENSG00000000002"],
                },
                index=["a", "b"],
            )
            layer = sparse.csr_matrix([[4, 2], [1, 7], [2, 1]])
            data = anndata.AnnData(
                X=sparse.csr_matrix([[0.1, 0.2], [0.3, 0.7], [0.8, 0.1]]),
                obs=obs,
                var=var,
            )
            data.layers["counts"] = layer
            path = root / "data.h5ad"
            data.write_h5ad(path)
            a = argparse.Namespace(
                input=path,
                sample="source",
                layer="counts",
                capture_field="library_id",
                barcode_field="original",
                gene_symbol_field=None,
                rds_assay=None,
            )
            outputs = from_source(a, root)
            self.assertEqual([s for s, _ in outputs], ["A", "B"])
            with h5py.File(outputs[0][1]) as h:
                m = h["matrix"]
                self.assertEqual(list(m["barcodes"].asstr()[:]), ["bc1", "bc2"])
                actual = sparse.csc_matrix(
                    (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
                )
                np.testing.assert_equal(actual.toarray(), layer[[0, 2]].T.toarray())
            self.assertEqual(inspect_h5(outputs[1][1])["detected_species"], "human")
            with self.assertRaisesRegex(ValueError, "integer"):
                load_anndata(path, "X", None, None)

    def test_mex_keeps_only_rna_and_preserves_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "features.tsv").write_text(
                "f1\tB\tGene Expression\nf2\tP\tPeaks\nf3\tA\tGene Expression\n"
            )
            (root / "barcodes.tsv").write_text("x\ny\n")
            with gzip.open(root / "matrix.mtx.gz", "wb") as f:
                mmwrite(f, sparse.csr_matrix([[1, 2], [9, 8], [0, 5]]))
            x, i, n, b = load_mex(root)
            np.testing.assert_equal(x.toarray(), [[1, 2], [0, 5]])
            self.assertEqual(i, ["f1", "f3"])
            self.assertEqual(n, ["B", "A"])
            self.assertEqual(list(b.index), ["x", "y"])

    def test_delimited_counts_join_metadata_and_reject_negative(self):
        import numpy as np

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            p = root / "counts.tsv.gz"
            with gzip.open(p, "wt") as f:
                f.write("gene\tx\ty\nfoo\t5\t0\nbar\t3\t8\n")
            md = root / "cells.tsv"
            md.write_text("barcode\tcapture_id\ny\tB\nx\tA\n")
            a = argparse.Namespace(
                input=p,
                sample="combined",
                layer=None,
                capture_field="capture_id",
                barcode_field=None,
                gene_symbol_field=None,
                rds_assay=None,
                cell_metadata=md,
            )
            sources = from_source(a, root)
            self.assertEqual([s for s, _ in sources], ["A", "B"])
            with h5py.File(sources[1][1]) as f:
                np.testing.assert_array_equal(f["matrix/data"][:], [8])
            with gzip.open(p, "wt") as f:
                f.write("gene\tx\ty\nfoo\t-1\t5\n")
            with self.assertRaisesRegex(ValueError, "nonnegative integer"):
                from_source(a, root)

    def test_aggregated_h5_requires_capture_metadata(self):
        from prepare_dataset import write_h5

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix = root / "filtered_feature_bc_matrix.h5"
            ids = ["foo", "bar"]
            cells = ["ACGTTGTACAAC-1", "ACGTTGTACAAC-2"]
            write_h5(
                matrix,
                sparse.csc_matrix([[1, 2], [4, 0]]),
                ids,
                ids,
                cells,
                genomes=["GRCh38", "GRCh38"],
            )
            args = argparse.Namespace(
                input=matrix,
                sample="combined",
                capture_field=None,
                barcode_field=None,
                cell_metadata=None,
            )
            with self.assertRaisesRegex(ValueError, "Multiple 10x GEM"):
                from_source(args, root)
            args.cell_metadata = root / "meta.tsv"
            args.cell_metadata.write_text(
                "barcode\tcapture_id\n" + cells[0] + "\tcap1\n" + cells[1] + "\tcap2\n"
            )
            outputs = from_source(args, root)
            self.assertEqual(len(outputs), 2)
            self.assertEqual(inspect_h5(outputs[1][1])["detected_species"], "human")
