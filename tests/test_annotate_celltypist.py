import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from annotate_celltypist import (
    immune_candidates,
    read_rna,
    run,
    summarize_probabilities,
)
from prepare_dataset import write_h5


class CellTypistTests(unittest.TestCase):
    def test_default_scope_protects_unresolved_and_other_lineages(self):
        labels = pd.Series(
            [
                "T cell",
                "NK-enriched cytotoxic lymphoid",
                "Granulocytic",
                "Mast cell",
                "Myeloid",
                "Endothelial",
                "unresolved C2",
                "mixed: T cell vs stromal",
                "Neural-associated program (origin unresolved)",
                "platelet",
                "non-immune",
            ]
        )
        self.assertEqual(immune_candidates(labels).tolist(), [True] * 5 + [False] * 6)

    def test_ambiguous_and_low_scoring_cells_have_no_assigned_label(self):
        prob = pd.DataFrame(
            [[0.17, 0.97], [0.51, 0.88], [0.36, 0.5]], columns=["CD4 T", "NK"]
        )
        summary = summarize_probabilities(prob, 0.5)
        self.assertEqual(summary.status.tolist(), ["called", "ambiguous", "unassigned"])
        self.assertEqual(summary.label.tolist(), ["NK", "", ""])
        self.assertEqual(summary.passing_labels.tolist(), ["NK", "CD4 T|NK", ""])
        self.assertEqual(summary.score.tolist(), [0.97, 0.88, 0.5])

    def test_rna_only_duplicates_and_original_barcode_order(self):
        with TemporaryDirectory() as tmp:
            h5 = Path(tmp) / "matrix.h5"
            raw = [[1, 5, 2], [2, 2, 1], [4, 3, 1], [100, 200, 300]]
            write_h5(
                h5,
                sparse.csc_matrix(raw),
                ["e1", "e2", "e3", "p1"],
                ["PTPRC", "PTPRC", "CD3D", "peak"],
                ["b", "a", "c"],
            )
            with h5py.File(h5, "r+") as f:
                f["matrix/features/feature_type"][3] = "Peaks"
            matrix, features = read_rna(h5, ["a", "b"])
            self.assertEqual(list(features), ["PTPRC", "CD3D"])
            np.testing.assert_array_equal(matrix.toarray(), [[7, 3], [3, 4]])
            with self.assertRaisesRegex(ValueError, "missing"):
                read_rna(h5, ["absent"])

    def test_immune_model_at_local_path_cannot_overrule_known_species(self):
        with TemporaryDirectory() as tmp:
            results = Path(tmp)
            (results / "analysis").mkdir()
            (results / "discovery_input.json").write_text(
                json.dumps({"species": "mouse"})
            )
            (results / "analysis/broad_cells.tsv").write_text(
                "barcode\tbroad_label\na\tT cell\n"
            )
            with self.assertRaisesRegex(ValueError, "human CellTypist model"):
                run(results, "auto", "./Immune_All_Low.pkl", "all", results / "call")

    def test_unsupported_species_reports_every_barcode_without_loading_model(self):
        with TemporaryDirectory() as tmp:
            results = Path(tmp)
            (results / "analysis").mkdir()
            (results / "discovery_input.json").write_text(
                json.dumps({"species": "mouse", "sample": "S"})
            )
            (results / "analysis/broad_cells.tsv").write_text(
                "barcode\tbroad_label\na\tT cell\nb\tEndothelial\n"
            )
            out = results / "call"
            run(results, "auto", "auto", "auto", out)
            calls = pd.read_csv(out / "predictions.tsv", sep="\t")
            self.assertEqual(calls.barcode.tolist(), ["a", "b"])
            self.assertEqual(calls.status.tolist(), ["unsupported", "unsupported"])
            self.assertEqual(
                json.loads((out / "metadata.json").read_text())["n_evaluated"], 0
            )


if __name__ == "__main__":
    unittest.main()
