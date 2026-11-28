"""Cell denominators, RNA scale and marker provenance for manuscript plates."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
try:
    import numpy as np
    import pandas as pd
    from paper_overview import read_table, render_overview, render_plate, representatives, summarize
except ImportError as error:
    raise unittest.SkipTest(f"Missing scientific plotting dependencies: {error}") from error


class OverviewTests(unittest.TestCase):
    def setUp(self):
        self.cells = pd.DataFrame({
            "barcode": ["a", "b", "c", "d", "e"], "cluster": ["1", "2", "2", "2", "3"],
            "broad_label": ["A", "A", "A", "A", "B"], "sample": ["L1", "L1", "L1", "L2", "L2"],
            "umap_1": range(5), "umap_2": [1, 0, 1, 2, 1]})
        # Linear means for gene X are 0 and 12 CP10K in A's two graph clusters.
        self.rna = pd.DataFrame([
            (g, str(i+1), p, np.log1p(m)) for g, pcts, means in [
                ("X", [0, 100, 0], [0, 12, 0]), ("Y", [0, 0, 100], [0, 0, 4]),
                ("Shared", [100, 100, 100], [1, 1, 1])] for i, (p, m) in enumerate(zip(pcts, means))
        ], columns=["gene", "cluster", "pct", "avg_expr"])
        self.de = pd.DataFrame([("2", 1, "X", 2.5, .01), ("3", 1, "Y", 2., .5)],
                               columns=["cluster", "rank", "gene", "avg_log2FC", "p_adj"])
        self.panel = pd.DataFrame({"lineage": ["A", "B", "B"], "gene": ["Shared", "X", "Y"]})

    def test_pooled_rna_uses_cell_denominator_and_inverse_log(self):
        composition, dots = summarize(self.cells, self.rna, "sample")
        a = dots.set_index(["broad_label", "gene"]).loc["A", "X"]
        self.assertEqual(a["n"], 4)
        self.assertAlmostEqual(a["pct"], 75)
        self.assertAlmostEqual(a["mean_cp10k"], 9)
        self.assertAlmostEqual(a["avg_expr"], np.log1p(9))
        self.assertTrue(np.allclose(dots[dots.gene.eq("Shared")].z, 0))
        self.assertTrue(np.allclose(composition.groupby("capture").percent.sum(), 100))
        self.assertEqual(len(composition), 4)

    def test_positive_markers_and_sources(self):
        _, dots = summarize(self.cells, self.rna, "sample")
        _, markers = representatives(self.cells, dots, self.de, self.panel, 3)
        self.assertEqual(markers.gene.tolist(), ["X", "Y"])
        self.assertEqual(markers.source.tolist(), ["graph-cluster DE", "marker panel"])
        self.assertTrue(markers.gene.is_unique)

    def test_exported_marker_columns_follow_rendered_blocks(self):
        extra = self.rna.loc[self.rna.gene.isin(["X", "Y"])].copy()
        extra.gene += "2"
        _, measured = summarize(self.cells, pd.concat([self.rna, extra]), "sample")
        panel = pd.DataFrame({"lineage": ["A", "A", "B", "B"], "gene": ["X", "X2", "Y", "Y2"]})
        _, markers = representatives(self.cells, measured, self.de, panel, 2)
        self.assertEqual(markers.gene.tolist(), ["X", "X2", "Y", "Y2"])
        self.assertEqual(markers.figure_column.tolist(), [1, 2, 3, 4])

    def test_missing_zeros_and_mixed_cluster_labels_are_detected(self):
        with self.assertRaisesRegex(ValueError, "incomplete"):
            summarize(self.cells, self.rna.iloc[1:], "sample")
        bad = self.cells.copy()
        bad.loc[1, "broad_label"] = "unexpected"
        with self.assertRaisesRegex(ValueError, "one broad label"):
            summarize(bad, self.rna, "sample")

    def test_single_identity_with_measured_panel_without_group_contrast(self):
        cells = self.cells.copy()
        cells["broad_label"] = "A"
        panel = pd.DataFrame({"gene": ["X"], "lineage": ["A"]})
        with tempfile.TemporaryDirectory() as tmp:
            paths = render_plate(cells, self.rna, self.de.iloc[:0], Path(tmp) / "single",
                                 panel=panel, scope="local")
            measured = read_table(paths["dots"]).iloc[0]
            self.assertAlmostEqual(measured.avg_expr, np.log1p(7.2))
            self.assertEqual(measured.z, 0)
            self.assertEqual(read_table(paths["markers"]).gene.tolist(), ["X"])

    def test_zero_gene_evidence_still_exports_all_cells_and_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            for names in [self.cells, self.cells.assign(broad_label="one")]:
                paths = render_plate(names, self.rna.iloc[:0], self.de.iloc[:0], Path(tmp) / "no_de")
                self.assertEqual(len(read_table(paths["cells"])), len(names))
                self.assertTrue(read_table(paths["markers"]).empty)
                self.assertEqual(read_table(paths["composition"]).n.sum(), len(names))
                self.assertGreater(paths["pdf"].stat().st_size, 1)

    def test_file_and_memory_interfaces_export_recoverable_plot_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self.cells.to_csv(folder / "broad_cells.tsv", sep="\t", index=False)
            self.rna.to_csv(folder / "broad_dot.tsv", sep="\t", index=False)
            self.de.to_csv(folder / "broad_markers.tsv", sep="\t", index=False)
            self.panel.to_csv(folder / "panel.tsv", sep="\t", index=False)
            a = render_overview(folder, folder / "multi", panel=folder / "panel.tsv")
            b = render_plate(self.cells.drop(columns="sample"), self.rna, self.de, folder / "single",
                             sample="L", panel=self.panel)
            for paths in [a, b]:
                for path in paths.values():
                    self.assertGreater(path.stat().st_size, 0)
                self.assertEqual(len(read_table(paths["cells"])), len(self.cells))
            self.assertEqual(set(read_table(a["composition"]).capture), {"L1", "L2"})
            self.assertEqual(set(read_table(b["composition"]).capture), {"L"})


if __name__ == "__main__":
    unittest.main()
