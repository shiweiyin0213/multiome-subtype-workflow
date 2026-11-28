"""Keep unseen measurements distinct from zero and preserve every graph partition in the figure."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
try:
    import matplotlib.pyplot as plt
    import pandas as pd
    from paper_heatmap import render_marker_heatmap
    from discovery_figures import plot_qc_joint, plot_screen
except ImportError as error:
    raise unittest.SkipTest(f"Scientific figure dependencies unavailable: {error}") from error


class HeatmapEvidenceTests(unittest.TestCase):
    def test_markers_measured_rna_and_all_groups(self):
        cell = pd.DataFrame({"barcode": ["a", "b", "c", "d"], "cluster": ["0", "1", "1", "2"],
                             "broad_label": ["X", "Y", "Y", "Unresolved"]})
        de = pd.DataFrame({"cluster": ["0", "1", "1", "2", "2"], "rank": [1, 1, 2, 1, 2],
                           "gene": ["A", "A", "B", "C", "D"], "p_adj": [0.01, 0.001, 0.001, 0.2, 0.01],
                           "avg_log2FC": [2, 1, 3, 8, 2], "pct_in": [.9, .7, .8, .6, .3],
                           "pct_out": [.2, .2, .2, .1, .4]})
        rna = pd.DataFrame({"cluster": ["0", "1", "2", "0", "1"], "gene": ["A", "A", "A", "B", "B"],
                            "pct": [90, 70, 40, 0, 80], "avg_expr": [3., 2., 1., 0., 3.]})
        with tempfile.TemporaryDirectory() as d, patch("paper_heatmap.save") as save:
            archive = Path(d) / "complete.tsv.gz"
            rna.to_csv(archive, sep="\t", index=False)
            result = render_marker_heatmap(cell, de, archive, Path(d) / "hm", genes_per_group=1)
            self.addCleanup(plt.close, save.call_args.args[0])
            self.assertEqual(result["status"], "ok")
            selected = pd.read_csv(result["markers_path"], sep="\t")
            data = pd.read_csv(result["matrix_path"], sep="\t").set_index(["cluster", "gene"])
            self.assertEqual(selected.gene.tolist(), ["A", "B"])
            self.assertEqual(selected.de_rank.tolist(), [1, 2])
            self.assertEqual(len(data), 6)
            self.assertEqual(data.loc[(0, "B"), "avg_expr"], 0)
            self.assertTrue(pd.isna(data.loc[(2, "B"), "avg_expr"]))
            self.assertEqual(data.loc[(2, "B"), "identity"], "Unresolved")
            self.assertAlmostEqual(data.loc[(0, "A"), "z_across_clusters"], (3 / 2) ** .5)
            self.assertEqual(data.loc[(1, "B"), "n_cells"], 2)

    def test_zero_counts_visible_absent_mt_and_unrun_screen(self):
        qc = pd.DataFrame({"nCount_RNA": [0, 900], "nFeature_RNA": [0, 350], "retained_flag": [False, True]})
        with patch("discovery_figures.save") as save:
            plot_qc_joint(qc, 200, None, "qc", count_unit="reads")
            fig = save.call_args.args[0]
            self.addCleanup(plt.close, fig)
            self.assertEqual(len(fig.axes), 1)
            self.assertEqual(fig.axes[0].get_xscale(), "symlog")
            self.assertEqual(fig.axes[0].get_xlabel(), "Library size (reads)")
            save.reset_mock()
            self.assertFalse(plot_screen(qc, "screen"))
            save.assert_not_called()


if __name__ == "__main__":
    unittest.main()
