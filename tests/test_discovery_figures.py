"""Regressions for read-count assays with unavailable mitochondrial and droplet metrics."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
try:
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from discovery_figures import plot_qc
    from discovery_report import qc_depth
except ImportError as error:
    raise unittest.SkipTest(f"Scientific figure dependencies unavailable: {error}") from error


class PlateReportTests(unittest.TestCase):
    def setUp(self):
        self.qc = pd.DataFrame(
            {
                "barcode": ["well-A", "well-B", "well-C"],
                "nCount_RNA": [350, 500, 900],
                "nFeature_RNA": [100, 250, 360],
                "percent.mt": [np.nan] * 3,
                "retained_flag": [False, True, True],
            }
        )

    def test_qc_displays_only_measured_metrics_in_read_units(self):
        flow = pd.DataFrame(
            {
                "step": [
                    "input_counts",
                    "after_min_features",
                    "mitochondrial_filter_not_assessed",
                    "doublets_not_assessed",
                    "retained_cells",
                ],
                "n": [3, 2, 2, 2, 2],
            }
        )
        with patch("discovery_figures.save") as save:
            plot_qc(self.qc, flow, 200, None, "example", count_unit="reads")
        fig = save.call_args.args[0]
        self.addCleanup(plt.close, fig)
        self.assertEqual([ax.get_xlabel() for ax in fig.axes], ["Profiles remaining", "RNA reads", "Detected genes"])
        stage_names = [t.get_text() for t in fig.axes[0].get_yticklabels()]
        self.assertEqual(stage_names, ["Input profiles", "Gene filter", "Final retained"])

    def test_missing_mitochondrial_fraction_still_allows_depth_summary(self):
        cells = pd.DataFrame({"barcode": ["well-B", "well-C"], "broad_label": ["group", "group"]})
        depths = qc_depth(cells, self.qc)
        self.assertEqual(depths.n_cells.iloc[0], 2)
        self.assertEqual(depths.nCount_RNA.iloc[0], 700)
        self.assertNotIn("percent.mt", depths)


if __name__ == "__main__":
    unittest.main()
