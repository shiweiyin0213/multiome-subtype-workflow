import json
from pathlib import Path
import sys
import tempfile
import unittest
from argparse import Namespace

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from reference_annotations import fingerprint, run, validate
from reference_report import composition


class ReferenceTablesTest(unittest.TestCase):
    def test_duplicate_or_missing_call_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p / "metadata.json").write_text("{}")
            for rows in ("a\tx\t0.9\tcalled\na\tz\t0.7\tcalled\n", "a\t\t\tcalled\n", "a\tx\t0.9\tcalled\n"):
                (p / "predictions.tsv").write_text("barcode\tlabel\tscore\tstatus\n" + rows)
                with self.assertRaises(ValueError):
                    validate(p, {"a", "b"})

    def test_within_cluster_denominator_includes_out_of_scope(self):
        data = pd.DataFrame({"cluster": ["c", "c", "c"], "label": ["T", "", ""],
                             "status": ["called", "out_of_scope", "unassigned"]})
        tab = composition(data, ["cluster"])
        self.assertListEqual(tab.group_n.tolist(), [3, 3, 3])
        self.assertAlmostEqual(tab.percent.sum(), 100)

    def test_disable_replaces_old_snapshot_and_detects_changes(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p / "analysis").mkdir()
            (p / "qc").mkdir()
            (p / "discovery_input.json").write_text("{}")
            (p / "analysis/broad_cells.tsv").write_text("barcode\tbroad_label\na\timmune\n")
            (p / "qc/qc_cells.tsv.gz").write_bytes(b"abc")
            run(Namespace(results=p, methods="none"))
            state = json.loads((p / "annotations/current.json").read_text())
            self.assertEqual(state["methods"]["celltypist"]["status"], "disabled")
            self.assertEqual(state["fingerprint"], fingerprint(p))
            (p / "analysis/broad_cells.tsv").write_text("barcode\tbroad_label\na\tother\n")
            self.assertNotEqual(state["fingerprint"], fingerprint(p))
