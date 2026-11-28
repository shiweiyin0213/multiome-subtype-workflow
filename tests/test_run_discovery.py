"""Clustering precedes the independent annotation stage."""

import json
from pathlib import Path
import sys
import tempfile
import subprocess
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import run_discovery


class DiscoveryDriverTest(unittest.TestCase):
    def test_help_works_on_both_entry_points(self):
        for name in ["run_discovery.py", "run_dataset.py"]:
            help_text = subprocess.check_output(
                [sys.executable, str(SCRIPTS / name), "--help"], text=True
            )
            self.assertIn("80% graph resamples", help_text)

    def test_default_does_fresh_fits_and_report(self):
        probes = []

        def capture(out, name, command):
            probes.append((name, list(map(str, command))))

        with tempfile.TemporaryDirectory() as tmp:
            argv = [
                "driver",
                "--out",
                tmp,
                "--sample",
                "example",
                "--h5",
                "/example.h5",
                "--input-kind",
                "cellbender",
                "--assay",
                "whole-cell",
                "--tissue",
                "sarcoma",
            ]
            with (
                patch.object(sys, "argv", argv),
                patch(
                    "select_references.inspect_h5",
                    return_value={"detected_species": "human"},
                ),
                patch.object(run_discovery, "execute", capture),
            ):
                run_discovery.main()
            info = json.loads((Path(tmp) / "discovery_input.json").read_text())
        self.assertEqual(info["input_kind"], "cellbender")
        self.assertEqual([i[0] for i in probes], ["qc", "broad", "subgroups", "annotate", "report"])
        self.assertEqual(probes[0][1][probes[0][1].index("--species") + 1], "human")
        self.assertEqual(probes[1][1][probes[1][1].index("--stage") + 1], "broad")
        self.assertEqual(probes[2][1][probes[2][1].index("--stage") + 1], "subgroups")
        self.assertFalse(
            any("atlas" in str(cmd) or "map_atlas" in str(cmd) for _, cmd in probes)
        )

    def test_mixed_species_does_not_start_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            argv = [
                "driver",
                "--out",
                tmp,
                "--sample",
                "example",
                "--h5",
                "/example.h5",
                "--input-kind",
                "cellranger",
                "--assay",
                "whole-cell",
            ]
            with (
                patch.object(sys, "argv", argv),
                patch(
                    "select_references.inspect_h5",
                    return_value={"detected_species": "mixed_or_conflicting"},
                ),
                patch.object(run_discovery, "execute") as execute,
                self.assertRaises(SystemExit),
            ):
                run_discovery.main()
            execute.assert_not_called()


if __name__ == "__main__":
    unittest.main()
