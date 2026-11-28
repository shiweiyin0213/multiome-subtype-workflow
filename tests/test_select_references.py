import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import h5py


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/select_references.py"


class ReferenceSelectionTest(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.h5 = Path(folder.name) / "matrix.h5"
        self.plan = self.h5.with_suffix(".json")

    def matrix(self, ids, types, assemblies=None):
        with h5py.File(self.h5, "w") as h5:
            genes = h5.create_group("matrix/features")
            genes["id"] = ids
            genes["feature_type"] = types
            if assemblies is not None:
                genes["genome"] = assemblies

    def run_cli(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), "--h5", str(self.h5), "--out",
                               str(self.plan), *args], capture_output=True, text=True)

    def test_sarcoma_routes_only_requested_lineages_and_ignores_atac_features(self):
        self.matrix([b"ENSG00000003989", b"peak"], [b"Gene Expression", b"Peaks"], [b"GRCh38", b"mm10"])
        run = self.run_cli("--tissue", "sarcoma", "--lineage", "T", "--lineage", "NK")
        self.assertEqual(run.returncode, 0, run.stderr)
        plan = json.loads(self.plan.read_text())
        self.assertEqual(plan["species"], "human")
        self.assertEqual(plan["rna_genomes"], {"GRCh38": 1})
        self.assertTrue((SCRIPT.parents[1] / plan["example_panel"]).is_file())
        self.assertEqual([entry["id"] for entry in plan["references"]],
                         ["sarcoma_subramanian", "pan_t_zheng", "pan_nk_tang"])
        self.assertNotEqual(self.run_cli("--species", "mouse").returncode, 0)
        self.assertNotEqual(self.run_cli("--tissue", "sarcoma", "--context", "healthy").returncode, 0)

    def test_mouse_id_fallback_and_no_human_atlas(self):
        self.matrix([b"ENSMUSG00000028034.9"], [b"Gene Expression"])
        run = self.run_cli("--tissue", "sarcoma", "--lineage", "T", "--print-species")
        self.assertEqual(run.stdout.strip(), "mouse", run.stderr)
        self.assertEqual(json.loads(self.plan.read_text())["references"], [])
        self.assertIsNone(json.loads(self.plan.read_text())["example_panel"])
        self.assertEqual(self.run_cli("--tissue", "inner ear").returncode, 0)
        self.assertTrue((SCRIPT.parents[1] / json.loads(self.plan.read_text())["example_panel"]).is_file())

    def test_unknown_and_mixed(self):
        self.matrix([b"GAPDH"], [b"Gene Expression"])
        self.assertNotEqual(self.run_cli().returncode, 0)
        self.assertEqual(self.run_cli("--species", "human", "--print-species").stdout.strip(), "human")
        self.matrix([b"ENSG00000003989", b"ENSMUSG00000028034"], [b"Gene Expression"] * 2)
        self.assertNotEqual(self.run_cli().returncode, 0)
        self.assertEqual(json.loads(self.plan.read_text())["species"], "mixed_or_conflicting")
        self.assertNotEqual(self.run_cli("--species", "human").returncode, 0)

    def test_atac_only_rejected(self):
        self.matrix([b"peak"], [b"Peaks"], [b"GRCh38"])
        self.assertNotEqual(self.run_cli("--species", "human").returncode, 0)

    def test_v2_genome_group_and_tumor_specific_selection(self):
        with h5py.File(self.h5, "w") as h5:
            group = h5.create_group("hg19")
            group["genes"] = [b"GAPDH"]
            group["gene_names"] = [b"GAPDH"]
        self.assertEqual(self.run_cli("--tissue", "lung", "--lineage", "T").returncode, 0)
        self.assertEqual(json.loads(self.plan.read_text())["references"], [])
        self.assertEqual(self.run_cli("--tissue", "lung", "--context", "tumor", "--lineage", "T").returncode, 0)
        self.assertEqual([entry["id"] for entry in json.loads(self.plan.read_text())["references"]], ["pan_t_zheng"])


if __name__ == "__main__":
    unittest.main()
