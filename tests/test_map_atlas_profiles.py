from pathlib import Path
import sys
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from map_atlas_profiles import map_profiles, merge_families


class DonorProfileTest(unittest.TestCase):
    def setUp(self):
        self.names = [f"gene{i}" for i in range(60)]
        a = np.repeat([20., 1.], 30)
        b = a[::-1]
        self.genes = pd.DataFrame([a, b, a, b], columns=self.names)
        self.meta = pd.DataFrame({"label":["A","B","A","B"], "donor":["1","1","2","2"], "n_cells":[5,10,20,20]})
        self.q = ad.AnnData(sparse.csr_matrix([a, b]),var=pd.DataFrame(index=self.names))

    def test_match_and_exclusion(self):
        result, markers = map_profiles(self.q, self.meta, self.genes, exclude=["gene0"])
        self.assertEqual(result.best.tolist(), ["A", "B"])
        self.assertEqual(result.reference_donors.tolist(), [2,2])
        self.assertNotIn("gene0", markers.gene.to_list())
        self.assertTrue((result.margin > 0).all())

    def test_count_weight_when_merging_within_donor(self):
        meta, genes = merge_families(self.meta, self.genes, {"A":"both","B":"both"})
        self.assertEqual(meta.n_cells.tolist(), [15,40])
        np.testing.assert_allclose(genes.gene0, [(5*20+10)/15,10.5])

    def test_non_integer_counts(self):
        self.q.X[0, 1] = 0.5
        with self.assertRaisesRegex(ValueError, "untransformed"):
            map_profiles(self.q, self.meta, self.genes)


if __name__ == "__main__":
    unittest.main()
