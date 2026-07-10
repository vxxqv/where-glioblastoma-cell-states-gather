import importlib.util
import unittest
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("spatial_gain_mechanism", ROOT / "scripts" / "21_spatial_gain_mechanism.py")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class SpatialGainMechanismTests(unittest.TestCase):
    def test_spearman_monotone(self):
        first = np.array([1, 2, 3, 4], dtype=float)
        self.assertAlmostEqual(MODULE.spearman(first, first), 1.0)
        self.assertAlmostEqual(MODULE.spearman(first, first[::-1]), -1.0)

    def test_permutation_is_reproducible(self):
        first = np.arange(8, dtype=float)
        second = first ** 2
        self.assertEqual(MODULE.permutation_test(first, second, repetitions=99, seed=3), MODULE.permutation_test(first, second, repetitions=99, seed=3))

    def test_nonfinite_pairs_are_removed(self):
        first = np.array([1.0, 2.0, 3.0, np.nan])
        second = np.array([1.0, 2.0, 3.0, 4.0])
        observed, _, _, _ = MODULE.permutation_test(first, second, repetitions=99, seed=3)
        self.assertAlmostEqual(observed, 1.0)

    def test_bh_is_monotone_in_rank(self):
        adjusted = MODULE.adjusted_bh(np.array([0.01, 0.04, 0.03]))
        self.assertTrue(np.allclose(adjusted, np.array([0.03, 0.04, 0.04])))


if __name__ == "__main__":
    unittest.main()
