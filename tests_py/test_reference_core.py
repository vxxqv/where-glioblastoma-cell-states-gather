import math
import unittest

from python.reference_core import (
    apply_shifts,
    effective_potential,
    fixed_point_binary,
    nonadditivity,
    sigmoid,
)


class ReferenceCoreTests(unittest.TestCase):
    def test_sigmoid_is_stable(self):
        self.assertAlmostEqual(sigmoid(0), 0.5)
        self.assertGreater(sigmoid(1000), 0.999)
        self.assertLess(sigmoid(-1000), 0.001)

    def test_potential_is_monotone(self):
        self.assertGreater(effective_potential(0.1), effective_potential(0.9))
        self.assertTrue(math.isfinite(effective_potential(0.0)))

    def test_selective_shift_does_not_mutate(self):
        rows = [{"a": 0.0, "b": 2.0}, {"a": 1.0, "b": 3.0}]
        shifted = apply_shifts(rows, {"a": -0.5})
        self.assertEqual(rows[0]["a"], 0.0)
        self.assertEqual(shifted[0]["a"], -0.5)
        self.assertEqual(shifted[0]["b"], 2.0)

    def test_fixed_point_converges(self):
        result = fixed_point_binary([-0.2, 0.2], 0.8, [[0, 1], [1, 0]])
        self.assertTrue(result["converged"])
        self.assertTrue(result["global_contraction_sufficient"])
        self.assertTrue(result["locally_stable_sufficient"])
        self.assertTrue(all(0 < p < 1 for p in result["probability"]))
        with self.assertRaisesRegex(ValueError, "max_iterations"):
            fixed_point_binary([0.0], 0.0, [[1.0]], max_iterations=0)

    def test_nonadditivity(self):
        self.assertAlmostEqual(nonadditivity(0.5, 0.4, 0.45, 0.3), -0.05)


if __name__ == "__main__":
    unittest.main()
