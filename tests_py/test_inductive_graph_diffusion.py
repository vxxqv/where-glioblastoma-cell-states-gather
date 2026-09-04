import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from inductive_graph_diffusion import build_spatial_graph
from inductive_graph_diffusion import diffuse
from inductive_graph_diffusion import fit_logistic
from inductive_graph_diffusion import metric_record


class InductiveGraphDiffusionTests(unittest.TestCase):
    def test_logistic_probability_and_direction(self):
        x = np.arange(-3, 4, dtype=float)[:, None]
        y = np.asarray([0, 0, 0, 0, 1, 1, 1])
        model = fit_logistic(x, y, np.ones(len(y)), penalty=0.1)
        prediction = model.predict(x)
        self.assertTrue(np.all((prediction > 0) & (prediction < 1)))
        self.assertGreater(prediction[-1], prediction[0])

    def test_diffusion_is_label_free_and_convergent(self):
        frame = pd.DataFrame({"sample_id": ["A"] * 6, "x_coord": np.arange(6), "y_coord": np.zeros(6)})
        graph = build_spatial_graph(frame, maximum_k=2)
        source = np.asarray([0.05, 0.1, 0.2, 0.8, 0.9, 0.95])
        first, iterations = diffuse(source, graph, k=2, alpha=0.65, mode="uncertainty_gated")
        second, _ = diffuse(source, graph, k=2, alpha=0.65, mode="uncertainty_gated")
        self.assertLess(iterations, 200)
        self.assertLess(np.max(np.abs(first - second)), 1e-12)
        self.assertTrue(np.all((first > 0) & (first < 1)))

    def test_metrics_are_well_formed(self):
        y = np.asarray([0, 0, 1, 1])
        p = np.asarray([0.1, 0.2, 0.8, 0.9])
        record = metric_record(y, p, np.asarray(["A", "A", "B", "B"]))
        self.assertEqual(record["auroc"], 1.0)
        self.assertEqual(record["average_precision"], 1.0)
        self.assertLess(record["log_loss"], 0.3)


if __name__ == "__main__":
    unittest.main()
