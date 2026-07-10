import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from compositional_graph_diffusion import diffuse_composition
from compositional_graph_diffusion import fit_compositional_ridge
from compositional_graph_diffusion import metric_record
from inductive_graph_diffusion import build_spatial_graph


class CompositionalGraphDiffusionTests(unittest.TestCase):
    def test_predictions_remain_on_simplex(self):
        x = np.asarray([[-2, 0], [-1, 1], [1, -1], [2, 0]], dtype=float)
        y = np.asarray([[.8, .1, .05, .05], [.7, .1, .1, .1], [.1, .1, .2, .6], [.05, .05, .1, .8]])
        model = fit_compositional_ridge(x, y, np.ones(len(y)), penalty=.1)
        prediction = model.predict(x)
        self.assertTrue(np.all(prediction > 0))
        self.assertLess(np.max(np.abs(prediction.sum(axis=1) - 1)), 1e-12)

    def test_diffusion_preserves_simplex(self):
        frame = pd.DataFrame({"sample_id": ["A"] * 6, "x_coord": np.arange(6), "y_coord": np.zeros(6)})
        graph = build_spatial_graph(frame, maximum_k=2)
        source = np.asarray([[.8, .1, .05, .05], [.7, .1, .1, .1], [.2, .2, .3, .3], [.1, .1, .3, .5], [.05, .05, .2, .7], [.05, .05, .1, .8]])
        prediction, iterations = diffuse_composition(source, graph, 2, .65)
        self.assertLess(iterations, 300)
        self.assertLess(np.max(np.abs(prediction.sum(axis=1) - 1)), 1e-12)

    def test_metrics_prefer_exact_prediction(self):
        y = np.asarray([[.7, .1, .1, .1], [.1, .1, .2, .6]])
        exact = metric_record(y, y, np.asarray(["A", "B"]))
        flat = metric_record(y, np.full_like(y, .25), np.asarray(["A", "B"]))
        self.assertLess(exact["soft_cross_entropy"], flat["soft_cross_entropy"])
        self.assertLess(exact["multiclass_brier"], flat["multiclass_brier"])


if __name__ == "__main__":
    unittest.main()
