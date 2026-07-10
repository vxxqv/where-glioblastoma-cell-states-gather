import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from inductive_graph_diffusion import build_spatial_graph
from spatial_gain import join_predictions
from spatial_gain import moran_ratio


class SpatialGainTests(unittest.TestCase):
    def test_positive_spatial_pattern(self):
        frame = pd.DataFrame({"sample_id": ["a"] * 4, "x_coord": [0, 1, 10, 11], "y_coord": [0, 0, 0, 0]})
        graph = build_spatial_graph(frame, maximum_k=1)
        self.assertGreater(moran_ratio(np.array([1, 1, -1, -1]), graph, 1), 0.9)

    def test_join_is_complete(self):
        features = pd.DataFrame({"patient_id": ["p"], "sample_id": ["s"], "feature_id": ["f"], "x_coord": [1.0], "y_coord": [2.0], "mes_probability": [0.7]})
        predictions = pd.DataFrame({"patient_id": ["p"], "sample_id": ["s"], "feature_id": ["f"], "mes_dominant": [1]})
        joined = join_predictions(features, predictions)
        self.assertEqual(joined.loc[0, "x_coord"], 1.0)
        self.assertEqual(joined.loc[0, "mes_probability"], 0.7)


if __name__ == "__main__":
    unittest.main()
