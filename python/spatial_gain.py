import numpy as np


def moran_ratio(values, graph, k):
    values = np.asarray(values, dtype=float)
    denominator = float(values @ values)
    if denominator <= 0:
        return float("nan")
    return float(values @ graph.apply(values, k) / denominator)


def join_predictions(features, predictions):
    keys = ["patient_id", "sample_id", "feature_id"]
    retained = keys + ["x_coord", "y_coord"]
    if "mes_probability" in features.columns and "mes_probability" not in predictions.columns:
        retained.append("mes_probability")
    coordinates = features[retained].copy()
    if coordinates.duplicated(keys).any() or predictions.duplicated(keys).any():
        raise ValueError("Prediction keys are not unique")
    combined = predictions.merge(coordinates, on=keys, how="left", validate="one_to_one")
    if combined[["x_coord", "y_coord"]].isna().any().any():
        raise ValueError("Coordinates are missing after prediction join")
    return combined
