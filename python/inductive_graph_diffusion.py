import math
from dataclasses import dataclass

import numpy as np
import pandas as pd


EPS = 1e-8


def clip_probability(values):
    return np.clip(np.asarray(values, dtype=float), EPS, 1 - EPS)


def patient_weights(patient_ids):
    ids = np.asarray(patient_ids)
    unique, counts = np.unique(ids, return_counts=True)
    lookup = dict(zip(unique, counts))
    weights = np.asarray([1 / lookup[value] for value in ids], dtype=float)
    return weights / weights.mean()


@dataclass
class LogisticModel:
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray

    def predict(self, x):
        z = (np.asarray(x, dtype=float) - self.center) / self.scale
        design = np.column_stack([np.ones(len(z)), z])
        linear = np.clip(design @ self.coefficients, -30, 30)
        return clip_probability(1 / (1 + np.exp(-linear)))


def fit_logistic(x, y, weights, penalty=1.0, maximum_iterations=80):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    weights = np.asarray(weights, dtype=float)
    center = np.average(x, axis=0, weights=weights)
    scale = np.sqrt(np.average((x - center) ** 2, axis=0, weights=weights))
    scale = np.where(scale < 1e-8, 1.0, scale)
    z = (x - center) / scale
    design = np.column_stack([np.ones(len(z)), z])
    coefficients = np.zeros(design.shape[1], dtype=float)
    regularizer = np.diag(np.r_[0.0, np.repeat(penalty, design.shape[1] - 1)])
    for _ in range(maximum_iterations):
        linear = np.clip(design @ coefficients, -30, 30)
        probability = clip_probability(1 / (1 + np.exp(-linear)))
        variance = weights * probability * (1 - probability)
        gradient = design.T @ (weights * (probability - y)) + regularizer @ coefficients
        hessian = design.T @ (design * variance[:, None]) + regularizer
        try:
            step = np.linalg.solve(hessian, gradient)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(hessian) @ gradient
        coefficients -= step
        if np.max(np.abs(step)) < 1e-8:
            break
    return LogisticModel(center, scale, coefficients)


def fit_probability_calibrator(y, probability, patient_ids):
    p = clip_probability(probability)
    logit = np.log(p / (1 - p))[:, None]
    return fit_logistic(logit, y, patient_weights(patient_ids), penalty=1e-6)


def apply_probability_calibrator(model, probability):
    p = clip_probability(probability)
    logit = np.log(p / (1 - p))[:, None]
    return model.predict(logit)


@dataclass
class SpatialGraph:
    neighbours: np.ndarray
    section_indices: list

    @property
    def maximum_k(self):
        return self.neighbours.shape[1]

    def apply(self, values, k):
        return np.asarray(values, dtype=float)[self.neighbours[:, :k]].mean(axis=1)


def build_spatial_graph(frame, maximum_k=12, chunk_size=512):
    total = len(frame)
    neighbours = np.empty((total, maximum_k), dtype=np.int64)
    section_indices = []
    for _, section in frame.groupby("sample_id", sort=False):
        global_indices = section.index.to_numpy(dtype=np.int64)
        coordinates = section[["x_coord", "y_coord"]].to_numpy(dtype=float)
        local_k = min(maximum_k, len(section) - 1)
        if local_k < 1:
            neighbours[global_indices] = global_indices[:, None]
            section_indices.append(global_indices)
            continue
        selected = np.empty((len(section), local_k), dtype=np.int64)
        squared_norm = np.sum(coordinates * coordinates, axis=1)
        for start in range(0, len(section), chunk_size):
            stop = min(start + chunk_size, len(section))
            distances = squared_norm[start:stop, None] + squared_norm[None, :] - 2 * coordinates[start:stop] @ coordinates.T
            rows = np.arange(stop - start)
            distances[rows, np.arange(start, stop)] = np.inf
            candidates = np.argpartition(distances, local_k - 1, axis=1)[:, :local_k]
            candidate_distances = np.take_along_axis(distances, candidates, axis=1)
            order = np.argsort(candidate_distances, axis=1)
            selected[start:stop] = np.take_along_axis(candidates, order, axis=1)
        selected_global = global_indices[selected]
        if local_k < maximum_k:
            padding = np.repeat(selected_global[:, -1:], maximum_k - local_k, axis=1)
            selected_global = np.column_stack([selected_global, padding])
        neighbours[global_indices] = selected_global
        section_indices.append(global_indices)
    return SpatialGraph(neighbours, section_indices)


def diffuse(probability, graph, k, alpha, mode="uncertainty_gated", tolerance=1e-7, maximum_iterations=200):
    source = clip_probability(probability)
    if alpha <= 0:
        return source.copy(), 0
    if mode == "uncertainty_gated":
        local_alpha = alpha * 4 * source * (1 - source)
    else:
        local_alpha = np.repeat(alpha, len(source))
    estimate = source.copy()
    for iteration in range(1, maximum_iterations + 1):
        updated = (1 - local_alpha) * source + local_alpha * graph.apply(estimate, k)
        if np.max(np.abs(updated - estimate)) < tolerance:
            return clip_probability(updated), iteration
        estimate = updated
    return clip_probability(estimate), maximum_iterations


def log_loss(y, probability, weights=None):
    y = np.asarray(y, dtype=float)
    p = clip_probability(probability)
    values = -(y * np.log(p) + (1 - y) * np.log(1 - p))
    return float(np.average(values, weights=weights))


def brier_score(y, probability, weights=None):
    values = (np.asarray(y, dtype=float) - np.asarray(probability, dtype=float)) ** 2
    return float(np.average(values, weights=weights))


def auroc(y, probability, weights=None):
    y = np.asarray(y, dtype=int)
    p = np.asarray(probability, dtype=float)
    if weights is None:
        weights = np.ones(len(y), dtype=float)
    weights = np.asarray(weights, dtype=float)
    order = np.argsort(p, kind="mergesort")
    y = y[order]
    p = p[order]
    weights = weights[order]
    positive_total = weights[y == 1].sum()
    negative_total = weights[y == 0].sum()
    if positive_total == 0 or negative_total == 0:
        return float("nan")
    concordance = 0.0
    negative_below = 0.0
    start = 0
    while start < len(y):
        stop = start + 1
        while stop < len(y) and p[stop] == p[start]:
            stop += 1
        group_positive = weights[start:stop][y[start:stop] == 1].sum()
        group_negative = weights[start:stop][y[start:stop] == 0].sum()
        concordance += group_positive * (negative_below + 0.5 * group_negative)
        negative_below += group_negative
        start = stop
    return float(concordance / (positive_total * negative_total))


def average_precision(y, probability, weights=None):
    y = np.asarray(y, dtype=int)
    p = np.asarray(probability, dtype=float)
    if weights is None:
        weights = np.ones(len(y), dtype=float)
    weights = np.asarray(weights, dtype=float)
    positive_total = weights[y == 1].sum()
    if positive_total == 0:
        return float("nan")
    order = np.argsort(-p, kind="mergesort")
    y = y[order]
    weights = weights[order]
    true_positive = np.cumsum(weights * y)
    false_positive = np.cumsum(weights * (1 - y))
    precision = true_positive / np.maximum(true_positive + false_positive, EPS)
    return float(np.sum(precision * weights * y) / positive_total)


def expected_calibration_error(y, probability, weights=None, bins=10):
    y = np.asarray(y, dtype=float)
    p = np.asarray(probability, dtype=float)
    if weights is None:
        weights = np.ones(len(y), dtype=float)
    weights = np.asarray(weights, dtype=float)
    edges = np.linspace(0, 1, bins + 1)
    assignments = np.minimum(np.digitize(p, edges[1:-1]), bins - 1)
    total = weights.sum()
    value = 0.0
    for group in range(bins):
        selected = assignments == group
        if not selected.any():
            continue
        group_weight = weights[selected].sum()
        observed = np.average(y[selected], weights=weights[selected])
        predicted = np.average(p[selected], weights=weights[selected])
        value += group_weight / total * abs(observed - predicted)
    return float(value)


def metric_record(y, probability, patient_ids):
    weights = patient_weights(patient_ids)
    return {
        "log_loss": log_loss(y, probability, weights),
        "brier": brier_score(y, probability, weights),
        "auroc": auroc(y, probability, weights),
        "average_precision": average_precision(y, probability, weights),
        "ece": expected_calibration_error(y, probability, weights),
    }


def patient_metric_frame(frame, probability_column):
    rows = []
    for patient, group in frame.groupby("patient_id", sort=False):
        record = metric_record(group["mes_dominant"], group[probability_column], group["patient_id"])
        record["patient_id"] = patient
        record["n_locations"] = len(group)
        record["prevalence"] = float(group["mes_dominant"].mean())
        rows.append(record)
    return pd.DataFrame(rows)


def exact_sign_test(improvements):
    values = np.asarray(improvements, dtype=float)
    values = values[np.abs(values) > 1e-12]
    if len(values) == 0:
        return 1.0
    successes = int(np.sum(values > 0))
    probability = sum(math.comb(len(values), value) for value in range(successes, len(values) + 1)) / (2 ** len(values))
    return float(min(1.0, probability))


def bootstrap_patient_difference(patient_frame, first, second, repetitions=5000, seed=20260901):
    rng = np.random.default_rng(seed)
    differences = patient_frame[first].to_numpy(dtype=float) - patient_frame[second].to_numpy(dtype=float)
    differences = differences[np.isfinite(differences)]
    if len(differences) == 0:
        return {
            "mean_difference": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "patients_improved": 0,
            "patients_total": 0,
            "sign_test_p": float("nan"),
        }
    samples = rng.choice(differences, size=(repetitions, len(differences)), replace=True).mean(axis=1)
    return {
        "mean_difference": float(differences.mean()),
        "ci_low": float(np.quantile(samples, 0.025)),
        "ci_high": float(np.quantile(samples, 0.975)),
        "patients_improved": int(np.sum(differences > 0)),
        "patients_total": int(len(differences)),
        "sign_test_p": exact_sign_test(differences),
    }
