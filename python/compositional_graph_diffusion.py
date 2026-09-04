from dataclasses import dataclass

import numpy as np


EPS = 1e-10


def close_composition(values):
    matrix = np.clip(np.asarray(values, dtype=float), EPS, None)
    return matrix / matrix.sum(axis=1, keepdims=True)


def softmax(values):
    matrix = np.asarray(values, dtype=float)
    shifted = matrix - matrix.max(axis=1, keepdims=True)
    exponential = np.exp(shifted)
    return exponential / exponential.sum(axis=1, keepdims=True)


@dataclass
class CompositionalRidge:
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray

    def predict(self, x):
        matrix = (np.asarray(x, dtype=float) - self.center) / self.scale
        design = np.column_stack([np.ones(len(matrix)), matrix])
        clr = design @ self.coefficients
        clr -= clr.mean(axis=1, keepdims=True)
        return softmax(clr)


def fit_compositional_ridge(x, composition, weights, penalty=1.0):
    matrix = np.asarray(x, dtype=float)
    target = close_composition(composition)
    weights = np.asarray(weights, dtype=float)
    center = np.average(matrix, axis=0, weights=weights)
    scale = np.sqrt(np.average((matrix - center) ** 2, axis=0, weights=weights))
    scale = np.where(scale < EPS, 1.0, scale)
    standardized = (matrix - center) / scale
    design = np.column_stack([np.ones(len(standardized)), standardized])
    logarithm = np.log(target)
    clr = logarithm - logarithm.mean(axis=1, keepdims=True)
    weighted_design = design * np.sqrt(weights)[:, None]
    weighted_target = clr * np.sqrt(weights)[:, None]
    regularizer = np.diag(np.r_[0.0, np.repeat(penalty, design.shape[1] - 1)])
    system = weighted_design.T @ weighted_design + regularizer
    right = weighted_design.T @ weighted_target
    try:
        coefficients = np.linalg.solve(system, right)
    except np.linalg.LinAlgError:
        coefficients = np.linalg.pinv(system) @ right
    coefficients -= coefficients.mean(axis=1, keepdims=True)
    return CompositionalRidge(center, scale, coefficients)


def diffuse_composition(source, graph, k, alpha, tolerance=1e-8, maximum_iterations=300):
    anchor = close_composition(source)
    if alpha <= 0:
        return anchor.copy(), 0
    estimate = anchor.copy()
    for iteration in range(1, maximum_iterations + 1):
        updated = (1 - alpha) * anchor + alpha * graph.apply(estimate, k)
        updated = close_composition(updated)
        if np.max(np.abs(updated - estimate)) < tolerance:
            return updated, iteration
        estimate = updated
    return estimate, maximum_iterations


def soft_cross_entropy(target, prediction, weights=None):
    truth = close_composition(target)
    estimate = close_composition(prediction)
    values = -np.sum(truth * np.log(estimate), axis=1)
    return float(np.average(values, weights=weights))


def multiclass_brier(target, prediction, weights=None):
    truth = close_composition(target)
    estimate = close_composition(prediction)
    values = np.sum((truth - estimate) ** 2, axis=1)
    return float(np.average(values, weights=weights))


def jensen_shannon(target, prediction, weights=None):
    truth = close_composition(target)
    estimate = close_composition(prediction)
    midpoint = 0.5 * (truth + estimate)
    values = 0.5 * np.sum(truth * np.log(truth / midpoint), axis=1) + 0.5 * np.sum(estimate * np.log(estimate / midpoint), axis=1)
    return float(np.average(values, weights=weights))


def top_state_accuracy(target, prediction, weights=None):
    truth = np.argmax(np.asarray(target), axis=1)
    estimate = np.argmax(np.asarray(prediction), axis=1)
    return float(np.average(truth == estimate, weights=weights))


def metric_record(target, prediction, patient_ids):
    ids = np.asarray(patient_ids)
    unique, counts = np.unique(ids, return_counts=True)
    lookup = dict(zip(unique, counts))
    weights = np.asarray([1 / lookup[value] for value in ids], dtype=float)
    weights /= weights.mean()
    return {
        "soft_cross_entropy": soft_cross_entropy(target, prediction, weights),
        "multiclass_brier": multiclass_brier(target, prediction, weights),
        "jensen_shannon": jensen_shannon(target, prediction, weights),
        "top_state_accuracy": top_state_accuracy(target, prediction, weights),
    }
