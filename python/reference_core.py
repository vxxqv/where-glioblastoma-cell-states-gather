from __future__ import annotations

from copy import deepcopy
from math import exp, isfinite, log


def sigmoid(x: float) -> float:
    if x >= 0:
        z = exp(-x)
        return 1.0 / (1.0 + z)
    z = exp(x)
    return z / (1.0 + z)


def effective_potential(probability: float, epsilon: float = 1e-8) -> float:
    if not isfinite(probability) or not 0.0 <= probability <= 1.0:
        raise ValueError("probability must lie in [0,1]")
    if not isfinite(epsilon) or epsilon <= 0.0:
        raise ValueError("epsilon must be positive")
    return -log(probability + epsilon)


def row_normalize(matrix: list[list[float]]) -> list[list[float]]:
    if not matrix or any(len(row) != len(matrix) for row in matrix):
        raise ValueError("adjacency must be a non-empty square matrix")
    if any(not isfinite(value) or value < 0.0 for row in matrix for value in row):
        raise ValueError("adjacency weights must be finite and non-negative")
    out = []
    for row in matrix:
        total = sum(row)
        if total <= 0:
            raise ValueError("adjacency contains an isolated row")
        out.append([value / total for value in row])
    return out


def matvec(matrix: list[list[float]], vector: list[float]) -> list[float]:
    if any(len(row) != len(vector) for row in matrix):
        raise ValueError("matrix and vector dimensions differ")
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def apply_shifts(rows: list[dict[str, float]], shifts: dict[str, float]) -> list[dict[str, float]]:
    out = deepcopy(rows)
    for name, shift in shifts.items():
        if any(name not in row for row in out):
            raise KeyError(name)
        for row in out:
            row[name] += shift
    return out


def fixed_point_binary(
    eta: list[float],
    lag_coefficient: float,
    adjacency: list[list[float]],
    initial: list[float] | None = None,
    damping: float = 0.5,
    tolerance: float = 1e-6,
    max_iterations: int = 1000,
) -> dict[str, object]:
    if not isfinite(lag_coefficient) or any(not isfinite(value) for value in eta):
        raise ValueError("fixed-point parameters must be finite")
    if not isfinite(damping) or not 0.0 < damping <= 1.0:
        raise ValueError("damping must be in (0,1]")
    if not isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be positive")
    if max_iterations < 1:
        raise ValueError("max_iterations must be at least 1")
    w = row_normalize(adjacency)
    if len(eta) != len(w):
        raise ValueError("eta and adjacency dimensions differ")
    probability = list(initial) if initial is not None else [sigmoid(value) for value in eta]
    if len(probability) != len(eta) or any(not isfinite(value) or not 0.0 <= value <= 1.0 for value in probability):
        raise ValueError("initial probabilities are invalid")
    residual = float("inf")
    for iteration in range(1, max_iterations + 1):
        lag = matvec(w, probability)
        proposed = [sigmoid(a + lag_coefficient * b) for a, b in zip(eta, lag)]
        updated = [(1.0 - damping) * a + damping * b for a, b in zip(probability, proposed)]
        residual = max(abs(a - b) for a, b in zip(updated, probability))
        probability = updated
        if residual < tolerance:
            break
    derivative_bound = max(p * (1.0 - p) for p in probability)
    local_norm_bound = (1.0 - damping) + damping * abs(lag_coefficient) * derivative_bound
    return {
        "probability": probability,
        "converged": residual < tolerance,
        "iterations": iteration,
        "residual": residual,
        "global_contraction_sufficient": abs(lag_coefficient) < 4.0,
        "local_norm_bound": local_norm_bound,
        "locally_stable_sufficient": local_norm_bound < 1.0,
    }


def nonadditivity(baseline: float, axis_a: float, axis_b: float, joint: float) -> float:
    return (joint - baseline) - (axis_a - baseline) - (axis_b - baseline)
