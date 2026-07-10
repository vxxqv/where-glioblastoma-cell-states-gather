import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from inductive_graph_diffusion import build_spatial_graph
from inductive_graph_diffusion import brier_score
from inductive_graph_diffusion import log_loss
from spatial_gain import join_predictions
from spatial_gain import moran_ratio


def read(path):
    return pd.read_csv(path, sep="\t")


def ranks(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="mergesort")
    ranked = np.empty(len(values), dtype=float)
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and values[order[stop]] == values[order[start]]:
            stop += 1
        ranked[order[start:stop]] = (start + stop - 1) / 2 + 1
        start = stop
    return ranked


def spearman(first, second):
    first_rank = ranks(first)
    second_rank = ranks(second)
    return float(np.corrcoef(first_rank, second_rank)[0, 1])


def permutation_test(first, second, repetitions=9999, seed=20260904):
    keep = np.isfinite(first) & np.isfinite(second)
    first = np.asarray(first)[keep]
    second = np.asarray(second)[keep]
    observed = spearman(first, second)
    rng = np.random.default_rng(seed)
    null = np.empty(repetitions, dtype=float)
    for repetition in range(repetitions):
        null[repetition] = spearman(first, rng.permutation(second))
    p_value = float((1 + np.sum(np.abs(null) >= abs(observed))) / (repetitions + 1))
    return observed, p_value, float(null.mean()), float(null.std(ddof=1))


def bootstrap_correlation(first, second, repetitions=10000, seed=20260905):
    keep = np.isfinite(first) & np.isfinite(second)
    first = np.asarray(first)[keep]
    second = np.asarray(second)[keep]
    rng = np.random.default_rng(seed)
    values = []
    while len(values) < repetitions:
        indices = rng.integers(0, len(first), len(first))
        value = spearman(first[indices], second[indices])
        if np.isfinite(value):
            values.append(value)
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def adjusted_bh(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    adjusted = np.empty(len(values), dtype=float)
    running = 1.0
    for position in range(len(values) - 1, -1, -1):
        index = order[position]
        running = min(running, values[index] * len(values) / (position + 1))
        adjusted[index] = running
    return adjusted


def leave_one_out_range(first, second):
    keep = np.isfinite(first) & np.isfinite(second)
    first = np.asarray(first)[keep]
    second = np.asarray(second)[keep]
    values = [spearman(np.delete(first, index), np.delete(second, index)) for index in range(len(first))]
    return float(np.min(values)), float(np.max(values))


def patient_rows(cohort, frame):
    rows = []
    for patient, group in frame.groupby("patient_id", sort=False):
        group = group.reset_index(drop=True)
        graph = build_spatial_graph(group, maximum_k=12)
        label = group["mes_dominant"].to_numpy(dtype=float)
        continuous = group["mes_probability"].to_numpy(dtype=float).copy()
        for _, section in group.groupby("sample_id", sort=False):
            indices = section.index.to_numpy(dtype=int)
            label[indices] -= label[indices].mean()
            continuous[indices] -= continuous[indices].mean()
        row = {
            "cohort": cohort,
            "patient_id": patient,
            "n_locations": len(group),
            "continuous_mes_spatial_organization": moran_ratio(continuous, graph, 8),
            "log_loss_gain": log_loss(group["mes_dominant"], group["local_probability"]) - log_loss(group["mes_dominant"], group["inductive_spatial_probability"]),
            "brier_gain": brier_score(group["mes_dominant"], group["local_probability"]) - brier_score(group["mes_dominant"], group["inductive_spatial_probability"]),
        }
        for k in [4, 8, 12]:
            row[f"mes_spatial_organization_k{k}"] = moran_ratio(label, graph, k)
        rows.append(row)
    return rows


def main():
    sonpatki = read(ROOT / "data_processed" / "sonpatki_2026" / "canonical_features.tsv.gz")
    greenwald = read(ROOT / "data_processed" / "combined" / "canonical_features.tsv.gz")
    ren = read(ROOT / "data_processed" / "ren_2023" / "canonical_replication_features.tsv.gz")
    discovery = read(ROOT / "models" / "inductive_graph" / "sonpatki_nested_predictions.tsv.gz")
    external = read(ROOT / "models" / "inductive_graph" / "external_predictions.tsv.gz")
    frames = {
        "sonpatki": join_predictions(sonpatki, discovery),
        "greenwald": join_predictions(greenwald, external[external["cohort"] == "greenwald"].drop(columns="cohort")),
        "ren": join_predictions(ren, external[external["cohort"] == "ren"].drop(columns="cohort")),
    }
    patient_frame = pd.DataFrame([row for cohort, frame in frames.items() for row in patient_rows(cohort, frame)])
    summary_rows = []
    for measure, column in [("binary_mes_dominance", "mes_spatial_organization_k8"), ("continuous_mes_probability", "continuous_mes_spatial_organization")]:
        for group_name, group in [("discovery", patient_frame[patient_frame["cohort"] == "sonpatki"]), ("external", patient_frame[patient_frame["cohort"] != "sonpatki"]), ("all", patient_frame)]:
            observed, p_value, null_mean, null_sd = permutation_test(group[column].to_numpy(), group["log_loss_gain"].to_numpy(), seed=20260904 + len(summary_rows))
            ci_low, ci_high = bootstrap_correlation(group[column].to_numpy(), group["log_loss_gain"].to_numpy(), seed=20261004 + len(summary_rows))
            summary_rows.append({
                "spatial_measure": measure,
                "patient_set": group_name,
                "n_patients": int(np.sum(np.isfinite(group[column]) & np.isfinite(group["log_loss_gain"]))),
                "spearman_rho": observed,
                "ci_low": ci_low,
                "ci_high": ci_high,
                "permutation_p": p_value,
                "null_mean": null_mean,
                "null_standard_deviation": null_sd,
            })
    external = patient_frame[patient_frame["cohort"] != "sonpatki"]
    robustness_rows = []
    for k in [4, 8, 12]:
        for metric in ["log_loss_gain", "brier_gain"]:
            spatial = external[f"mes_spatial_organization_k{k}"].to_numpy()
            gain = external[metric].to_numpy()
            rho, p_value, _, _ = permutation_test(spatial, gain, seed=20262004 + len(robustness_rows))
            minimum, maximum = leave_one_out_range(spatial, gain)
            robustness_rows.append({
                "k": k,
                "gain_metric": metric,
                "n_patients": int(np.sum(np.isfinite(spatial) & np.isfinite(gain))),
                "spearman_rho": rho,
                "permutation_p": p_value,
                "leave_one_out_rho_min": minimum,
                "leave_one_out_rho_max": maximum,
            })
    robustness = pd.DataFrame(robustness_rows)
    robustness["bh_q"] = adjusted_bh(robustness["permutation_p"].to_numpy())
    main_directory = ROOT / "tables" / "main"
    supplementary_directory = ROOT / "tables" / "supplementary"
    log_directory = ROOT / "logs"
    for directory in [main_directory, supplementary_directory, log_directory]:
        directory.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(main_directory / "spatial_gain_mechanism.tsv", sep="\t", index=False)
    patient_frame.to_csv(supplementary_directory / "spatial_gain_patient_data.tsv", sep="\t", index=False)
    robustness.to_csv(supplementary_directory / "spatial_gain_robustness.tsv", sep="\t", index=False)
    audit = {
        "primary_patient_set": "external",
        "primary_neighbourhood": 8,
        "primary_spatial_organization": "section-centered binary MES dominance Moran ratio",
        "sensitivity_spatial_organization": "section-centered continuous MES probability Moran ratio",
        "prediction_gain": "local log loss minus inductive spatial log loss",
        "inference": "two-sided patient-label permutation test",
        "permutations": 9999,
        "bootstrap_repetitions": 10000,
        "exploratory": True,
    }
    (log_directory / "spatial_gain_mechanism_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(patient_frame.to_string(index=False))
    print(summary.to_string(index=False))
    print(robustness.to_string(index=False))


if __name__ == "__main__":
    main()
