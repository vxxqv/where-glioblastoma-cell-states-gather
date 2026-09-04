import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from inductive_graph_diffusion import bootstrap_patient_difference
from inductive_graph_diffusion import apply_probability_calibrator
from inductive_graph_diffusion import build_spatial_graph
from inductive_graph_diffusion import diffuse
from inductive_graph_diffusion import fit_logistic
from inductive_graph_diffusion import fit_probability_calibrator
from inductive_graph_diffusion import log_loss
from inductive_graph_diffusion import metric_record
from inductive_graph_diffusion import patient_metric_frame
from inductive_graph_diffusion import patient_weights


FEATURES = [
    "hypoxia_score",
    "glycolysis_score",
    "mechano_score",
    "myeloid_score",
    "vascular_score",
    "invasive_neuronal_score",
]

CANDIDATES = [
    {"k": k, "alpha": alpha, "mode": mode}
    for k in [4, 8, 12]
    for alpha in [0.35, 0.65, 0.85, 0.93]
    for mode in ["uniform", "uncertainty_gated"]
]


def load_cohort(path):
    frame = pd.read_csv(path, sep="\t")
    required = ["patient_id", "sample_id", "x_coord", "y_coord", "mes_dominant"] + FEATURES
    frame = frame.dropna(subset=required).reset_index(drop=True)
    frame["mes_dominant"] = frame["mes_dominant"].astype(int)
    return frame


def fit_local(train, test):
    model = fit_logistic(
        train[FEATURES].to_numpy(),
        train["mes_dominant"].to_numpy(),
        patient_weights(train["patient_id"]),
        penalty=1.0,
    )
    return model, model.predict(test[FEATURES].to_numpy())


def fit_local_features(train, test, features):
    model = fit_logistic(
        train[features].to_numpy(),
        train["mes_dominant"].to_numpy(),
        patient_weights(train["patient_id"]),
        penalty=1.0,
    )
    return model.predict(test[features].to_numpy())


def tune_candidate(training, graphs):
    folds = []
    for patient in training["patient_id"].unique():
        inner_train = training[training["patient_id"] != patient]
        validation = training[training["patient_id"] == patient]
        _, local_probability = fit_local(inner_train, validation)
        folds.append((patient, validation["mes_dominant"].to_numpy(), local_probability, graphs[patient]))
    scores = []
    for candidate in CANDIDATES:
        losses = []
        iterations = []
        for _, y, local_probability, graph in folds:
            prediction, used_iterations = diffuse(local_probability, graph, **candidate)
            losses.append(log_loss(y, prediction))
            iterations.append(used_iterations)
        scores.append({**candidate, "mean_patient_log_loss": float(np.mean(losses)), "maximum_iterations": int(max(iterations))})
    score_frame = pd.DataFrame(scores).sort_values(
        ["mean_patient_log_loss", "alpha", "k", "mode"],
        ascending=[True, True, True, True],
    )
    return score_frame.iloc[0].to_dict(), score_frame, folds


def nested_discovery(frame, graphs):
    predictions = []
    tuning = []
    for outer_patient in frame["patient_id"].unique():
        start = time.time()
        training = frame[frame["patient_id"] != outer_patient]
        test = frame[frame["patient_id"] == outer_patient].copy()
        chosen, score_frame, folds = tune_candidate(training, graphs)
        inner_y = []
        inner_patient = []
        inner_local = []
        inner_spatial = []
        for patient, y, local_probability, graph in folds:
            spatial_probability, _ = diffuse(
                local_probability,
                graph,
                int(chosen["k"]),
                float(chosen["alpha"]),
                str(chosen["mode"]),
            )
            inner_y.append(y)
            inner_patient.append(np.repeat(patient, len(y)))
            inner_local.append(local_probability)
            inner_spatial.append(spatial_probability)
        inner_y = np.concatenate(inner_y)
        inner_patient = np.concatenate(inner_patient)
        local_calibrator = fit_probability_calibrator(inner_y, np.concatenate(inner_local), inner_patient)
        spatial_calibrator = fit_probability_calibrator(inner_y, np.concatenate(inner_spatial), inner_patient)
        _, local_probability = fit_local(training, test)
        spatial_probability, iterations = diffuse(
            local_probability,
            graphs[outer_patient],
            int(chosen["k"]),
            float(chosen["alpha"]),
            str(chosen["mode"]),
        )
        test["local_probability"] = local_probability
        test["inductive_spatial_probability"] = spatial_probability
        test["calibrated_local_probability"] = apply_probability_calibrator(local_calibrator, local_probability)
        test["calibrated_inductive_spatial_probability"] = apply_probability_calibrator(spatial_calibrator, spatial_probability)
        test["selected_k"] = int(chosen["k"])
        test["selected_alpha"] = float(chosen["alpha"])
        test["selected_mode"] = str(chosen["mode"])
        test["diffusion_iterations"] = iterations
        predictions.append(test)
        score_frame["outer_patient"] = outer_patient
        score_frame["selected"] = False
        selected_index = score_frame.index[0]
        score_frame.loc[selected_index, "selected"] = True
        score_frame["elapsed_seconds"] = time.time() - start
        tuning.append(score_frame)
        print(f"outer_patient={outer_patient} k={int(chosen['k'])} alpha={chosen['alpha']:.2f} mode={chosen['mode']} elapsed={time.time() - start:.1f}", flush=True)
    return pd.concat(predictions, ignore_index=True), pd.concat(tuning, ignore_index=True)


def global_discovery_selection(frame, graphs):
    folds = []
    for patient in frame["patient_id"].unique():
        train = frame[frame["patient_id"] != patient]
        test = frame[frame["patient_id"] == patient]
        _, local_probability = fit_local(train, test)
        folds.append((patient, test["mes_dominant"].to_numpy(), local_probability, graphs[patient]))
    rows = []
    for candidate in CANDIDATES:
        losses = []
        for _, y, local_probability, graph in folds:
            prediction, _ = diffuse(local_probability, graph, **candidate)
            losses.append(log_loss(y, prediction))
        rows.append({**candidate, "mean_patient_log_loss": float(np.mean(losses))})
    scores = pd.DataFrame(rows).sort_values(["mean_patient_log_loss", "alpha", "k", "mode"])
    return scores.iloc[0].to_dict(), scores


def fixed_candidate_cross_fitting(frame, graphs, candidate):
    results = []
    for patient in frame["patient_id"].unique():
        train = frame[frame["patient_id"] != patient]
        test = frame[frame["patient_id"] == patient]
        _, local_probability = fit_local(train, test)
        spatial_probability, _ = diffuse(
            local_probability,
            graphs[patient],
            int(candidate["k"]),
            float(candidate["alpha"]),
            str(candidate["mode"]),
        )
        results.append(pd.DataFrame({
            "patient_id": test["patient_id"].to_numpy(),
            "mes_dominant": test["mes_dominant"].to_numpy(),
            "local_probability": local_probability,
            "inductive_spatial_probability": spatial_probability,
        }))
    return pd.concat(results, ignore_index=True)


def programme_ablation(frame, graphs, candidate):
    rows = []
    configurations = [("all_programmes", FEATURES)] + [(f"without_{feature}", [value for value in FEATURES if value != feature]) for feature in FEATURES]
    for label, features in configurations:
        fold_results = []
        for patient in frame["patient_id"].unique():
            train = frame[frame["patient_id"] != patient]
            test = frame[frame["patient_id"] == patient]
            local_probability = fit_local_features(train, test, features)
            spatial_probability, _ = diffuse(
                local_probability,
                graphs[patient],
                int(candidate["k"]),
                float(candidate["alpha"]),
                str(candidate["mode"]),
            )
            fold = test[["patient_id", "mes_dominant"]].copy()
            fold["probability"] = spatial_probability
            fold_results.append(fold)
        combined = pd.concat(fold_results, ignore_index=True)
        record = metric_record(combined["mes_dominant"], combined["probability"], combined["patient_id"])
        rows.append({"configuration": label, "n_features": len(features), "features": ";".join(features), **record})
    return pd.DataFrame(rows)


def geometry_null(predictions, graphs, repetitions=199, seed=20260901):
    observed_local = []
    observed_spatial = []
    for patient, group in predictions.groupby("patient_id", sort=False):
        observed_local.append(log_loss(group["mes_dominant"], group["local_probability"]))
        observed_spatial.append(log_loss(group["mes_dominant"], group["inductive_spatial_probability"]))
    observed_gain = float(np.mean(observed_local) - np.mean(observed_spatial))
    rng = np.random.default_rng(seed)
    null_gains = []
    for repetition in range(repetitions):
        local_losses = []
        spatial_losses = []
        for patient, group in predictions.groupby("patient_id", sort=False):
            graph = graphs[patient]
            q = group["local_probability"].to_numpy()
            shuffled = np.empty_like(q)
            inverse = np.empty(len(q), dtype=np.int64)
            for indices in graph.section_indices:
                permutation = rng.permutation(indices)
                shuffled[indices] = q[permutation]
                inverse[permutation] = indices
            candidate = {
                "k": int(group["selected_k"].iloc[0]),
                "alpha": float(group["selected_alpha"].iloc[0]),
                "mode": str(group["selected_mode"].iloc[0]),
            }
            randomized, _ = diffuse(shuffled, graph, **candidate)
            restored = randomized[inverse]
            local_losses.append(log_loss(group["mes_dominant"], q))
            spatial_losses.append(log_loss(group["mes_dominant"], restored))
        null_gains.append(float(np.mean(local_losses) - np.mean(spatial_losses)))
        if (repetition + 1) % 10 == 0:
            print(f"geometry_null={repetition + 1}/{repetitions}", flush=True)
    p_value = (1 + np.sum(np.asarray(null_gains) >= observed_gain)) / (repetitions + 1)
    return pd.DataFrame({"repetition": np.arange(1, repetitions + 1), "null_log_loss_gain": null_gains}), {
        "observed_log_loss_gain": observed_gain,
        "null_mean": float(np.mean(null_gains)),
        "null_standard_deviation": float(np.std(null_gains, ddof=1)),
        "empirical_p_value": float(p_value),
        "repetitions": repetitions,
    }


def external_transfer(discovery, external_frames, external_graphs, selected, discovery_cross_fitted):
    model, _ = fit_local(discovery, discovery.iloc[:1])
    local_calibrator = fit_probability_calibrator(
        discovery_cross_fitted["mes_dominant"],
        discovery_cross_fitted["local_probability"],
        discovery_cross_fitted["patient_id"],
    )
    spatial_calibrator = fit_probability_calibrator(
        discovery_cross_fitted["mes_dominant"],
        discovery_cross_fitted["inductive_spatial_probability"],
        discovery_cross_fitted["patient_id"],
    )
    predictions = []
    summaries = []
    for cohort, frame in external_frames.items():
        local_probability = model.predict(frame[FEATURES].to_numpy())
        spatial_probability, iterations = diffuse(
            local_probability,
            external_graphs[cohort],
            int(selected["k"]),
            float(selected["alpha"]),
            str(selected["mode"]),
        )
        result = frame.copy()
        result["cohort"] = cohort
        result["local_probability"] = local_probability
        result["inductive_spatial_probability"] = spatial_probability
        result["calibrated_local_probability"] = apply_probability_calibrator(local_calibrator, local_probability)
        result["calibrated_inductive_spatial_probability"] = apply_probability_calibrator(spatial_calibrator, spatial_probability)
        predictions.append(result)
        for method, column in [
            ("local", "local_probability"),
            ("inductive_spatial", "inductive_spatial_probability"),
            ("calibrated_local", "calibrated_local_probability"),
            ("calibrated_inductive_spatial", "calibrated_inductive_spatial_probability"),
        ]:
            record = metric_record(result["mes_dominant"], result[column], result["patient_id"])
            summaries.append({"cohort": cohort, "method": method, "n_patients": result["patient_id"].nunique(), "n_locations": len(result), "iterations": iterations, **record})
    return pd.concat(predictions, ignore_index=True), pd.DataFrame(summaries)


def main():
    paths = {
        "sonpatki": ROOT / "data_processed" / "sonpatki_2026" / "canonical_features.tsv.gz",
        "greenwald": ROOT / "data_processed" / "combined" / "canonical_features.tsv.gz",
        "ren": ROOT / "data_processed" / "ren_2023" / "canonical_replication_features.tsv.gz",
    }
    for path in paths.values():
        if not path.exists():
            raise FileNotFoundError(path)
    cohorts = {name: load_cohort(path) for name, path in paths.items()}
    graphs = {}
    for cohort, frame in cohorts.items():
        if cohort == "sonpatki":
            graphs[cohort] = {
                patient: build_spatial_graph(group.reset_index(drop=True), maximum_k=12)
                for patient, group in frame.groupby("patient_id", sort=False)
            }
        else:
            graphs[cohort] = build_spatial_graph(frame.reset_index(drop=True), maximum_k=12)
        print(f"graph_ready={cohort} locations={len(frame)}", flush=True)
    discovery_predictions, nested_tuning = nested_discovery(cohorts["sonpatki"], graphs["sonpatki"])
    local_metrics = metric_record(discovery_predictions["mes_dominant"], discovery_predictions["local_probability"], discovery_predictions["patient_id"])
    spatial_metrics = metric_record(discovery_predictions["mes_dominant"], discovery_predictions["inductive_spatial_probability"], discovery_predictions["patient_id"])
    calibrated_local_metrics = metric_record(discovery_predictions["mes_dominant"], discovery_predictions["calibrated_local_probability"], discovery_predictions["patient_id"])
    calibrated_spatial_metrics = metric_record(discovery_predictions["mes_dominant"], discovery_predictions["calibrated_inductive_spatial_probability"], discovery_predictions["patient_id"])
    performance = pd.DataFrame([
        {"cohort": "sonpatki", "validation": "nested_leave_one_patient_out", "method": "local", "n_patients": discovery_predictions["patient_id"].nunique(), "n_locations": len(discovery_predictions), **local_metrics},
        {"cohort": "sonpatki", "validation": "nested_leave_one_patient_out", "method": "inductive_spatial", "n_patients": discovery_predictions["patient_id"].nunique(), "n_locations": len(discovery_predictions), **spatial_metrics},
        {"cohort": "sonpatki", "validation": "nested_leave_one_patient_out", "method": "calibrated_local", "n_patients": discovery_predictions["patient_id"].nunique(), "n_locations": len(discovery_predictions), **calibrated_local_metrics},
        {"cohort": "sonpatki", "validation": "nested_leave_one_patient_out", "method": "calibrated_inductive_spatial", "n_patients": discovery_predictions["patient_id"].nunique(), "n_locations": len(discovery_predictions), **calibrated_spatial_metrics},
    ])
    local_patient = patient_metric_frame(discovery_predictions, "local_probability").add_prefix("local_").rename(columns={"local_patient_id": "patient_id"})
    spatial_patient = patient_metric_frame(discovery_predictions, "inductive_spatial_probability").add_prefix("spatial_").rename(columns={"spatial_patient_id": "patient_id"})
    patient_comparison = local_patient.merge(spatial_patient, on="patient_id")
    inference_rows = []
    for metric in ["log_loss", "brier", "ece"]:
        result = bootstrap_patient_difference(patient_comparison, f"local_{metric}", f"spatial_{metric}")
        inference_rows.append({"metric": metric, "positive_favours_inductive_spatial": True, **result})
    for metric in ["auroc", "average_precision"]:
        result = bootstrap_patient_difference(patient_comparison, f"spatial_{metric}", f"local_{metric}")
        inference_rows.append({"metric": metric, "positive_favours_inductive_spatial": True, **result})
    inference = pd.DataFrame(inference_rows)
    selected, global_scores = global_discovery_selection(cohorts["sonpatki"], graphs["sonpatki"])
    discovery_cross_fitted = fixed_candidate_cross_fitting(cohorts["sonpatki"], graphs["sonpatki"], selected)
    null_frame, null_summary = geometry_null(discovery_predictions, graphs["sonpatki"])
    external_predictions, external_performance = external_transfer(
        cohorts["sonpatki"],
        {"greenwald": cohorts["greenwald"], "ren": cohorts["ren"]},
        {"greenwald": graphs["greenwald"], "ren": graphs["ren"]},
        selected,
        discovery_cross_fitted,
    )
    ablation = programme_ablation(cohorts["sonpatki"], graphs["sonpatki"], selected)
    external_patient_rows = []
    for (cohort, patient), group in external_predictions.groupby(["cohort", "patient_id"], sort=False):
        for method, column in [("local", "local_probability"), ("inductive_spatial", "inductive_spatial_probability")]:
            record = metric_record(group["mes_dominant"], group[column], group["patient_id"])
            external_patient_rows.append({"cohort": cohort, "patient_id": patient, "method": method, "n_locations": len(group), **record})
    external_patient = pd.DataFrame(external_patient_rows)
    main_tables = ROOT / "tables" / "main"
    supplementary_tables = ROOT / "tables" / "supplementary"
    model_directory = ROOT / "models" / "inductive_graph"
    log_directory = ROOT / "logs"
    for directory in [main_tables, supplementary_tables, model_directory, log_directory]:
        directory.mkdir(parents=True, exist_ok=True)
    performance.to_csv(main_tables / "inductive_graph_performance.tsv", sep="\t", index=False)
    inference.to_csv(main_tables / "inductive_graph_patient_inference.tsv", sep="\t", index=False)
    external_performance.to_csv(main_tables / "inductive_graph_external_transfer.tsv", sep="\t", index=False)
    patient_comparison.to_csv(supplementary_tables / "inductive_graph_patient_metrics.tsv", sep="\t", index=False)
    nested_tuning.to_csv(supplementary_tables / "inductive_graph_nested_tuning.tsv", sep="\t", index=False)
    global_scores.to_csv(supplementary_tables / "inductive_graph_global_tuning.tsv", sep="\t", index=False)
    null_frame.to_csv(supplementary_tables / "inductive_graph_geometry_null.tsv", sep="\t", index=False)
    ablation.to_csv(supplementary_tables / "inductive_graph_programme_ablation.tsv", sep="\t", index=False)
    external_patient.to_csv(supplementary_tables / "inductive_graph_external_patient_metrics.tsv", sep="\t", index=False)
    discovery_predictions[["patient_id", "sample_id", "feature_id", "mes_dominant", "local_probability", "inductive_spatial_probability", "calibrated_local_probability", "calibrated_inductive_spatial_probability", "selected_k", "selected_alpha", "selected_mode"]].to_csv(model_directory / "sonpatki_nested_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    external_predictions[["cohort", "patient_id", "sample_id", "feature_id", "mes_dominant", "local_probability", "inductive_spatial_probability", "calibrated_local_probability", "calibrated_inductive_spatial_probability"]].to_csv(model_directory / "external_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    audit = {
        "algorithm": "uncertainty-gated inductive graph diffusion",
        "features": FEATURES,
        "candidate_grid": CANDIDATES,
        "outer_validation": "leave one patient out",
        "inner_selection": "leave one patient out within each outer training set",
        "patient_balanced_training": True,
        "held_out_observed_neighbour_states_used": False,
        "contraction_bound": "maximum local diffusion coefficient is strictly below one",
        "global_external_selection": selected,
        "geometry_null": null_summary,
        "cohort_sizes": {name: {"patients": int(frame["patient_id"].nunique()), "sections": int(frame["sample_id"].nunique()), "locations": int(len(frame))} for name, frame in cohorts.items()},
    }
    (log_directory / "inductive_graph_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(json.dumps({"discovery_performance": performance.to_dict(orient="records"), "patient_inference": inference.to_dict(orient="records"), "external_performance": external_performance.to_dict(orient="records"), "selected": selected, "geometry_null": null_summary}, indent=2), flush=True)


if __name__ == "__main__":
    main()
