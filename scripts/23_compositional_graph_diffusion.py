import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from compositional_graph_diffusion import diffuse_composition
from compositional_graph_diffusion import fit_compositional_ridge
from compositional_graph_diffusion import metric_record
from compositional_graph_diffusion import soft_cross_entropy
from inductive_graph_diffusion import bootstrap_patient_difference
from inductive_graph_diffusion import build_spatial_graph
from inductive_graph_diffusion import exact_sign_test
from inductive_graph_diffusion import patient_weights


FEATURES = ["hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score"]
STATES = ["npc", "opc", "ac", "mes"]
TARGETS = [f"{state}_probability" for state in STATES]
CANDIDATES = [{"k": k, "alpha": alpha} for k in [4, 8, 12] for alpha in [.20, .50, .80, .95]]


def load_cohort(path):
    frame = pd.read_csv(path, sep="\t")
    required = ["patient_id", "sample_id", "feature_id", "x_coord", "y_coord"] + FEATURES + TARGETS
    frame = frame.dropna(subset=required).reset_index(drop=True)
    frame[TARGETS] = frame[TARGETS].div(frame[TARGETS].sum(axis=1), axis=0)
    return frame


def patient_graphs(frame):
    return {patient: build_spatial_graph(group.reset_index(drop=True), maximum_k=12) for patient, group in frame.groupby("patient_id", sort=False)}


def fit_local(train, test, features=FEATURES):
    model = fit_compositional_ridge(train[features].to_numpy(), train[TARGETS].to_numpy(), patient_weights(train["patient_id"]), penalty=1.0)
    return model, model.predict(test[features].to_numpy())


def tune(training, graphs):
    folds = []
    for patient in training["patient_id"].unique():
        inner_train = training[training["patient_id"] != patient]
        validation = training[training["patient_id"] == patient]
        _, local = fit_local(inner_train, validation)
        folds.append((patient, validation[TARGETS].to_numpy(), local, graphs[patient]))
    rows = []
    for candidate in CANDIDATES:
        losses = []
        for _, target, local, graph in folds:
            spatial, _ = diffuse_composition(local, graph, **candidate)
            losses.append(soft_cross_entropy(target, spatial))
        rows.append({**candidate, "mean_patient_soft_cross_entropy": float(np.mean(losses))})
    scores = pd.DataFrame(rows).sort_values(["mean_patient_soft_cross_entropy", "alpha", "k"])
    return scores.iloc[0].to_dict(), scores


def nested_discovery(frame, graphs):
    predictions = []
    tuning_rows = []
    for outer_patient in frame["patient_id"].unique():
        training = frame[frame["patient_id"] != outer_patient]
        test = frame[frame["patient_id"] == outer_patient].copy()
        selected, scores = tune(training, graphs)
        _, local = fit_local(training, test)
        spatial, iterations = diffuse_composition(local, graphs[outer_patient], int(selected["k"]), float(selected["alpha"]))
        for index, state in enumerate(STATES):
            test[f"local_{state}"] = local[:, index]
            test[f"spatial_{state}"] = spatial[:, index]
        test["selected_k"] = int(selected["k"])
        test["selected_alpha"] = float(selected["alpha"])
        test["diffusion_iterations"] = iterations
        predictions.append(test)
        scores["outer_patient"] = outer_patient
        scores["selected"] = False
        scores.loc[scores.index[0], "selected"] = True
        tuning_rows.append(scores)
        print(f"outer_patient={outer_patient} k={int(selected['k'])} alpha={selected['alpha']:.2f}", flush=True)
    return pd.concat(predictions, ignore_index=True), pd.concat(tuning_rows, ignore_index=True)


def global_selection(frame, graphs):
    folds = []
    for patient in frame["patient_id"].unique():
        training = frame[frame["patient_id"] != patient]
        test = frame[frame["patient_id"] == patient]
        _, local = fit_local(training, test)
        folds.append((test[TARGETS].to_numpy(), local, graphs[patient]))
    rows = []
    for candidate in CANDIDATES:
        losses = []
        for target, local, graph in folds:
            spatial, _ = diffuse_composition(local, graph, **candidate)
            losses.append(soft_cross_entropy(target, spatial))
        rows.append({**candidate, "mean_patient_soft_cross_entropy": float(np.mean(losses))})
    scores = pd.DataFrame(rows).sort_values(["mean_patient_soft_cross_entropy", "alpha", "k"])
    return scores.iloc[0].to_dict(), scores


def arrays(frame, prefix):
    return frame[[f"{prefix}_{state}" for state in STATES]].to_numpy()


def patient_comparison(frame):
    rows = []
    for patient, group in frame.groupby("patient_id", sort=False):
        local = metric_record(group[TARGETS].to_numpy(), arrays(group, "local"), group["patient_id"])
        spatial = metric_record(group[TARGETS].to_numpy(), arrays(group, "spatial"), group["patient_id"])
        rows.append({"patient_id": patient, "n_locations": len(group), **{f"local_{key}": value for key, value in local.items()}, **{f"spatial_{key}": value for key, value in spatial.items()}})
    return pd.DataFrame(rows)


def inference(comparison):
    rows = []
    for metric in ["soft_cross_entropy", "multiclass_brier", "jensen_shannon"]:
        result = bootstrap_patient_difference(comparison, f"local_{metric}", f"spatial_{metric}")
        rows.append({"metric": metric, "positive_favours_spatial": True, **result})
    result = bootstrap_patient_difference(comparison, "spatial_top_state_accuracy", "local_top_state_accuracy")
    rows.append({"metric": "top_state_accuracy", "positive_favours_spatial": True, **result})
    return pd.DataFrame(rows)


def geometry_null(predictions, graphs, repetitions=199, seed=20260904):
    local_losses = []
    spatial_losses = []
    for patient, group in predictions.groupby("patient_id", sort=False):
        target = group[TARGETS].to_numpy()
        local = arrays(group, "local")
        spatial = arrays(group, "spatial")
        local_losses.append(soft_cross_entropy(target, local))
        spatial_losses.append(soft_cross_entropy(target, spatial))
    observed = float(np.mean(local_losses) - np.mean(spatial_losses))
    rng = np.random.default_rng(seed)
    null = []
    for repetition in range(repetitions):
        gains = []
        for patient, group in predictions.groupby("patient_id", sort=False):
            graph = graphs[patient]
            source = arrays(group, "local")
            shuffled = np.empty_like(source)
            inverse = np.empty(len(source), dtype=np.int64)
            for indices in graph.section_indices:
                permutation = rng.permutation(indices)
                shuffled[indices] = source[permutation]
                inverse[permutation] = indices
            randomized, _ = diffuse_composition(shuffled, graph, int(group["selected_k"].iloc[0]), float(group["selected_alpha"].iloc[0]))
            restored = randomized[inverse]
            target = group[TARGETS].to_numpy()
            gains.append(soft_cross_entropy(target, source) - soft_cross_entropy(target, restored))
        null.append(float(np.mean(gains)))
        if (repetition + 1) % 20 == 0:
            print(f"geometry_null={repetition + 1}/{repetitions}", flush=True)
    p_value = float((1 + np.sum(np.asarray(null) >= observed)) / (repetitions + 1))
    return pd.DataFrame({"repetition": np.arange(1, repetitions + 1), "null_soft_cross_entropy_gain": null}), {"observed_gain": observed, "null_mean": float(np.mean(null)), "empirical_p_value": p_value, "repetitions": repetitions}


def external_transfer(discovery, external, graphs, selected):
    model, _ = fit_local(discovery, discovery.iloc[:1])
    prediction_rows = []
    summary_rows = []
    patient_rows = []
    for cohort, frame in external.items():
        local = model.predict(frame[FEATURES].to_numpy())
        spatial, iterations = diffuse_composition(local, graphs[cohort], int(selected["k"]), float(selected["alpha"]))
        result = frame.copy()
        result["cohort"] = cohort
        for index, state in enumerate(STATES):
            result[f"local_{state}"] = local[:, index]
            result[f"spatial_{state}"] = spatial[:, index]
        prediction_rows.append(result)
        for method, prediction in [("local", local), ("inductive_simplex", spatial)]:
            summary_rows.append({"cohort": cohort, "method": method, "n_patients": frame["patient_id"].nunique(), "n_locations": len(frame), "iterations": iterations, **metric_record(frame[TARGETS].to_numpy(), prediction, frame["patient_id"])})
        comparison = patient_comparison(result)
        comparison["cohort"] = cohort
        patient_rows.append(comparison)
    return pd.concat(prediction_rows, ignore_index=True), pd.DataFrame(summary_rows), pd.concat(patient_rows, ignore_index=True)


def programme_ablation(frame, graphs, selected):
    configurations = [("all_programmes", FEATURES)] + [(f"without_{feature}", [value for value in FEATURES if value != feature]) for feature in FEATURES]
    rows = []
    for label, features in configurations:
        fold_rows = []
        for patient in frame["patient_id"].unique():
            training = frame[frame["patient_id"] != patient]
            test = frame[frame["patient_id"] == patient]
            _, local = fit_local(training, test, features)
            spatial, _ = diffuse_composition(local, graphs[patient], int(selected["k"]), float(selected["alpha"]))
            fold_rows.append(metric_record(test[TARGETS].to_numpy(), spatial, test["patient_id"]))
        rows.append({"configuration": label, "n_features": len(features), **{key: float(np.mean([row[key] for row in fold_rows])) for key in fold_rows[0]}})
    return pd.DataFrame(rows)


def state_contributions(frame):
    target = frame[TARGETS].to_numpy()
    local = arrays(frame, "local")
    spatial = arrays(frame, "spatial")
    weights = patient_weights(frame["patient_id"])
    rows = []
    for index, state in enumerate(STATES):
        local_value = float(np.average(-target[:, index] * np.log(np.clip(local[:, index], 1e-10, 1)), weights=weights))
        spatial_value = float(np.average(-target[:, index] * np.log(np.clip(spatial[:, index], 1e-10, 1)), weights=weights))
        rows.append({"state": state.upper(), "local_cross_entropy_contribution": local_value, "spatial_cross_entropy_contribution": spatial_value, "gain": local_value - spatial_value})
    return pd.DataFrame(rows)


def main():
    paths = {"sonpatki": ROOT / "data_processed" / "sonpatki_2026" / "canonical_features.tsv.gz", "greenwald": ROOT / "data_processed" / "combined" / "canonical_features.tsv.gz", "ren": ROOT / "data_processed" / "ren_2023" / "canonical_replication_features.tsv.gz"}
    cohorts = {name: load_cohort(path) for name, path in paths.items()}
    discovery_graphs = patient_graphs(cohorts["sonpatki"])
    external_graphs = {name: build_spatial_graph(frame.reset_index(drop=True), maximum_k=12) for name, frame in cohorts.items() if name != "sonpatki"}
    predictions, nested_tuning = nested_discovery(cohorts["sonpatki"], discovery_graphs)
    comparison = patient_comparison(predictions)
    discovery_summary = pd.DataFrame([{"cohort": "sonpatki", "method": "local", "n_patients": cohorts["sonpatki"]["patient_id"].nunique(), "n_locations": len(cohorts["sonpatki"]), **metric_record(predictions[TARGETS].to_numpy(), arrays(predictions, "local"), predictions["patient_id"])}, {"cohort": "sonpatki", "method": "inductive_simplex", "n_patients": cohorts["sonpatki"]["patient_id"].nunique(), "n_locations": len(cohorts["sonpatki"]), **metric_record(predictions[TARGETS].to_numpy(), arrays(predictions, "spatial"), predictions["patient_id"])}])
    patient_inference = inference(comparison)
    selected, global_tuning = global_selection(cohorts["sonpatki"], discovery_graphs)
    null_table, null_summary = geometry_null(predictions, discovery_graphs)
    external_predictions, external_summary, external_patient = external_transfer(cohorts["sonpatki"], {name: cohorts[name] for name in ["greenwald", "ren"]}, external_graphs, selected)
    ablation = programme_ablation(cohorts["sonpatki"], discovery_graphs, selected)
    contributions = state_contributions(predictions)
    main_tables = ROOT / "tables" / "main"
    supplementary = ROOT / "tables" / "supplementary"
    models = ROOT / "models" / "compositional_graph"
    for directory in [main_tables, supplementary, models, ROOT / "logs"]:
        directory.mkdir(parents=True, exist_ok=True)
    discovery_summary.to_csv(main_tables / "compositional_graph_performance.tsv", sep="\t", index=False)
    external_summary.to_csv(main_tables / "compositional_graph_external_transfer.tsv", sep="\t", index=False)
    patient_inference.to_csv(main_tables / "compositional_graph_patient_inference.tsv", sep="\t", index=False)
    comparison.to_csv(supplementary / "compositional_graph_patient_metrics.tsv", sep="\t", index=False)
    nested_tuning.to_csv(supplementary / "compositional_graph_nested_tuning.tsv", sep="\t", index=False)
    global_tuning.to_csv(supplementary / "compositional_graph_global_tuning.tsv", sep="\t", index=False)
    null_table.to_csv(supplementary / "compositional_graph_geometry_null.tsv", sep="\t", index=False)
    external_patient.to_csv(supplementary / "compositional_graph_external_patient_metrics.tsv", sep="\t", index=False)
    ablation.to_csv(supplementary / "compositional_graph_programme_ablation.tsv", sep="\t", index=False)
    contributions.to_csv(supplementary / "compositional_graph_state_contributions.tsv", sep="\t", index=False)
    prediction_columns = ["patient_id", "sample_id", "feature_id"] + TARGETS + [f"{prefix}_{state}" for prefix in ["local", "spatial"] for state in STATES] + ["selected_k", "selected_alpha"]
    predictions[prediction_columns].to_csv(models / "sonpatki_nested_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    external_predictions[["cohort", "patient_id", "sample_id", "feature_id"] + TARGETS + [f"{prefix}_{state}" for prefix in ["local", "spatial"] for state in STATES]].to_csv(models / "external_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    audit = {"algorithm": "inductive simplex graph diffusion", "outcome": TARGETS, "features": FEATURES, "candidate_grid": CANDIDATES, "outer_validation": "leave one patient out", "inner_selection": "leave one patient out within each outer training set", "patient_balanced_training": True, "held_out_labels_used_by_diffusion": False, "global_external_selection": selected, "geometry_null": null_summary, "cohort_sizes": {name: {"patients": int(frame["patient_id"].nunique()), "sections": int(frame["sample_id"].nunique()), "locations": len(frame)} for name, frame in cohorts.items()}}
    (ROOT / "logs" / "compositional_graph_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(json.dumps({"discovery": discovery_summary.to_dict(orient="records"), "inference": patient_inference.to_dict(orient="records"), "external": external_summary.to_dict(orient="records"), "selected": selected, "geometry_null": null_summary, "state_contributions": contributions.to_dict(orient="records")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
