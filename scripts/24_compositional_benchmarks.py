import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
spec = importlib.util.spec_from_file_location("compositional_run", ROOT / "scripts" / "23_compositional_graph_diffusion.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)

from compositional_graph_diffusion import close_composition
from compositional_graph_diffusion import metric_record
from compositional_graph_diffusion import soft_cross_entropy
from inductive_graph_diffusion import bootstrap_patient_difference
from inductive_graph_diffusion import build_spatial_graph


def one_step(source, graph, k, alpha):
    return close_composition((1 - alpha) * source + alpha * graph.apply(source, k))


def tune_one_step(training, graphs):
    folds = []
    for patient in training["patient_id"].unique():
        inner_train = training[training["patient_id"] != patient]
        validation = training[training["patient_id"] == patient]
        _, local = run.fit_local(inner_train, validation)
        folds.append((validation[run.TARGETS].to_numpy(), local, graphs[patient]))
    rows = []
    for candidate in run.CANDIDATES:
        losses = [soft_cross_entropy(target, one_step(local, graph, **candidate)) for target, local, graph in folds]
        rows.append({**candidate, "mean_patient_soft_cross_entropy": float(np.mean(losses))})
    scores = pd.DataFrame(rows).sort_values(["mean_patient_soft_cross_entropy", "alpha", "k"])
    return scores.iloc[0].to_dict(), scores


def nested_benchmark(frame, graphs, recursive_predictions):
    patient_rows = []
    tuning_rows = []
    for patient in frame["patient_id"].unique():
        training = frame[frame["patient_id"] != patient]
        test = frame[frame["patient_id"] == patient]
        selected, scores = tune_one_step(training, graphs)
        _, local = run.fit_local(training, test)
        prediction = one_step(local, graphs[patient], int(selected["k"]), float(selected["alpha"]))
        recursive = recursive_predictions[recursive_predictions["patient_id"] == patient]
        target = test[run.TARGETS].to_numpy()
        record = {"patient_id": patient, "n_locations": len(test), "selected_k": int(selected["k"]), "selected_alpha": float(selected["alpha"])}
        record.update({f"one_step_{key}": value for key, value in metric_record(target, prediction, test["patient_id"]).items()})
        record.update({f"recursive_{key}": value for key, value in metric_record(target, run.arrays(recursive, "spatial"), recursive["patient_id"]).items()})
        patient_rows.append(record)
        scores["outer_patient"] = patient
        scores["selected"] = False
        scores.loc[scores.index[0], "selected"] = True
        tuning_rows.append(scores)
        print(f"outer_patient={patient} one_step_k={int(selected['k'])} one_step_alpha={selected['alpha']:.2f}", flush=True)
    return pd.DataFrame(patient_rows), pd.concat(tuning_rows, ignore_index=True)


def global_one_step(frame, graphs):
    folds = []
    for patient in frame["patient_id"].unique():
        training = frame[frame["patient_id"] != patient]
        test = frame[frame["patient_id"] == patient]
        _, local = run.fit_local(training, test)
        folds.append((test[run.TARGETS].to_numpy(), local, graphs[patient]))
    rows = []
    for candidate in run.CANDIDATES:
        losses = [soft_cross_entropy(target, one_step(local, graph, **candidate)) for target, local, graph in folds]
        rows.append({**candidate, "mean_patient_soft_cross_entropy": float(np.mean(losses))})
    scores = pd.DataFrame(rows).sort_values(["mean_patient_soft_cross_entropy", "alpha", "k"])
    return scores.iloc[0].to_dict(), scores


def main():
    discovery = run.load_cohort(ROOT / "data_processed" / "sonpatki_2026" / "canonical_features.tsv.gz")
    external = {"greenwald": run.load_cohort(ROOT / "data_processed" / "combined" / "canonical_features.tsv.gz"), "ren": run.load_cohort(ROOT / "data_processed" / "ren_2023" / "canonical_replication_features.tsv.gz")}
    graphs = run.patient_graphs(discovery)
    recursive = pd.read_csv(ROOT / "models" / "compositional_graph" / "sonpatki_nested_predictions.tsv.gz", sep="\t")
    patient_table, nested_tuning = nested_benchmark(discovery, graphs, recursive)
    rows = []
    for metric in ["soft_cross_entropy", "multiclass_brier", "jensen_shannon"]:
        result = bootstrap_patient_difference(patient_table, f"one_step_{metric}", f"recursive_{metric}")
        rows.append({"comparison": "recursive_minus_tuned_one_step", "metric": metric, "positive_favours_recursive": True, **result})
    benchmark_inference = pd.DataFrame(rows)
    selected, global_tuning = global_one_step(discovery, graphs)
    model, _ = run.fit_local(discovery, discovery.iloc[:1])
    external_rows = []
    for cohort, frame in external.items():
        graph = build_spatial_graph(frame.reset_index(drop=True), maximum_k=12)
        local = model.predict(frame[run.FEATURES].to_numpy())
        prediction = one_step(local, graph, int(selected["k"]), float(selected["alpha"]))
        external_rows.append({"cohort": cohort, "method": "tuned_one_step", "n_patients": frame["patient_id"].nunique(), "n_locations": len(frame), **metric_record(frame[run.TARGETS].to_numpy(), prediction, frame["patient_id"])})
    external_summary = pd.DataFrame(external_rows)
    external_patient = pd.read_csv(ROOT / "tables" / "supplementary" / "compositional_graph_external_patient_metrics.tsv", sep="\t")
    external_inference_rows = []
    for metric in ["soft_cross_entropy", "multiclass_brier", "jensen_shannon"]:
        result = bootstrap_patient_difference(external_patient, f"local_{metric}", f"spatial_{metric}")
        external_inference_rows.append({"comparison": "inductive_simplex_minus_local", "metric": metric, "positive_favours_inductive_simplex": True, **result})
    external_inference = pd.DataFrame(external_inference_rows)
    main_tables = ROOT / "tables" / "main"
    supplementary = ROOT / "tables" / "supplementary"
    benchmark_inference.to_csv(main_tables / "compositional_graph_baseline_comparison.tsv", sep="\t", index=False)
    external_summary.to_csv(main_tables / "compositional_graph_one_step_external.tsv", sep="\t", index=False)
    external_inference.to_csv(main_tables / "compositional_graph_external_patient_inference.tsv", sep="\t", index=False)
    patient_table.to_csv(supplementary / "compositional_graph_one_step_patient_metrics.tsv", sep="\t", index=False)
    nested_tuning.to_csv(supplementary / "compositional_graph_one_step_nested_tuning.tsv", sep="\t", index=False)
    global_tuning.to_csv(supplementary / "compositional_graph_one_step_global_tuning.tsv", sep="\t", index=False)
    print(benchmark_inference.to_json(orient="records", indent=2), flush=True)
    print(external_summary.to_json(orient="records", indent=2), flush=True)
    print(external_inference.to_json(orient="records", indent=2), flush=True)


if __name__ == "__main__":
    main()
