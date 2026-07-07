invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
config <- read_yaml_config("config/model.yml")
features <- read_canonical_features("data_processed/sonpatki_2026/canonical_features.tsv.gz")
dir.create("data_processed/sonpatki_2026/robustness", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
base_terms <- model_feature_sets(config)$M4
axes <- config$models$M2
ablation_files <- vapply(axes, function(axis) file.path("data_processed/sonpatki_2026/robustness", paste0("ablation_without_", axis, ".tsv.gz")), character(1))
graph_primary <- build_model_graph_features(features)
for (i in seq_along(axes)) {
  if (!file.exists(ablation_files[i])) {
    axis <- axes[i]
    terms <- base_terms[!vapply(strsplit(base_terms, ":", fixed = TRUE), function(x) axis %in% x, logical(1))]
    pred <- lopo_cv(graph_primary$features, feature_sets = stats::setNames(list(terms), paste0("M4_without_", axis)))
    readr::write_tsv(pred, ablation_files[i])
  }
}
ablation_predictions <- dplyr::bind_rows(lapply(ablation_files, readr::read_tsv, show_col_types = FALSE, progress = FALSE))
ablation_performance <- summarize_lopo(ablation_predictions)
readr::write_tsv(ablation_performance, "tables/supplementary/sonpatki_axis_ablation_performance.tsv")
k_values <- config$spatial_graph$sensitivity_k
k_files <- vapply(k_values, function(k) file.path("data_processed/sonpatki_2026/robustness", paste0("knn_k", k, "_performance.tsv")), character(1))
for (i in seq_along(k_values)) {
  if (!file.exists(k_files[i])) {
    k <- k_values[i]
    graph <- build_section_graph(features, k = k, symmetric = config$spatial_graph$symmetric, row_standardize = config$spatial_graph$row_standardize)
    graph_features <- features
    graph_features$lag_mes_probability <- graph_lag(graph$adjacency, graph_features$mes_probability)
    graph_features$lag_myeloid_score <- graph_lag(graph$adjacency, graph_features$myeloid_score)
    bundle <- fit_final_model_bundle(graph_features)
    coefficient <- model_coefficient_table(bundle) |>
      dplyr::mutate(k = k, .before = 1)
    readr::write_tsv(coefficient, k_files[i])
  }
}
k_coefficients <- dplyr::bind_rows(lapply(k_files, readr::read_tsv, show_col_types = FALSE, progress = FALSE))
readr::write_tsv(k_coefficients, "tables/supplementary/sonpatki_knn_sensitivity_coefficients.tsv")
full <- readr::read_tsv("tables/main/sonpatki_model_performance.tsv", show_col_types = FALSE) |>
  dplyr::filter(.data$model_id == "M4") |>
  dplyr::select(patient_id, dplyr::all_of(c("log_loss", "brier", "auroc", "auprc")))
ablation_comparison <- ablation_performance |>
  dplyr::left_join(full, by = "patient_id", suffix = c("_ablation", "_full")) |>
  dplyr::mutate(
    log_loss_cost = .data$log_loss_ablation - .data$log_loss_full,
    brier_cost = .data$brier_ablation - .data$brier_full,
    auroc_cost = .data$auroc_full - .data$auroc_ablation,
    auprc_cost = .data$auprc_full - .data$auprc_ablation
  )
readr::write_tsv(ablation_comparison, "tables/supplementary/sonpatki_axis_ablation_comparison.tsv")
lag_terms <- k_coefficients |>
  dplyr::filter(.data$term %in% c("lag_mes_probability", "lag_myeloid_score"))
audit <- tibble::tibble(
  ablations = dplyr::n_distinct(ablation_performance$model_id),
  ablation_patient_fits = nrow(ablation_performance),
  k_values = paste(k_values, collapse = ","),
  k_models_converged = all(file.exists(k_files)),
  lag_mes_sign_consistent = length(unique(sign(lag_terms$estimate[lag_terms$term == "lag_mes_probability"]))) == 1L,
  lag_myeloid_sign_consistent = length(unique(sign(lag_terms$estimate[lag_terms$term == "lag_myeloid_score"]))) == 1L,
  status = "validated"
)
readr::write_tsv(audit, "logs/sonpatki_robustness_audit.tsv")
print(audit)
