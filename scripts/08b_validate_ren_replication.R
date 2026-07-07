invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
config <- read_yaml_config("config/model.yml")
discovery <- read_canonical_features("data_processed/sonpatki_2026/canonical_features.tsv.gz") |>
  build_model_graph_features()
replication <- readr::read_tsv("data_processed/ren_2023/canonical_replication_features.tsv.gz", show_col_types = FALSE, progress = FALSE) |>
  build_model_graph_features()
cna_reference <- stats::median(discovery$features$cna_malignancy_score)
replication$features$cna_malignancy_score <- cna_reference
sets <- model_feature_sets(config)[c("M1", "M4")]
predictions <- purrr::imap_dfr(sets, function(terms, model_id) {
  bundle <- fit_final_model_bundle(discovery$features, terms = terms)
  scaled <- apply_scaler(replication$features, bundle$scaler)
  tibble::tibble(
    dataset_id = scaled$dataset_id,
    patient_id = scaled$patient_id,
    sample_id = scaled$sample_id,
    feature_key = scaled$feature_key,
    truth = as.integer(scaled$mes_dominant),
    probability = predict_state_model(bundle$model, scaled),
    model_id = model_id,
    fitted_terms = paste(bundle$terms, collapse = " + ")
  )
})
performance <- predictions |>
  dplyr::group_by(.data$model_id, .data$patient_id) |>
  dplyr::group_modify(~ binary_metrics(.x$truth, .x$probability)) |>
  dplyr::ungroup()
comparison <- performance |>
  dplyr::select(patient_id, model_id, log_loss, brier, auroc, auprc) |>
  tidyr::pivot_wider(names_from = model_id, values_from = c(log_loss, brier, auroc, auprc), names_sep = "__") |>
  dplyr::transmute(
    patient_id,
    log_loss_improvement = .data$log_loss__M1 - .data$log_loss__M4,
    brier_improvement = .data$brier__M1 - .data$brier__M4,
    auroc_improvement = .data$auroc__M4 - .data$auroc__M1,
    auprc_improvement = .data$auprc__M4 - .data$auprc__M1
  )
spatial <- registered_spatial_statistics(
  replication$features,
  replication$graph,
  config$models$M2,
  config$spatial_null$permutations_final
)
dir.create("data_processed/ren_2023/model", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/main", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(predictions, "data_processed/ren_2023/model/external_predictions.tsv.gz")
readr::write_tsv(performance, "tables/main/ren_external_performance.tsv")
readr::write_tsv(comparison, "tables/main/ren_external_comparison.tsv")
readr::write_tsv(spatial$global, "tables/main/ren_spatial_statistics.tsv")
readr::write_tsv(spatial$sections, "tables/supplementary/ren_spatial_statistics_by_section.tsv")
audit <- tibble::tibble(
  training_dataset = "sonpatki_2026",
  replication_dataset = "ren_2023",
  patients = dplyr::n_distinct(replication$features$patient_id),
  sections = dplyr::n_distinct(replication$features$sample_id),
  spots = nrow(replication$features),
  predictions = nrow(predictions),
  cna_handling = "fixed_at_sonpatki_training_median",
  cna_reference = cna_reference,
  output_sha256 = sha256_file("data_processed/ren_2023/model/external_predictions.tsv.gz")
)
readr::write_tsv(audit, "logs/ren_external_replication_audit.tsv")
print(performance, n = Inf)
print(comparison, n = Inf)
