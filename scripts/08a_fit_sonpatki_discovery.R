invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
features <- read_canonical_features("data_processed/sonpatki_2026/canonical_features.tsv.gz")
graph_bundle <- build_model_graph_features(features)
spatial <- registered_spatial_statistics(
  graph_bundle$features,
  graph_bundle$graph,
  read_yaml_config("config/model.yml")$models$M2,
  read_yaml_config("config/model.yml")$spatial_null$permutations_final
)
dir.create("data_processed/sonpatki_2026/model", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/main", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(spatial$global, "tables/main/sonpatki_spatial_statistics.tsv")
readr::write_tsv(spatial$sections, "tables/supplementary/sonpatki_spatial_statistics_by_section.tsv")
predictions <- lopo_cv(graph_bundle$features)
readr::write_tsv(predictions, "data_processed/sonpatki_2026/model/lopo_predictions.tsv.gz")
performance <- summarize_lopo(predictions)
readr::write_tsv(performance, "tables/main/sonpatki_model_performance.tsv")
comparison <- bootstrap_lopo_comparison(performance, replicates = read_yaml_config("config/model.yml")$validation$bootstrap$replicates_final)
output_dir <- "data_processed/sonpatki_2026/model"
readr::write_tsv(comparison, "tables/main/sonpatki_model_comparison.tsv")
audit <- tibble::tibble(
  patients = dplyr::n_distinct(graph_bundle$features$patient_id),
  sections = dplyr::n_distinct(graph_bundle$features$sample_id),
  spots = nrow(graph_bundle$features),
  predictions = nrow(predictions),
  output_sha256 = sha256_file(file.path(output_dir, "lopo_predictions.tsv.gz"))
)
readr::write_tsv(audit, "logs/sonpatki_model_audit.tsv")
print(performance, n = Inf)
print(comparison, n = Inf)
