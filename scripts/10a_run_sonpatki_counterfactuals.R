invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
bundle <- readRDS("models/sonpatki_2026/final_m4_bundle.rds")
graph <- build_section_graph(
  bundle$data,
  k = read_yaml_config("config/model.yml")$spatial_graph$k,
  symmetric = read_yaml_config("config/model.yml")$spatial_graph$symmetric,
  row_standardize = read_yaml_config("config/model.yml")$spatial_graph$row_standardize
)
scenarios <- make_counterfactual_scenarios(c("hypoxia_score", "mechano_score", "glycolysis_score", "myeloid_score"))
results <- run_counterfactuals(bundle, graph, scenarios)
dir.create("data_processed/sonpatki_2026/counterfactual", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(results, "data_processed/sonpatki_2026/counterfactual/location_results.tsv.gz")
summary <- summarize_counterfactuals(results)
readr::write_tsv(summary, "tables/main/sonpatki_counterfactual_summary.tsv")
audit <- tibble::tibble(
  scenarios = dplyr::n_distinct(results$scenario),
  patients = dplyr::n_distinct(results$patient_id),
  locations_per_scenario = nrow(bundle$data),
  all_converged = all(results$converged),
  all_locally_stable = all(results$locally_stable),
  maximum_residual = max(results$residual),
  supported_fraction = mean(results$in_support),
  output_sha256 = sha256_file("data_processed/sonpatki_2026/counterfactual/location_results.tsv.gz")
)
readr::write_tsv(audit, "logs/sonpatki_counterfactual_audit.tsv")
print(audit)
