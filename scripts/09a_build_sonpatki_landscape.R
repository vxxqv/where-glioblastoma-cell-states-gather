invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
features <- read_canonical_features("data_processed/sonpatki_2026/canonical_features.tsv.gz")
graph_bundle <- build_model_graph_features(features)
bundle <- fit_final_model_bundle(graph_bundle$features)
dir.create("models/sonpatki_2026", recursive = TRUE, showWarnings = FALSE)
saveRDS(bundle, "models/sonpatki_2026/final_m4_bundle.rds", compress = FALSE)
coefficients <- model_coefficient_table(bundle)
readr::write_tsv(coefficients, "tables/main/sonpatki_final_model_coefficients.tsv")
hypoxia_mechano <- predict_landscape_plane(bundle, c("hypoxia_score", "mechano_score"))
readr::write_tsv(hypoxia_mechano, "data_processed/sonpatki_2026/model/landscape_hypoxia_mechano.tsv.gz")
glycolysis_myeloid <- predict_landscape_plane(bundle, c("glycolysis_score", "myeloid_score"))
readr::write_tsv(glycolysis_myeloid, "data_processed/sonpatki_2026/model/landscape_glycolysis_myeloid.tsv.gz")
audit <- tibble::tibble(
  patients = dplyr::n_distinct(bundle$data$patient_id),
  sections = dplyr::n_distinct(bundle$data$sample_id),
  spots = nrow(bundle$data),
  fitted_terms = paste(bundle$terms, collapse = " + "),
  model_convergence = bundle$model$fit$convergence,
  positive_hessian = bundle$model$sdr$pdHess,
  hypoxia_mechano_supported = mean(hypoxia_mechano$in_support),
  glycolysis_myeloid_supported = mean(glycolysis_myeloid$in_support),
  model_sha256 = sha256_file("models/sonpatki_2026/final_m4_bundle.rds")
)
readr::write_tsv(audit, "logs/sonpatki_landscape_audit.tsv")
print(audit)
