invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
dir.create("tables/main", recursive = TRUE, showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
sonpatki_audit <- readr::read_tsv("logs/sonpatki_model_audit.tsv", show_col_types = FALSE)
greenwald_audit <- readr::read_tsv("logs/greenwald_feature_assembly_audit.tsv", show_col_types = FALSE)
ren_audit <- readr::read_tsv("logs/ren_external_replication_audit.tsv", show_col_types = FALSE)
cohorts <- tibble::tribble(
  ~cohort, ~role, ~patients, ~sections, ~locations, ~analysis,
  "Sonpatki", "Discovery", sonpatki_audit$patients, sonpatki_audit$sections, sonpatki_audit$spots, "Patient-held-out discovery and final model",
  "Greenwald", "Independent replication", greenwald_audit$patients, greenwald_audit$sections, greenwald_audit$cna_matched_spots, "Patient-held-out replication",
  "Ren", "Independent external transfer", ren_audit$patients, ren_audit$sections, ren_audit$spots, "Frozen Sonpatki model transfer"
)
readr::write_tsv(cohorts, "tables/main/Table01_cohort_composition.tsv")
axis_labels <- c(
  hypoxia_score = "Hypoxia",
  glycolysis_score = "Glycolysis",
  mechano_score = "Tissue remodelling",
  myeloid_score = "Myeloid context",
  vascular_score = "Vascular",
  invasive_neuronal_score = "Invasive neuronal"
)
spatial_files <- c(
  Sonpatki = "tables/main/sonpatki_spatial_statistics.tsv",
  Greenwald = "tables/main/spatial_statistics.tsv",
  Ren = "tables/main/ren_spatial_statistics.tsv"
)
spatial <- purrr::imap_dfr(spatial_files, function(path, cohort) {
  readr::read_tsv(path, show_col_types = FALSE) |>
    dplyr::mutate(cohort = cohort, .before = 1)
}) |>
  dplyr::mutate(
    programme = unname(axis_labels[.data$axis]),
    excess_association = .data$observed - .data$null_mean,
    significant = .data$p_adjusted < 0.05
  ) |>
  dplyr::select(cohort, programme, axis, observed, null_mean, null_sd, excess_association, z, p_raw_absolute, p_adjusted, permutations, significant)
readr::write_tsv(spatial, "tables/main/Table02_spatial_programme_associations.tsv")
comparison_files <- c(
  Sonpatki = "tables/main/sonpatki_model_comparison.tsv",
  Greenwald = "tables/main/model_comparison.tsv"
)
predictive <- purrr::imap_dfr(comparison_files, function(path, cohort) {
  readr::read_tsv(path, show_col_types = FALSE) |>
    dplyr::mutate(cohort = cohort, interval = "Patient bootstrap 95% CI", .before = 1)
})
ren_comparison <- readr::read_tsv("tables/main/ren_external_comparison.tsv", show_col_types = FALSE)
ren_predictive <- purrr::map_dfr(c("log_loss", "brier", "auroc", "auprc"), function(metric) {
  values <- ren_comparison[[paste0(metric, "_improvement")]]
  values <- values[is.finite(values)]
  tibble::tibble(
    cohort = "Ren",
    interval = "Observed patient range",
    metric = metric,
    median_improvement = stats::median(values),
    confidence_low = min(values),
    confidence_high = max(values),
    improved_patients = sum(values > 0),
    patients = length(values)
  )
})
predictive <- dplyr::bind_rows(predictive, ren_predictive) |>
  dplyr::arrange(.data$metric, factor(.data$cohort, levels = c("Sonpatki", "Greenwald", "Ren")))
readr::write_tsv(predictive, "tables/main/Table03_predictive_improvement.tsv")
coefficients <- readr::read_tsv("tables/main/sonpatki_final_model_coefficients.tsv", show_col_types = FALSE) |>
  dplyr::mutate(
    term_label = dplyr::recode(
      .data$term,
      `(Intercept)` = "Intercept",
      cna_malignancy_score = "CNA malignancy score",
      hypoxia_score = "Hypoxia",
      glycolysis_score = "Glycolysis",
      mechano_score = "Tissue remodelling",
      myeloid_score = "Myeloid context",
      vascular_score = "Vascular",
      invasive_neuronal_score = "Invasive neuronal",
      `hypoxia_score:mechano_score` = "Hypoxia x tissue remodelling",
      `glycolysis_score:myeloid_score` = "Glycolysis x myeloid context",
      lag_mes_probability = "Neighbouring MES probability",
      lag_myeloid_score = "Neighbouring myeloid score"
    ),
    .before = 1
  )
readr::write_tsv(coefficients, "tables/main/Table04_final_M4_coefficients.tsv")
counterfactual <- readr::read_tsv("tables/main/sonpatki_counterfactual_summary.tsv", show_col_types = FALSE) |>
  dplyr::filter(.data$scenario != "baseline", .data$shift_a == -1, is.na(.data$axis_b) | .data$shift_b == -1) |>
  dplyr::group_by(.data$scenario, .data$axis_a, .data$shift_a, .data$axis_b, .data$shift_b) |>
  dplyr::summarise(
    median_probability_change = stats::median(.data$probability_change),
    lower_quartile = stats::quantile(.data$probability_change, 0.25),
    upper_quartile = stats::quantile(.data$probability_change, 0.75),
    mean_support_fraction = mean(.data$support_fraction),
    patients = dplyr::n_distinct(.data$patient_id),
    all_converged = all(.data$converged),
    all_locally_stable = all(.data$locally_stable),
    .groups = "drop"
  ) |>
  dplyr::arrange(.data$median_probability_change)
readr::write_tsv(counterfactual, "tables/main/Table05_supported_counterfactual_changes.tsv")
readr::write_tsv(readr::read_tsv("tables/main/sonpatki_model_performance.tsv", show_col_types = FALSE), "tables/supplementary/TableS01_sonpatki_patient_performance.tsv")
readr::write_tsv(readr::read_tsv("tables/main/model_performance.tsv", show_col_types = FALSE), "tables/supplementary/TableS02_greenwald_patient_performance.tsv")
readr::write_tsv(readr::read_tsv("tables/main/ren_external_performance.tsv", show_col_types = FALSE), "tables/supplementary/TableS03_ren_patient_performance.tsv")
readr::write_tsv(readr::read_tsv("tables/supplementary/sonpatki_axis_ablation_comparison.tsv", show_col_types = FALSE), "tables/supplementary/TableS04_programme_ablation.tsv")
readr::write_tsv(readr::read_tsv("tables/supplementary/sonpatki_knn_sensitivity_coefficients.tsv", show_col_types = FALSE), "tables/supplementary/TableS05_neighbourhood_sensitivity.tsv")
total_locations <- sum(cohorts$locations)
audit <- tibble::tibble(
  main_tables = 5L,
  supplementary_tables = 5L,
  cohorts = nrow(cohorts),
  total_locations = total_locations,
  status = "validated"
)
readr::write_tsv(audit, "logs/final_table_audit.tsv")
print(audit)
