library(targets)

tar_option_set(
  packages = c("cli", "cowplot", "digest", "dplyr", "FNN", "ggplot2", "glmmTMB", "jsonlite", "Matrix", "purrr", "readr", "tibble", "tidyr", "withr", "yaml"),
  seed = 19082019,
  error = "stop"
)

invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))

list(
  tar_target(data_manifest, read_data_manifest()),
  tar_target(manifest_validation, validate_data_manifest(data_manifest, require_local = FALSE)),
  tar_target(frozen_analysis_specification, freeze_analysis_specification()),
  tar_target(canonical_features, read_canonical_features()),
  tar_target(graph_bundle, build_model_graph_features(canonical_features)),
  tar_target(
    spatial_statistics,
    registered_spatial_statistics(
      graph_bundle$features,
      graph_bundle$graph,
      read_yaml_config("config/model.yml")$models$M2,
      read_yaml_config("config/model.yml")$spatial_null$permutations_final
    )
  ),
  tar_target(lopo_predictions, lopo_cv(graph_bundle$features)),
  tar_target(lopo_performance, summarize_lopo(lopo_predictions)),
  tar_target(lopo_comparison, bootstrap_lopo_comparison(lopo_performance, replicates = read_yaml_config("config/model.yml")$validation$bootstrap$replicates_final)),
  tar_target(final_model_bundle, fit_final_model_bundle(graph_bundle$features)),
  tar_target(model_coefficients, model_coefficient_table(final_model_bundle)),
  tar_target(
    landscape_hypoxia_mechano,
    predict_landscape_plane(final_model_bundle, c("hypoxia_score", "mechano_score"))
  ),
  tar_target(
    landscape_glycolysis_myeloid,
    predict_landscape_plane(final_model_bundle, c("glycolysis_score", "myeloid_score"))
  ),
  tar_target(counterfactual_scenarios, make_counterfactual_scenarios(c("hypoxia_score", "mechano_score", "glycolysis_score", "myeloid_score"))),
  tar_target(counterfactual_results, run_counterfactuals(final_model_bundle, graph_bundle$graph, counterfactual_scenarios)),
  tar_target(counterfactual_summary, summarize_counterfactuals(counterfactual_results)),
  tar_target(
    table_model_performance,
    atomic_write_tsv(lopo_performance, "tables/main/model_performance.tsv"),
    format = "file"
  ),
  tar_target(
    table_spatial_statistics,
    atomic_write_tsv(spatial_statistics$global, "tables/main/spatial_statistics.tsv"),
    format = "file"
  ),
  tar_target(
    table_spatial_statistics_sections,
    atomic_write_tsv(spatial_statistics$sections, "tables/supplementary/spatial_statistics_by_section.tsv"),
    format = "file"
  ),
  tar_target(
    table_model_comparison,
    atomic_write_tsv(lopo_comparison, "tables/main/model_comparison.tsv"),
    format = "file"
  ),
  tar_target(
    table_model_coefficients,
    atomic_write_tsv(model_coefficients, "tables/main/model_coefficients.tsv"),
    format = "file"
  ),
  tar_target(
    table_counterfactuals,
      atomic_write_tsv(counterfactual_summary, "tables/main/counterfactual_results.tsv"),
    format = "file"
  ),
  tar_target(
    fig06_model_performance,
    save_plot_bundle(
      plot_lopo_performance(lopo_performance),
      "figures/main/Fig06_model_performance", 10.0, 3.8, plotted_data = lopo_performance
    ),
    format = "file"
  ),
  tar_target(
    fig07_landscape_hypoxia_mechano,
    save_plot_bundle(
      plot_landscape_pair(landscape_hypoxia_mechano, landscape_glycolysis_myeloid),
      "figures/main/Fig07_state_landscapes", 10.0, 5.2,
      plotted_data = dplyr::bind_rows(
        dplyr::mutate(landscape_hypoxia_mechano, landscape = "hypoxia_mechano"),
        dplyr::mutate(landscape_glycolysis_myeloid, landscape = "glycolysis_myeloid")
      )
    ),
    format = "file"
  ),
  tar_target(
    fig09_phase_diagram,
    save_plot_bundle(
      plot_counterfactual_phase(counterfactual_summary),
      "figures/main/Fig09_counterfactual_phase_diagram", 10.0, 6.2, plotted_data = counterfactual_summary
    ),
    format = "file"
  )
)
