library(targets)

tar_option_set(
  packages = c("arrow", "cli", "digest", "dplyr", "FNN", "ggplot2", "glmmTMB", "jsonlite", "Matrix", "purrr", "readr", "tibble", "tidyr", "withr", "yaml"),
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
  tar_target(lopo_predictions, lopo_cv(graph_bundle$features)),
  tar_target(lopo_performance, summarize_lopo(lopo_predictions)),
  tar_target(final_model_bundle, fit_final_model_bundle(graph_bundle$features)),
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
  tar_target(
    table_model_performance,
    atomic_write_tsv(lopo_performance, "tables/main/model_performance.tsv"),
    format = "file"
  ),
  tar_target(
    table_counterfactuals,
    atomic_write_tsv(counterfactual_results, "tables/main/counterfactual_results.tsv"),
    format = "file"
  ),
  tar_target(
    fig06_model_performance,
    save_plot_bundle(
      plot_lopo_performance(lopo_performance),
      "figures/main/Fig06_model_performance", 4.5, 3.5, plotted_data = lopo_performance
    ),
    format = "file"
  ),
  tar_target(
    fig07_landscape_hypoxia_mechano,
    save_plot_bundle(
      plot_landscape(landscape_hypoxia_mechano, "hypoxia_score", "mechano_score"),
      "figures/main/Fig07_landscape_hypoxia_mechano", 4.5, 4.0, plotted_data = landscape_hypoxia_mechano
    ),
    format = "file"
  ),
  tar_target(
    fig09_phase_diagram,
    save_plot_bundle(
      plot_counterfactual_phase(counterfactual_results),
      "figures/main/Fig09_counterfactual_phase_diagram", 7.0, 4.0, plotted_data = counterfactual_results
    ),
    format = "file"
  )
)
