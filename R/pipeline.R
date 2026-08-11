source_audit <- function(manifest = read_data_manifest()) validate_data_manifest(manifest, require_local = FALSE)

require_ready_spatial_data <- function(manifest = read_data_manifest()) {
  validate_data_manifest(manifest, require_local = TRUE)
  ready <- dplyr::filter(manifest, .data$status == "ready", grepl("spatial", .data$modality, ignore.case = TRUE))
  if (length(unique(ready$dataset_id)) < 2L) cli::cli_abort("At least two independent spatial cohorts must be ready.")
  ready
}

ingest_ready_objects <- function(manifest) {
  purrr::pmap(manifest, function(local_raw_path, expected_filename, dataset_id, ...) {
    path <- file.path(local_raw_path, expected_filename)
    list(dataset_id = dataset_id, path = path, object = load_analysis_object(path), sha256 = sha256_file(path))
  })
}

freeze_analysis_specification <- function(paths = c("config/project.yml", "config/model.yml", "config/signatures.yml", "config/datasets.yml")) {
  hashes <- tibble::tibble(path = paths, sha256 = vapply(paths, sha256_file, character(1)))
  atomic_write_tsv(hashes, "models/frozen_analysis_specification.tsv")
  hashes
}

canonical_feature_columns <- function(config = read_yaml_config("config/model.yml")) {
  unique(c(
    "dataset_id", "patient_id", "sample_id", "platform", "feature_id",
    "x_coord", "y_coord", "npc_probability", "opc_probability",
    "ac_probability", "mes_probability", "mes_dominant",
    "malignant_fraction", config$models$M2
  ))
}

read_canonical_features <- function(path = "data_processed/combined/canonical_features.parquet") {
  if (!file.exists(path)) {
    cli::cli_abort(c(
      "Canonical feature table is missing: {.path {path}}",
      "i" = "Create it from source objects using the schema in metadata/sample_manifest.tsv.",
      "i" = "Do not rename or infer patient identifiers; resolve each source schema explicitly."
    ))
  }
  x <- tibble::as_tibble(arrow::read_parquet(path))
  x <- validate_canonical_metadata(x)
  assert_columns(x, canonical_feature_columns(), "canonical feature table")
  if (anyNA(x[canonical_feature_columns()])) cli::cli_abort("Canonical modeling features contain missing values.")
  probability_columns <- c("npc_probability", "opc_probability", "ac_probability", "mes_probability")
  probabilities <- as.matrix(x[probability_columns])
  if (any(!is.finite(probabilities)) || any(probabilities < 0 | probabilities > 1)) {
    cli::cli_abort("State probabilities must be finite and lie in [0,1].")
  }
  if (any(abs(rowSums(probabilities) - 1) > 1e-6)) {
    cli::cli_abort("State probabilities must sum to one within each location.")
  }
  if (!is.logical(x$mes_dominant)) cli::cli_abort("mes_dominant must be logical.")
  x
}

build_model_graph_features <- function(features, config = read_yaml_config("config/model.yml")) {
  graph <- build_section_graph(
    features,
    k = config$spatial_graph$k,
    symmetric = config$spatial_graph$symmetric,
    row_standardize = config$spatial_graph$row_standardize
  )
  out <- features
  out$lag_mes_probability <- graph_lag(graph$adjacency, out$mes_probability)
  out$lag_myeloid_score <- graph_lag(graph$adjacency, out$myeloid_score)
  list(features = out, graph = graph)
}

fit_final_model_bundle <- function(data, endpoint = "mes_dominant", terms = model_feature_sets()$M4) {
  raw <- raw_formula_variables(terms)
  scaler <- fit_scaler(data, raw)
  scaled <- apply_scaler(data, scaler)
  list(model = fit_state_model(scaled, endpoint, terms), scaler = scaler, data = scaled, terms = terms)
}

predict_landscape_plane <- function(bundle, axes, config = read_yaml_config("config/model.yml")) {
  if (length(axes) != 2L) cli::cli_abort("A landscape plane requires exactly two axes.")
  grid <- landscape_grid(
    axes[1], axes[2], config$landscape$grid_min_z,
    config$landscape$grid_max_z, config$landscape$grid_points
  )
  supported <- mask_grid_support(
    grid, bundle$data, axes, config$landscape$support_k,
    config$landscape$support_distance_quantile
  )
  predictions <- marginal_landscape_predictions(bundle$model, supported, bundle$data, axes)
  dplyr::bind_cols(supported, dplyr::select(predictions, .data$probability, .data$potential))
}

make_counterfactual_scenarios <- function(axes, shifts = c(0, -0.5, -1.0)) {
  singles <- purrr::map_dfr(axes, function(axis) {
    tibble::tibble(scenario = paste0(axis, "_", abs(shifts), "sd_down"), axis_a = axis, shift_a = shifts, axis_b = NA_character_, shift_b = NA_real_)
  })
  pairs <- utils::combn(axes, 2L, simplify = FALSE)
  joints <- purrr::map_dfr(pairs, function(pair) {
    tidyr::expand_grid(shift_a = shifts, shift_b = shifts) |>
      dplyr::mutate(scenario = paste0(pair[1], "_", abs(.data$shift_a), "__", pair[2], "_", abs(.data$shift_b)), axis_a = pair[1], axis_b = pair[2]) |>
      dplyr::select(.data$scenario, .data$axis_a, .data$shift_a, .data$axis_b, .data$shift_b)
  })
  dplyr::bind_rows(tibble::tibble(scenario = "baseline", axis_a = NA_character_, shift_a = 0, axis_b = NA_character_, shift_b = 0), singles, joints)
}

counterfactual_eta <- function(bundle, shifted, lag_name = "lag_mes_probability") {
  beta <- glmmTMB::fixef(bundle$model)$cond[[lag_name]]
  eta <- as.numeric(stats::predict(bundle$model, newdata = shifted, type = "link", re.form = NA, allow.new.levels = TRUE))
  eta - beta * shifted[[lag_name]]
}

run_counterfactuals <- function(bundle, graph, scenarios = make_counterfactual_scenarios(c("hypoxia_score", "mechano_score", "glycolysis_score", "myeloid_score")), config = read_yaml_config("config/model.yml")) {
  beta <- glmmTMB::fixef(bundle$model)$cond[["lag_mes_probability"]]
  support_columns <- c("hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score")
  purrr::map_dfr(seq_len(nrow(scenarios)), function(i) {
    s <- scenarios[i, ]
    shifts <- numeric()
    if (!is.na(s$axis_a)) shifts[s$axis_a] <- s$shift_a
    if (!is.na(s$axis_b)) shifts[s$axis_b] <- s$shift_b
    shifted <- apply_standardized_shifts(bundle$data, shifts)
    in_support <- empirical_support_mask(
      bundle$data, shifted, support_columns,
      k = config$landscape$support_k,
      distance_quantile = config$landscape$support_distance_quantile
    )
    eta <- counterfactual_eta(bundle, shifted)
    fit <- fixed_point_binary(
      eta, beta, graph$adjacency, initial = bundle$data$mes_probability,
      damping = config$counterfactual$damping,
      tolerance = config$counterfactual$tolerance,
      max_iterations = config$counterfactual$max_iterations
    )
    tibble::tibble(
      scenario = s$scenario,
      axis_a = s$axis_a,
      shift_a = s$shift_a,
      axis_b = s$axis_b,
      shift_b = s$shift_b,
      patient_id = bundle$data$patient_id,
      feature_key = bundle$data$feature_key,
      probability = dplyr::if_else(in_support, fit$probability, NA_real_),
      in_support = in_support,
      converged = fit$converged,
      residual = fit$residual,
      local_spectral_radius = fit$local_spectral_radius,
      locally_stable = fit$locally_stable
    )
  })
}
