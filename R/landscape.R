effective_potential <- function(probability, epsilon = 1e-8) {
  if (any(!is.finite(probability)) || any(probability < 0 | probability > 1)) cli::cli_abort("Probabilities must lie in [0,1].")
  -log(probability + epsilon)
}

landscape_grid <- function(axis_x, axis_y, min_z = -2.5, max_z = 2.5, points = 61L) {
  grid <- tidyr::expand_grid(
    x_value = seq(min_z, max_z, length.out = points),
    y_value = seq(min_z, max_z, length.out = points)
  )
  names(grid)[1:2] <- c(axis_x, axis_y)
  grid
}

point_in_polygon <- function(px, py, vx, vy) {
  n <- length(vx); inside <- rep(FALSE, length(px)); j <- n
  for (i in seq_len(n)) {
    crosses <- ((vy[i] > py) != (vy[j] > py)) & (px < (vx[j] - vx[i]) * (py - vy[i]) / (vy[j] - vy[i] + .Machine$double.eps) + vx[i])
    inside <- xor(inside, crosses)
    j <- i
  }
  inside
}

mask_grid_support <- function(grid, training, axes, k = 10L, distance_quantile = 0.99) {
  assert_columns(grid, axes, "landscape grid")
  assert_columns(training, axes, "training support")
  train <- as.matrix(training[axes]); query <- as.matrix(grid[axes])
  if (any(!is.finite(train)) || nrow(train) <= k) cli::cli_abort("Insufficient finite training support.")
  train_nn <- FNN::get.knn(train, k = k)$nn.dist[, k]
  cutoff <- stats::quantile(train_nn, distance_quantile, names = FALSE)
  query_d <- FNN::get.knnx(train, query, k = 1L)$nn.dist[, 1L]
  hull <- grDevices::chull(train[, 1], train[, 2])
  inside <- if (length(hull) < 3L) {
    rep(TRUE, nrow(query))
  } else {
    point_in_polygon(query[, 1], query[, 2], train[hull, 1], train[hull, 2])
  }
  dplyr::mutate(grid, support_distance = query_d, in_support = inside & query_d <= cutoff)
}

empirical_support_mask <- function(training, query, columns, k = 10L, distance_quantile = 0.99) {
  reference <- fit_empirical_support(training, columns, k, distance_quantile)
  apply_empirical_support(reference, query)
}

fit_empirical_support <- function(training, columns, k = 10L, distance_quantile = 0.99) {
  assert_columns(training, columns, "training support")
  train <- as.matrix(training[columns])
  if (nrow(train) <= k || any(!is.finite(train))) {
    cli::cli_abort("Insufficient finite data for empirical support check.")
  }
  reference_distance <- FNN::get.knn(train, k = k)$nn.dist[, k]
  cutoff <- stats::quantile(reference_distance, distance_quantile, names = FALSE)
  list(training = train, columns = columns, cutoff = cutoff)
}

apply_empirical_support <- function(reference, query) {
  assert_columns(query, reference$columns, "counterfactual support")
  test <- as.matrix(query[reference$columns])
  if (any(!is.finite(test))) cli::cli_abort("Counterfactual support contains non-finite values.")
  FNN::get.knnx(reference$training, test, k = 1L)$nn.dist[, 1L] <= reference$cutoff
}

balanced_landscape_reference <- function(reference, per_patient = 100L) {
  assert_columns(reference, c("patient_id", "feature_key"), "landscape reference")
  if (length(per_patient) != 1L || !is.finite(per_patient) || per_patient < 1L) cli::cli_abort("per_patient must be at least 1.")
  per_patient <- as.integer(per_patient)
  reference |>
    dplyr::arrange(.data$patient_id, .data$feature_key) |>
    dplyr::group_by(.data$patient_id) |>
    dplyr::slice(unique(pmax(1L, round(seq(1, dplyr::n(), length.out = min(per_patient, dplyr::n())))))) |>
    dplyr::ungroup()
}

marginal_landscape_predictions <- function(model, grid, reference, axes, per_patient = 100L, chunk_size = 50L) {
  assert_columns(reference, c("patient_id", axes), "landscape reference")
  ref <- balanced_landscape_reference(reference, per_patient)
  if (length(chunk_size) != 1L || !is.finite(chunk_size) || chunk_size < 1L) cli::cli_abort("chunk_size must be at least 1.")
  chunk_size <- as.integer(chunk_size)
  groups <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / chunk_size))
  probability <- numeric(nrow(grid))
  for (idx in groups) {
    selected <- grid[idx, , drop = FALSE]
    nd <- ref[rep(seq_len(nrow(ref)), times = length(idx)), , drop = FALSE]
    for (a in axes) nd[[a]] <- rep(selected[[a]], each = nrow(ref))
    predictions <- predict_state_model(model, nd)
    prediction_group <- rep(seq_along(idx), each = nrow(ref))
    probability[idx] <- vapply(split(predictions, prediction_group), mean, numeric(1))
  }
  dplyr::mutate(grid, probability = probability, potential = effective_potential(.data$probability))
}
