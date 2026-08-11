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
  assert_columns(training, columns, "training support")
  assert_columns(query, columns, "counterfactual support")
  train <- as.matrix(training[columns]); test <- as.matrix(query[columns])
  if (nrow(train) <= k || any(!is.finite(train)) || any(!is.finite(test))) {
    cli::cli_abort("Insufficient finite data for empirical support check.")
  }
  reference_distance <- FNN::get.knn(train, k = k)$nn.dist[, k]
  cutoff <- stats::quantile(reference_distance, distance_quantile, names = FALSE)
  FNN::get.knnx(train, test, k = 1L)$nn.dist[, 1L] <= cutoff
}

marginal_landscape_predictions <- function(model, grid, reference, axes) {
  assert_columns(reference, c("patient_id", axes), "landscape reference")
  ref <- reference |>
    dplyr::group_by(.data$patient_id) |>
    dplyr::slice_head(n = 1L) |>
    dplyr::ungroup()
  purrr::pmap_dfr(grid, function(...) {
    values <- list(...)
    nd <- ref
    for (a in axes) nd[[a]] <- values[[a]]
    tibble::as_tibble(values) |>
      dplyr::mutate(probability = mean(predict_state_model(model, nd)))
  }) |>
    dplyr::mutate(potential = effective_potential(.data$probability))
}
