build_section_graph <- function(meta, k = 6L, symmetric = TRUE, row_standardize = TRUE) {
  meta <- validate_canonical_metadata(meta)
  if (k < 1L) cli::cli_abort("k must be >= 1.")
  section_key <- paste(meta$dataset_id, meta$patient_id, meta$sample_id, sep = "::")
  edges <- purrr::map_dfr(split(seq_len(nrow(meta)), section_key), function(idx) {
    n <- length(idx)
    if (n < 2L) cli::cli_abort("Section {meta$sample_id[idx[1]]} has fewer than two locations.")
    k_eff <- min(as.integer(k), n - 1L)
    coords <- as.matrix(meta[idx, c("x_coord", "y_coord")])
    nn <- FNN::get.knn(coords, k = k_eff)
    tibble::tibble(
      from = rep(idx, each = k_eff),
      to = idx[as.vector(t(nn$nn.index))],
      distance = as.vector(t(nn$nn.dist)),
      sample_id = meta$sample_id[idx[1]]
    )
  })
  if (symmetric) {
    reverse_edges <- tibble::tibble(
      from = edges$to,
      to = edges$from,
      distance = edges$distance,
      sample_id = edges$sample_id
    )
    edges <- dplyr::bind_rows(edges, reverse_edges) |>
      dplyr::distinct(.data$from, .data$to, .keep_all = TRUE)
  }
  assert_no_cross_section_edges(edges, meta)
  w <- Matrix::sparseMatrix(i = edges$from, j = edges$to, x = 1, dims = c(nrow(meta), nrow(meta)))
  if (row_standardize) {
    rs <- Matrix::rowSums(w)
    if (any(rs == 0)) cli::cli_abort("Spatial graph contains isolated locations.")
    w <- Matrix::Diagonal(x = 1 / rs) %*% w
  }
  list(adjacency = w, edges = edges, metadata = meta, k = k)
}

assert_no_cross_section_edges <- function(edges, meta) {
  assert_columns(edges, c("from", "to"), "edge table")
  if (any(edges$from < 1 | edges$from > nrow(meta) | edges$to < 1 | edges$to > nrow(meta))) cli::cli_abort("Graph edge index is out of range.")
  cross <- meta$dataset_id[edges$from] != meta$dataset_id[edges$to] |
    meta$sample_id[edges$from] != meta$sample_id[edges$to] |
    meta$patient_id[edges$from] != meta$patient_id[edges$to]
  if (any(cross)) cli::cli_abort("Spatial graph connects different sections or patients.")
  invisible(TRUE)
}

graph_lag <- function(adjacency, values) {
  if (ncol(adjacency) != length(values)) cli::cli_abort("Graph/value dimensions do not match.")
  if (any(!is.finite(methods::slot(adjacency, "x"))) || any(!is.finite(values))) cli::cli_abort("Graph lags require finite inputs.")
  as.numeric(adjacency %*% values)
}

build_radius_graph <- function(meta, radius, row_standardize = TRUE) {
  if (!is.finite(radius) || radius <= 0) cli::cli_abort("radius must be positive.")
  meta <- validate_canonical_metadata(meta)
  section_key <- paste(meta$dataset_id, meta$patient_id, meta$sample_id, sep = "::")
  edges <- purrr::map_dfr(split(seq_len(nrow(meta)), section_key), function(idx) {
    coords <- as.matrix(meta[idx, c("x_coord", "y_coord")])
    d <- as.matrix(stats::dist(coords))
    ij <- which(d > 0 & d <= radius, arr.ind = TRUE)
    tibble::tibble(from = idx[ij[, 1]], to = idx[ij[, 2]], distance = d[ij], sample_id = meta$sample_id[idx[1]])
  })
  if (!nrow(edges)) cli::cli_abort("Radius graph has no edges.")
  assert_no_cross_section_edges(edges, meta)
  w <- Matrix::sparseMatrix(i = edges$from, j = edges$to, x = 1, dims = c(nrow(meta), nrow(meta)))
  if (row_standardize) {
    rs <- Matrix::rowSums(w)
    if (any(rs == 0)) cli::cli_abort("Radius graph contains isolated locations; increase radius or use kNN.")
    w <- Matrix::Diagonal(x = 1 / rs) %*% w
  }
  list(adjacency = w, edges = edges, metadata = meta, radius = radius)
}
