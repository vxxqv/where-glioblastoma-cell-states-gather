morans_i <- function(x, W) {
  x <- as.numeric(x)
  if (!all(dim(W) == c(length(x), length(x))) || any(!is.finite(x)) || any(!is.finite(methods::slot(W, "x")))) {
    cli::cli_abort("Invalid Moran input.")
  }
  z <- x - mean(x)
  s0 <- sum(W)
  if (s0 <= 0 || sum(z^2) == 0) return(NA_real_)
  length(x) / s0 * as.numeric(crossprod(z, W %*% z)) / sum(z^2)
}

bivariate_moran <- function(x, y, W) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) != length(y) || !all(dim(W) == c(length(x), length(x))) || any(!is.finite(methods::slot(W, "x")))) {
    cli::cli_abort("Invalid bivariate Moran input.")
  }
  xz <- as.numeric(scale(x))
  yz <- as.numeric(scale(y))
  if (any(!is.finite(c(xz, yz)))) return(NA_real_)
  as.numeric(crossprod(xz, W %*% yz)) / length(xz)
}

registered_spatial_statistics <- function(data, graph, axes, permutations = 1000L, seed = 19082019) {
  assert_columns(data, c("sample_id", "mes_probability", axes), "spatial statistics data")
  global <- purrr::map2_dfr(axes, seq_along(axes), function(axis, index) {
    spatial_permutation_test(
      data$mes_probability,
      data[[axis]],
      graph$adjacency,
      data$sample_id,
      permutations,
      seed + index
    ) |>
      dplyr::mutate(axis = axis, .before = 1)
  }) |>
    dplyr::mutate(p_adjusted = stats::p.adjust(.data$p_raw_absolute, method = "BH"))
  sections <- purrr::map_dfr(split(seq_len(nrow(data)), data$sample_id), function(index) {
    W <- graph$adjacency[index, index, drop = FALSE]
    purrr::map_dfr(axes, function(axis) {
      tibble::tibble(
        sample_id = data$sample_id[index[1]],
        patient_id = data$patient_id[index[1]],
        axis = axis,
        locations = length(index),
        observed = bivariate_moran(data$mes_probability[index], data[[axis]][index], W)
      )
    })
  })
  list(global = global, sections = sections)
}

permute_within_sections <- function(x, section, seed = NULL) {
  if (length(x) != length(section)) cli::cli_abort("Permutation block length mismatch.")
  if (any(is.na(section))) cli::cli_abort("Permutation blocks cannot be missing.")
  draw <- function() {
    out <- x
    for (indices in split(seq_along(x), section)) {
      out[indices] <- sample(x[indices], length(indices), replace = FALSE)
    }
    out
  }
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

spatial_permutation_test <- function(x, y, W, section, permutations = 1000L, seed = 19082019) {
  if (length(permutations) != 1L || !is.finite(permutations) || permutations < 2) {
    cli::cli_abort("permutations must be at least 2.")
  }
  observed <- bivariate_moran(x, y, W)
  xz <- as.numeric(scale(x))
  yz <- as.numeric(scale(y))
  blocks <- split(seq_along(yz), section)
  batches <- split(seq_len(permutations), ceiling(seq_len(permutations) / 20L))
  null <- withr::with_seed(seed, unlist(lapply(batches, function(batch) {
    draws <- vapply(batch, function(...) {
      out <- yz
      for (indices in blocks) out[indices] <- sample(yz[indices], length(indices), replace = FALSE)
      out
    }, numeric(length(yz)))
    draws <- matrix(draws, nrow = length(yz))
    colSums(as.matrix(W %*% draws) * xz) / length(xz)
  }), use.names = FALSE))
  finite_null <- null[is.finite(null)]
  null_mean <- if (length(finite_null)) mean(finite_null) else NA_real_
  null_sd <- if (length(finite_null) > 1L) stats::sd(finite_null) else NA_real_
  z <- if (is.finite(null_sd) && null_sd > 0) (observed - null_mean) / null_sd else NA_real_
  p_raw_absolute <- if (is.finite(observed)) {
    (1 + sum(abs(finite_null) >= abs(observed))) / (length(finite_null) + 1)
  } else {
    NA_real_
  }
  tibble::tibble(
    observed = observed,
    null_mean = null_mean,
    null_sd = null_sd,
    z = z,
    p_raw_absolute = p_raw_absolute,
    permutations = permutations
  )
}

neighborhood_enrichment <- function(labels, W, section, permutations = 1000L, seed = 19082019) {
  if (length(labels) != length(section) || !all(dim(W) == c(length(labels), length(labels)))) {
    cli::cli_abort("Invalid neighborhood-enrichment input.")
  }
  if (length(permutations) != 1L || !is.finite(permutations) || permutations < 2) {
    cli::cli_abort("permutations must be at least 2.")
  }
  lev <- sort(unique(labels))
  edge_index <- Matrix::summary(W)
  observed <- table(factor(labels[edge_index$i], levels = lev), factor(labels[edge_index$j], levels = lev))
  null <- withr::with_seed(seed, replicate(permutations, {
    lp <- permute_within_sections(labels, section)
    as.numeric(table(factor(lp[edge_index$i], levels = lev), factor(lp[edge_index$j], levels = lev)))
  }))
  null_sd <- apply(null, 1L, stats::sd)
  z <- rep(NA_real_, length(null_sd))
  valid <- is.finite(null_sd) & null_sd > 0
  z[valid] <- (as.numeric(observed)[valid] - rowMeans(null)[valid]) / null_sd[valid]
  out <- as.data.frame(observed, responseName = "observed", stringsAsFactors = FALSE)
  names(out)[1:2] <- c("from", "to")
  tibble::as_tibble(out) |>
    dplyr::mutate(observed = as.numeric(.data$observed), z = z)
}
