morans_i <- function(x, W) {
  x <- as.numeric(x)
  if (length(x) != nrow(W) || any(!is.finite(x))) cli::cli_abort("Invalid Moran input.")
  z <- x - mean(x)
  s0 <- sum(W)
  if (s0 <= 0 || sum(z^2) == 0) return(NA_real_)
  length(x) / s0 * as.numeric(crossprod(z, W %*% z)) / sum(z^2)
}

bivariate_moran <- function(x, y, W) {
  xz <- as.numeric(scale(x))
  yz <- as.numeric(scale(y))
  if (any(!is.finite(c(xz, yz)))) return(NA_real_)
  as.numeric(crossprod(xz, W %*% yz)) / length(xz)
}

permute_within_sections <- function(x, section, seed = NULL) {
  if (length(x) != length(section)) cli::cli_abort("Permutation block length mismatch.")
  draw <- function() unlist(lapply(split(seq_along(x), section), function(i) sample(x[i], length(i), replace = FALSE)), use.names = FALSE)
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

spatial_permutation_test <- function(x, y, W, section, permutations = 1000L, seed = 19082019) {
  observed <- bivariate_moran(x, y, W)
  null <- withr::with_seed(seed, replicate(permutations, bivariate_moran(x, permute_within_sections(y, section), W)))
  tibble::tibble(
    observed = observed,
    null_mean = mean(null, na.rm = TRUE),
    null_sd = stats::sd(null, na.rm = TRUE),
    z = (observed - null_mean) / null_sd,
    p_two_sided = (1 + sum(abs(null) >= abs(observed), na.rm = TRUE)) / (permutations + 1),
    permutations = permutations
  )
}

neighborhood_enrichment <- function(labels, W, section, permutations = 1000L, seed = 19082019) {
  lev <- sort(unique(labels))
  edge_index <- Matrix::summary(W)
  observed <- table(factor(labels[edge_index$i], levels = lev), factor(labels[edge_index$j], levels = lev))
  null <- withr::with_seed(seed, replicate(permutations, {
    lp <- permute_within_sections(labels, section)
    as.numeric(table(factor(lp[edge_index$i], levels = lev), factor(lp[edge_index$j], levels = lev)))
  }))
  z <- (as.numeric(observed) - rowMeans(null)) / apply(null, 1L, stats::sd)
  tidyr::expand_grid(from = lev, to = lev) |>
    dplyr::mutate(observed = as.numeric(observed), z = z)
}
