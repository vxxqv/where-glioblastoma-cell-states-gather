apply_standardized_shifts <- function(data, shifts) {
  out <- data
  unknown <- setdiff(names(shifts), names(out))
  if (length(unknown)) cli::cli_abort("Unknown counterfactual variables: {paste(unknown, collapse=', ')}")
  for (name in names(shifts)) {
    if (!is.numeric(out[[name]])) cli::cli_abort("Counterfactual variable is not numeric: {name}")
    out[[name]] <- out[[name]] + as.numeric(shifts[[name]])
  }
  out
}

power_spectral_radius <- function(A, iterations = 200L, tolerance = 1e-9) {
  v <- rep(1 / sqrt(nrow(A)), nrow(A)); old <- 0
  for (i in seq_len(iterations)) {
    w <- as.numeric(A %*% v); nrm <- sqrt(sum(w^2))
    if (!is.finite(nrm) || nrm == 0) return(0)
    v <- w / nrm
    if (abs(nrm - old) < tolerance) break
    old <- nrm
  }
  nrm
}

fixed_point_binary <- function(eta, lag_coefficient, W, initial = NULL, damping = 0.5, tolerance = 1e-6, max_iterations = 1000L) {
  n <- length(eta)
  if (!all(dim(W) == c(n, n))) cli::cli_abort("Fixed-point graph dimensions do not match eta.")
  if (damping <= 0 || damping > 1) cli::cli_abort("damping must be in (0,1].")
  rs <- Matrix::rowSums(W)
  if (max(abs(rs - 1)) > 1e-6) cli::cli_abort("Counterfactual adjacency must be row-normalized.")
  p <- initial %||% plogis(eta)
  if (length(p) != n || any(p < 0 | p > 1)) cli::cli_abort("Invalid fixed-point initialization.")
  residual <- Inf
  for (iteration in seq_len(max_iterations)) {
    proposed <- plogis(eta + lag_coefficient * as.numeric(W %*% p))
    next_p <- (1 - damping) * p + damping * proposed
    residual <- max(abs(next_p - p))
    p <- next_p
    if (residual < tolerance) break
  }
  derivative <- p * (1 - p)
  J <- (1 - damping) * Matrix::Diagonal(n) + damping * lag_coefficient * Matrix::Diagonal(x = derivative) %*% W
  spectral_radius <- power_spectral_radius(J)
  list(
    probability = p,
    converged = residual < tolerance,
    iterations = iteration,
    residual = residual,
    global_contraction_sufficient = abs(lag_coefficient) < 4,
    local_spectral_radius = spectral_radius,
    locally_stable = spectral_radius < 1
  )
}

counterfactual_scenario <- function(data, shifts, eta_function, lag_coefficient, W, support_function = NULL, ...) {
  original <- data
  shifted <- apply_standardized_shifts(data, shifts)
  support <- if (is.null(support_function)) rep(TRUE, nrow(shifted)) else support_function(shifted)
  if (any(!support)) cli::cli_warn("Counterfactual contains locations outside empirical support; they are masked.")
  eta <- eta_function(shifted)
  fit <- fixed_point_binary(eta, lag_coefficient, W, ...)
  p <- fit$probability; p[!support] <- NA_real_
  if (!identical(data, original)) cli::cli_abort("Counterfactual mutated the original data.")
  c(fit, list(probability = p, in_support = support, shifts = shifts))
}

nonadditivity_contrast <- function(baseline, axis_a, axis_b, joint) {
  delta_a <- axis_a - baseline
  delta_b <- axis_b - baseline
  delta_joint <- joint - baseline
  delta_joint - delta_a - delta_b
}

