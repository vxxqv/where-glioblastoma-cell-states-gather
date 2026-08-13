model_feature_sets <- function(config = read_yaml_config("config/model.yml")) {
  base <- config$models$fixed_adjustments
  m2 <- config$models$M2
  interactions <- vapply(config$models$M3_interactions, function(x) paste(x, collapse = ":"), character(1))
  list(
    M0 = base,
    M1 = c(base, config$models$M1),
    M2 = c(base, m2),
    M3 = c(base, m2, interactions),
    M4 = c(base, m2, interactions, config$models$M4_neighborhood)
  )
}

raw_formula_variables <- function(terms) {
  unique(unlist(strsplit(terms, ":", fixed = TRUE), use.names = FALSE))
}

estimable_terms <- function(data, terms) {
  variables <- raw_formula_variables(terms)
  assert_columns(data, variables, "model data")
  variable <- vapply(variables, function(x) {
    values <- data[[x]]
    length(unique(values[!is.na(values)])) > 1L
  }, logical(1))
  names(variable) <- variables
  terms[vapply(strsplit(terms, ":", fixed = TRUE), function(x) all(variable[x]), logical(1))]
}

fit_scaler <- function(data, columns) {
  assert_columns(data, columns, "scaling data")
  numeric <- columns[vapply(data[columns], is.numeric, logical(1))]
  tibble::tibble(
    feature = numeric,
    center = vapply(data[numeric], mean, numeric(1), na.rm = TRUE),
    scale = vapply(data[numeric], stats::sd, numeric(1), na.rm = TRUE)
  ) |>
    dplyr::mutate(scale = dplyr::if_else(!is.finite(.data$scale) | .data$scale == 0, 1, .data$scale))
}

apply_scaler <- function(data, scaler) {
  out <- data
  for (i in seq_len(nrow(scaler))) {
    f <- scaler$feature[i]
    out[[f]] <- (out[[f]] - scaler$center[i]) / scaler$scale[i]
  }
  out
}

make_model_formula <- function(endpoint, terms, random_effect = "(1 | patient_id)") {
  stats::as.formula(paste(endpoint, "~", paste(c(terms, random_effect), collapse = " + ")))
}

fit_state_model <- function(data, endpoint, terms, random_effect = "(1 | patient_id)") {
  require_namespaces("glmmTMB", "The frozen primary engine is glmmTMB.")
  needed <- unique(c(endpoint, raw_formula_variables(terms), "patient_id"))
  assert_columns(data, needed, "model data")
  if (anyNA(data[needed])) cli::cli_abort("Primary model data contain missing values.")
  fit <- glmmTMB::glmmTMB(make_model_formula(endpoint, terms, random_effect), data = data, family = stats::binomial())
  if (!isTRUE(fit$sdr$pdHess) || fit$fit$convergence != 0) cli::cli_abort("glmmTMB failed convergence/Hessian checks; the model is not reportable.")
  fit
}

predict_state_model <- function(model, newdata) {
  p <- stats::predict(model, newdata = newdata, type = "response", re.form = NA, allow.new.levels = TRUE)
  if (any(!is.finite(p)) || any(p < 0 | p > 1)) cli::cli_abort("Invalid model probabilities.")
  as.numeric(p)
}

binary_metrics <- function(truth, probability, eps = 1e-8) {
  truth <- as.integer(truth)
  probability <- as.numeric(probability)
  if (length(truth) != length(probability) || !length(truth)) cli::cli_abort("Truth and probability vectors must have the same positive length.")
  if (any(!is.finite(probability)) || any(probability < 0 | probability > 1)) cli::cli_abort("Probabilities must be finite and lie in [0,1].")
  if (!is.finite(eps) || eps <= 0 || eps >= 0.5) cli::cli_abort("eps must lie in (0,0.5).")
  p <- pmin(1 - eps, pmax(eps, probability))
  if (!all(truth %in% 0:1)) cli::cli_abort("Binary truth must contain only 0 and 1.")
  two_classes <- length(unique(truth)) == 2L
  auroc <- auprc <- calibration_intercept <- calibration_slope <- NA_real_
  if (two_classes) {
    ranks <- rank(p)
    n1 <- sum(truth == 1); n0 <- sum(truth == 0)
    auroc <- (sum(ranks[truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    ord <- order(p, decreasing = TRUE)
    precision <- cumsum(truth[ord]) / seq_along(ord)
    auprc <- sum(precision[truth[ord] == 1]) / n1
    cal <- tryCatch(stats::glm(truth ~ logit(p), family = stats::binomial()), error = function(e) NULL)
    if (!is.null(cal) && all(is.finite(stats::coef(cal)))) {
      calibration_intercept <- unname(stats::coef(cal)[1])
      calibration_slope <- unname(stats::coef(cal)[2])
    }
  }
  tibble::tibble(
    log_loss = -mean(truth * log(p) + (1 - truth) * log(1 - p)),
    brier = mean((truth - p)^2),
    calibration_intercept = calibration_intercept,
    calibration_slope = calibration_slope,
    auroc = auroc,
    auprc = auprc
  )
}

lopo_cv <- function(data, endpoint = "mes_dominant", feature_sets = model_feature_sets()) {
  raw_features <- raw_formula_variables(unique(unlist(feature_sets)))
  assert_columns(data, c(endpoint, "patient_id", "feature_key", raw_features), "LOPO data")
  patients <- unique(data$patient_id)
  if (length(patients) < 3L) cli::cli_abort("LOPO validation requires at least three patients.")
  purrr::map_dfr(patients, function(held_out) {
    train <- dplyr::filter(data, .data$patient_id != held_out)
    test <- dplyr::filter(data, .data$patient_id == held_out)
    purrr::imap_dfr(feature_sets, function(terms, model_id) {
      terms <- estimable_terms(train, terms)
      term_features <- raw_formula_variables(terms)
      scaler <- fit_scaler(train, term_features)
      train_s <- apply_scaler(train, scaler)
      test_s <- apply_scaler(test, scaler)
      fit <- fit_state_model(train_s, endpoint, terms)
      tibble::tibble(
        patient_id = held_out,
        feature_key = test_s$feature_key,
        truth = as.integer(test_s[[endpoint]]),
        probability = predict_state_model(fit, test_s),
        model_id = model_id,
        fitted_terms = paste(terms, collapse = " + ")
      )
    })
  })
}

summarize_lopo <- function(predictions) {
  assert_columns(predictions, c("patient_id", "truth", "probability", "model_id"), "LOPO predictions")
  predictions |>
    dplyr::group_by(.data$model_id, .data$patient_id) |>
    dplyr::group_modify(~ binary_metrics(.x$truth, .x$probability)) |>
    dplyr::ungroup()
}

bootstrap_lopo_comparison <- function(performance, comparator = "M1", candidate = "M4", replicates = 2000L, seed = 19082019) {
  metrics <- c("log_loss", "brier", "auroc", "auprc")
  assert_columns(performance, c("model_id", "patient_id", metrics), "LOPO performance")
  wide <- performance |>
    dplyr::filter(.data$model_id %in% c(comparator, candidate)) |>
    dplyr::select("patient_id", "model_id", dplyr::all_of(metrics)) |>
    tidyr::pivot_wider(names_from = "model_id", values_from = dplyr::all_of(metrics), names_sep = "__")
  changes <- purrr::map_dfr(metrics, function(metric) {
    comparator_values <- wide[[paste0(metric, "__", comparator)]]
    candidate_values <- wide[[paste0(metric, "__", candidate)]]
    improvement <- if (metric %in% c("log_loss", "brier")) comparator_values - candidate_values else candidate_values - comparator_values
    tibble::tibble(patient_id = wide$patient_id, metric = metric, improvement = improvement) |>
      dplyr::filter(is.finite(.data$improvement))
  })
  withr::with_seed(seed, changes |>
    dplyr::group_by(.data$metric) |>
    dplyr::group_modify(function(x, ...) {
      draws <- replicate(replicates, stats::median(sample(x$improvement, nrow(x), replace = TRUE)))
      tibble::tibble(
        median_improvement = stats::median(x$improvement),
        confidence_low = stats::quantile(draws, 0.025, names = FALSE),
        confidence_high = stats::quantile(draws, 0.975, names = FALSE),
        improved_patients = sum(x$improvement > 0),
        patients = nrow(x)
      )
    }) |>
    dplyr::ungroup())
}

model_coefficient_table <- function(bundle) {
  coefficients <- summary(bundle$model)$coefficients$cond
  tibble::as_tibble(coefficients, rownames = "term") |>
    dplyr::rename(estimate = "Estimate", standard_error = "Std. Error", z_value = "z value", p_value = "Pr(>|z|)") |>
    dplyr::mutate(
      odds_ratio = exp(.data$estimate),
      confidence_low = exp(.data$estimate - 1.96 * .data$standard_error),
      confidence_high = exp(.data$estimate + 1.96 * .data$standard_error)
    )
}
