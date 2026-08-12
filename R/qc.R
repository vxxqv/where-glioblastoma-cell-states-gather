robust_log_qc_bound <- function(x, multiplier, direction) {
  if (any(!is.finite(x)) || any(x < 0)) cli::cli_abort("QC count metrics must be finite and non-negative.")
  transformed <- log1p(x)
  center <- stats::median(transformed)
  spread <- stats::mad(transformed)
  max(0, expm1(center + direction * multiplier * spread))
}

propose_qc_thresholds <- function(meta, batch_col = "sample_id") {
  assert_columns(meta, c(batch_col, "detected_features", "total_counts", "percent_mt"), "QC metadata")
  dplyr::group_by(meta, .data[[batch_col]]) |>
    dplyr::summarise(
      min_features = robust_log_qc_bound(.data$detected_features, 3, -1),
      max_features = robust_log_qc_bound(.data$detected_features, 5, 1),
      min_counts = robust_log_qc_bound(.data$total_counts, 3, -1),
      max_counts = robust_log_qc_bound(.data$total_counts, 5, 1),
      max_percent_mt = stats::quantile(.data$percent_mt, 0.99, na.rm = TRUE, names = FALSE),
      .groups = "drop"
    ) |>
    dplyr::mutate(status = "proposal_requires_visual_review")
}

apply_qc_thresholds <- function(meta, thresholds, batch_col = "sample_id", approved = FALSE) {
  if (!isTRUE(approved)) cli::cli_abort("QC thresholds must be visually reviewed and explicitly approved in configuration.")
  assert_columns(thresholds, c(batch_col, "min_features", "max_features", "min_counts", "max_counts", "max_percent_mt"))
  out <- dplyr::left_join(meta, thresholds, by = batch_col)
  if (any(is.na(out$min_features))) cli::cli_abort("Missing QC thresholds for at least one batch.")
  out |>
    dplyr::mutate(
      qc_low_features = .data$detected_features < .data$min_features,
      qc_high_features = .data$detected_features > .data$max_features,
      qc_low_counts = .data$total_counts < .data$min_counts,
      qc_high_counts = .data$total_counts > .data$max_counts,
      qc_high_mt = .data$percent_mt > .data$max_percent_mt,
      passes_core_qc = !(.data$qc_low_features | .data$qc_high_features | .data$qc_low_counts | .data$qc_high_counts | .data$qc_high_mt)
    )
}

run_scdblfinder <- function(sce, batch_col = "sample_id", seed = 19082019) {
  require_namespaces(c("SingleCellExperiment", "scDblFinder"), "scDblFinder is mandatory; no silent fallback is allowed.")
  if (!"counts" %in% SummarizedExperiment::assayNames(sce)) cli::cli_abort("Raw counts are required for doublet detection.")
  if (!batch_col %in% names(SummarizedExperiment::colData(sce))) cli::cli_abort("Doublet batch column is missing: {batch_col}")
  withr::with_seed(seed, scDblFinder::scDblFinder(sce, samples = SummarizedExperiment::colData(sce)[[batch_col]]))
}

qc_summary <- function(meta, batch_col = "sample_id") {
  flags <- intersect(c("passes_core_qc", "scDblFinder.class", "ambient_flag"), names(meta))
  dplyr::group_by(meta, .data[[batch_col]]) |>
    dplyr::summarise(
      input = dplyr::n(),
      passes_core_qc = if ("passes_core_qc" %in% flags) sum(.data$passes_core_qc, na.rm = TRUE) else NA_integer_,
      predicted_doublets = if ("scDblFinder.class" %in% flags) sum(.data$scDblFinder.class == "doublet", na.rm = TRUE) else NA_integer_,
      ambient_flagged = if ("ambient_flag" %in% flags) sum(.data$ambient_flag, na.rm = TRUE) else NA_integer_,
      .groups = "drop"
    )
}
