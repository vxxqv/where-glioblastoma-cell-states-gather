invisible(lapply(c("R/utilities.R", "R/io.R", "R/qc.R", "R/state_scoring.R", "R/greenwald_adapter.R"), source))
samples <- dplyr::filter(read_sample_manifest(), .data$dataset_id == "greenwald_2024")
args <- commandArgs(trailingOnly = TRUE)
requested <- sub("^--sample=", "", args[grepl("^--sample=", args)])
if (length(requested)) samples <- dplyr::filter(samples, .data$sample_id %in% requested)
if (!nrow(samples)) cli::cli_abort("No requested Greenwald samples were found.")
signatures <- read_state_signatures()
output_directory <- "data_processed/greenwald_2024/state_scores"
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
coverage_rows <- list()
audit_rows <- list()
qc_rows <- list()
for (index in seq_len(nrow(samples))) {
  started <- proc.time()[["elapsed"]]
  object <- read_greenwald_visium_sample(samples[index, , drop = FALSE])
  result <- score_greenwald_visium_sample(object, signatures)
  output_path <- file.path(output_directory, paste0(object$metadata$sample_id[[1]], "_state_scores.tsv.gz"))
  readr::write_tsv(result$scores, output_path, na = "")
  coverage_rows[[index]] <- dplyr::mutate(result$coverage, dataset_id = object$metadata$dataset_id[[1]], patient_id = object$metadata$patient_id[[1]], sample_id = object$metadata$sample_id[[1]], .before = 1)
  qc_rows[[index]] <- dplyr::select(result$scores, sample_id, detected_features, total_counts, percent_mt)
  audit_rows[[index]] <- tibble::tibble(
    dataset_id = object$metadata$dataset_id[[1]],
    patient_id = object$metadata$patient_id[[1]],
    sample_id = object$metadata$sample_id[[1]],
    spots = nrow(result$scores),
    minimum_signature_coverage = min(result$coverage$coverage),
    mixed_state_fraction = mean(result$scores$mixed_state),
    mes_dominant_fraction = mean(result$scores$mes_dominant),
    median_state_entropy = stats::median(result$scores$state_entropy),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    output_file = output_path,
    output_sha256 = sha256_file(output_path)
  )
  message("Scored ", object$metadata$sample_id[[1]], " with ", nrow(result$scores), " spots.")
  rm(object, result)
  gc(FALSE)
}
coverage <- dplyr::bind_rows(coverage_rows)
audit <- dplyr::bind_rows(audit_rows)
qc_proposals <- propose_qc_thresholds(dplyr::bind_rows(qc_rows))
dir.create("logs", showWarnings = FALSE)
readr::write_tsv(coverage, "logs/greenwald_signature_coverage.tsv")
readr::write_tsv(audit, "logs/greenwald_state_scoring_audit.tsv")
readr::write_tsv(qc_proposals, "logs/greenwald_qc_threshold_proposals.tsv")
print(audit, n = Inf)
