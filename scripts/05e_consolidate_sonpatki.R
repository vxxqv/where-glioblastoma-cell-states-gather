invisible(lapply(c("R/utilities.R", "R/qc.R"), source))
files <- sort(list.files("data_processed/sonpatki_2026/scores", pattern = "_scores[.]tsv[.]gz$", full.names = TRUE))
if (length(files) != 28L) cli::cli_abort("Expected 28 completed Sonpatki score files.")
summaries <- list()
qc_rows <- list()
for (index in seq_along(files)) {
  scores <- readr::read_tsv(files[[index]], show_col_types = FALSE, progress = FALSE)
  qc_rows[[index]] <- dplyr::select(scores, sample_id, detected_features, total_counts) |>
    dplyr::mutate(percent_mt = 0)
  summaries[[index]] <- dplyr::summarise(
    scores,
    dataset_id = dplyr::first(.data$dataset_id),
    patient_id = dplyr::first(.data$patient_id),
    sample_id = dplyr::first(.data$sample_id),
    spots = dplyr::n(),
    mixed_state_fraction = mean(.data$mixed_state),
    mes_dominant_fraction = mean(.data$mes_dominant),
    median_state_entropy = stats::median(.data$state_entropy),
    output_file = files[[index]],
    output_sha256 = sha256_file(files[[index]])
  )
}
audit <- dplyr::bind_rows(summaries)
qc <- dplyr::bind_rows(qc_rows)
proposals <- propose_qc_thresholds(qc)
readr::write_tsv(audit, "logs/sonpatki_processing_audit.tsv")
readr::write_tsv(proposals, "logs/sonpatki_qc_threshold_proposals.tsv")
print(dplyr::summarise(audit, sections = dplyr::n(), patients = dplyr::n_distinct(.data$patient_id), spots = sum(.data$spots)))
