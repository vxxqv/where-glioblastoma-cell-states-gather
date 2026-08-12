invisible(lapply(c("R/utilities.R", "R/io.R", "R/qc.R", "R/state_scoring.R", "R/niche_scoring.R", "R/greenwald_adapter.R"), source))
samples <- dplyr::filter(read_sample_manifest(), .data$dataset_id == "greenwald_2024")
thresholds <- readr::read_tsv("config/qc_greenwald.tsv", show_col_types = FALSE)
if (!nrow(thresholds) || any(thresholds$status != "approved")) cli::cli_abort("Greenwald QC thresholds are not fully approved.")
signatures <- load_niche_signatures()
outcome_signatures <- read_state_signatures()
overlap <- audit_signature_overlap(outcome_signatures, signatures)
output_directory <- "data_processed/greenwald_2024/niche_scores"
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
coverage_rows <- list()
audit_rows <- list()
for (index in seq_len(nrow(samples))) {
  started <- proc.time()[["elapsed"]]
  object <- read_greenwald_visium_sample(samples[index, , drop = FALSE])
  matrix <- collapse_greenwald_gene_symbols(object$counts, object$genes)
  result <- score_niche_matrix(matrix, signatures, outcome_signatures)
  state_path <- file.path("data_processed/greenwald_2024/state_scores", paste0(object$metadata$sample_id[[1]], "_state_scores.tsv.gz"))
  states <- readr::read_tsv(state_path, show_col_types = FALSE, progress = FALSE)
  if (!identical(states$feature_id, object$metadata$feature_id) || !identical(rownames(result$scores), states$feature_id)) cli::cli_abort("Niche, state, and spatial rows disagree for {object$metadata$sample_id[[1]]}.")
  evaluated <- apply_qc_thresholds(states, thresholds, approved = TRUE)
  output <- dplyr::bind_cols(
    dplyr::select(evaluated, dataset_id, patient_id, sample_id, platform, disease_context, feature_id, feature_key, x_coord, y_coord, coordinate_unit, source_region_annotation, total_counts, detected_features, percent_mt, dplyr::starts_with("qc_"), passes_core_qc),
    tibble::as_tibble(result$scores)
  )
  output_path <- file.path(output_directory, paste0(object$metadata$sample_id[[1]], "_niche_scores.tsv.gz"))
  readr::write_tsv(output, output_path, na = "")
  coverage_rows[[index]] <- dplyr::mutate(result$coverage, dataset_id = object$metadata$dataset_id[[1]], patient_id = object$metadata$patient_id[[1]], sample_id = object$metadata$sample_id[[1]], .before = 1)
  audit_rows[[index]] <- tibble::tibble(
    dataset_id = object$metadata$dataset_id[[1]],
    patient_id = object$metadata$patient_id[[1]],
    sample_id = object$metadata$sample_id[[1]],
    input_spots = nrow(output),
    passing_spots = sum(output$passes_core_qc),
    minimum_signature_coverage = min(result$coverage$coverage),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    output_file = output_path,
    output_sha256 = sha256_file(output_path)
  )
  message("Scored niche axes for ", object$metadata$sample_id[[1]], " with ", sum(output$passes_core_qc), " QC-passing spots.")
  rm(object, matrix, result, states, evaluated, output)
  gc(FALSE)
}
dir.create("logs", showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(dplyr::bind_rows(coverage_rows), "logs/greenwald_niche_signature_coverage.tsv")
readr::write_tsv(dplyr::bind_rows(audit_rows), "logs/greenwald_niche_scoring_audit.tsv")
readr::write_tsv(overlap$audit, "tables/supplementary/signature_overlap_audit.tsv")
print(dplyr::bind_rows(audit_rows), n = Inf)
