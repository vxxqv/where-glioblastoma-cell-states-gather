invisible(lapply(c("R/utilities.R", "R/io.R", "R/qc.R", "R/state_scoring.R", "R/niche_scoring.R", "R/sonpatki_adapter.R"), source))
manifest <- readr::read_tsv("data_processed/sonpatki_2026/matrix_sections/section_manifest.tsv", show_col_types = FALSE)
state_signatures <- read_state_signatures()
niche_signatures <- load_niche_signatures()
output_dir <- "data_processed/sonpatki_2026/scores"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
audit_rows <- list()
coverage_state <- list()
coverage_niche <- list()
qc_rows <- list()
for (index in seq_len(nrow(manifest))) {
  output_path <- file.path(output_dir, paste0(manifest$section_file[[index]], "_scores.tsv.gz"))
  if (file.exists(output_path)) {
    message("Kept completed scores for ", manifest$section_id[[index]], ".")
    next
  }
  started <- proc.time()[["elapsed"]]
  object <- read_sonpatki_visium_section(manifest[index, , drop = FALSE])
  state_result <- score_ucell_matrix(object$counts, state_signatures)
  niche_result <- score_niche_matrix(object$counts, niche_signatures, state_signatures)
  modules <- tibble::as_tibble(state_result$scores) |>
    dplyr::rename(ac_module_score = AC, opc_module_score = OPC, npc1_module_score = NPC1, npc2_module_score = NPC2, mes1_module_score = MES1, mes2_module_score = MES2)
  collapsed <- collapse_state_modules(tibble::as_tibble(state_result$scores)) |>
    dplyr::rename(npc_score = NPC, opc_score = OPC, ac_score = AC, mes_score = MES)
  probabilities <- state_scores_to_probabilities(dplyr::rename(collapsed, NPC = npc_score, OPC = opc_score, AC = ac_score, MES = mes_score))
  output <- dplyr::bind_cols(object$metadata, modules, collapsed, probabilities, tibble::as_tibble(niche_result$scores))
  output$state_entropy <- state_entropy(dplyr::select(output, dplyr::ends_with("_probability")))
  readr::write_tsv(output, output_path, na = "")
  coverage_state[[index]] <- dplyr::mutate(state_result$coverage, patient_id = manifest$patient_id[[index]], sample_id = manifest$section_id[[index]], .before = 1)
  coverage_niche[[index]] <- dplyr::mutate(niche_result$coverage, patient_id = manifest$patient_id[[index]], sample_id = manifest$section_id[[index]], .before = 1)
  qc_rows[[index]] <- dplyr::select(output, sample_id, detected_features, total_counts)
  audit_rows[[index]] <- tibble::tibble(
    dataset_id = "sonpatki_2026",
    patient_id = manifest$patient_id[[index]],
    sample_id = manifest$section_id[[index]],
    spots = nrow(output),
    minimum_state_signature_coverage = min(state_result$coverage$coverage),
    minimum_niche_signature_coverage = min(niche_result$coverage$coverage),
    mixed_state_fraction = mean(output$mixed_state),
    mes_dominant_fraction = mean(output$mes_dominant),
    median_state_entropy = stats::median(output$state_entropy),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    output_file = output_path,
    output_sha256 = sha256_file(output_path)
  )
  message("Scored ", manifest$section_id[[index]], " with ", nrow(output), " spots.")
  rm(object, state_result, niche_result, modules, collapsed, probabilities, output)
  gc(FALSE)
}
dir.create("logs", showWarnings = FALSE)
readr::write_tsv(dplyr::bind_rows(audit_rows), "logs/sonpatki_processing_audit.tsv")
readr::write_tsv(dplyr::bind_rows(coverage_state), "logs/sonpatki_state_signature_coverage.tsv")
readr::write_tsv(dplyr::bind_rows(coverage_niche), "logs/sonpatki_niche_signature_coverage.tsv")
qc_input <- dplyr::bind_rows(qc_rows) |>
  dplyr::mutate(percent_mt = 0)
qc_proposals <- propose_qc_thresholds(qc_input)
readr::write_tsv(qc_proposals, "logs/sonpatki_qc_threshold_proposals.tsv")
print(dplyr::bind_rows(audit_rows), n = Inf)
