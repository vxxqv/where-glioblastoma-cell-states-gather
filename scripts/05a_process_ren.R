invisible(lapply(c("R/utilities.R", "R/io.R", "R/qc.R", "R/state_scoring.R", "R/niche_scoring.R", "R/ren_adapter.R"), source))
object <- read_ren_spatial()
state_signatures <- read_state_signatures()
niche_signatures <- load_niche_signatures()
state_result <- score_ucell_matrix(object$counts, state_signatures)
niche_result <- score_niche_matrix(object$counts, niche_signatures, state_signatures)
modules <- tibble::as_tibble(state_result$scores) |>
  dplyr::rename(
    ac_module_score = AC,
    opc_module_score = OPC,
    npc1_module_score = NPC1,
    npc2_module_score = NPC2,
    mes1_module_score = MES1,
    mes2_module_score = MES2
  )
collapsed <- collapse_state_modules(tibble::as_tibble(state_result$scores)) |>
  dplyr::rename(npc_score = NPC, opc_score = OPC, ac_score = AC, mes_score = MES)
probabilities <- state_scores_to_probabilities(dplyr::rename(collapsed, NPC = npc_score, OPC = opc_score, AC = ac_score, MES = mes_score))
output <- dplyr::bind_cols(object$metadata, modules, collapsed, probabilities, tibble::as_tibble(niche_result$scores))
output$state_entropy <- state_entropy(dplyr::select(output, dplyr::ends_with("_probability")))
output_dir <- "data_processed/ren_2023"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, "ren_state_niche_scores.tsv.gz")
readr::write_tsv(output, output_path, na = "")
dir.create("logs", showWarnings = FALSE)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(dplyr::mutate(state_result$coverage, score_type = "malignant_state", .before = 1), "logs/ren_state_signature_coverage.tsv")
readr::write_tsv(dplyr::mutate(niche_result$coverage, score_type = "niche", .before = 1), "logs/ren_niche_signature_coverage.tsv")
readr::write_tsv(niche_result$overlap_audit, "tables/supplementary/ren_signature_overlap_audit.tsv")
qc_proposals <- propose_qc_thresholds(output)
readr::write_tsv(qc_proposals, "logs/ren_qc_threshold_proposals.tsv")
audit <- dplyr::bind_cols(
  audit_ren_spatial(object),
  tibble::tibble(
    minimum_state_signature_coverage = min(state_result$coverage$coverage),
    minimum_niche_signature_coverage = min(niche_result$coverage$coverage),
    mixed_state_fraction = mean(output$mixed_state),
    mes_dominant_fraction = mean(output$mes_dominant),
    median_state_entropy = stats::median(output$state_entropy),
    output_file = output_path,
    output_sha256 = sha256_file(output_path)
  )
)
readr::write_tsv(audit, "logs/ren_processing_audit.tsv")
print(audit, n = Inf)
