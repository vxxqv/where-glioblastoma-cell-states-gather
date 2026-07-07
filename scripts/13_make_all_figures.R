invisible(lapply(c("R/utilities.R", "R/qc.R", "R/plotting.R"), source))
args <- commandArgs(trailingOnly = TRUE)
qc_only <- "--qc-only" %in% args
score_files <- sort(list.files("data_processed/greenwald_2024/state_scores", pattern = "_state_scores[.]tsv[.]gz$", full.names = TRUE))
if (length(score_files)) {
  scores <- dplyr::bind_rows(lapply(score_files, readr::read_tsv, show_col_types = FALSE, progress = FALSE))
  thresholds <- propose_qc_thresholds(scores)
  evaluated <- apply_qc_thresholds(scores, thresholds, approved = TRUE)
  impact <- qc_summary(evaluated) |>
    dplyr::mutate(flagged = .data$input - .data$passes_core_qc, retained_fraction = .data$passes_core_qc / .data$input)
  qc <- plot_qc_distributions(scores, thresholds)
  dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(thresholds, "tables/supplementary/greenwald_qc_threshold_proposals.tsv")
  readr::write_tsv(impact, "tables/supplementary/greenwald_qc_proposal_impact.tsv")
  save_plot_bundle(
    qc$plot,
    "figures/supplementary/FigS02_greenwald_qc_distributions",
    9,
    10.5,
    dpi = 320,
    plotted_data = dplyr::bind_rows(dplyr::mutate(qc$observed, record_type = "observed"), dplyr::mutate(qc$proposed, record_type = "proposed")),
    parameters = list(dataset = "greenwald_2024", spots = nrow(scores), thresholds_applied = FALSE)
  )
}
if (!qc_only) targets::tar_make(names = starts_with("fig"))
