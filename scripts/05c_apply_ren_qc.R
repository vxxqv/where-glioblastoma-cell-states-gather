invisible(lapply(c("R/utilities.R", "R/qc.R"), source))
scores <- readr::read_tsv("data_processed/ren_2023/ren_state_niche_scores.tsv.gz", show_col_types = FALSE, progress = FALSE)
thresholds <- readr::read_tsv("config/qc_ren.tsv", show_col_types = FALSE)
if (!nrow(thresholds) || any(thresholds$status != "approved")) cli::cli_abort("Ren QC thresholds are not fully approved.")
evaluated <- apply_qc_thresholds(scores, thresholds, approved = TRUE)
output_path <- "data_processed/ren_2023/ren_state_niche_qc.tsv.gz"
readr::write_tsv(evaluated, output_path, na = "")
summary <- qc_summary(evaluated) |>
  dplyr::mutate(retained_fraction = .data$passes_core_qc / .data$input, output_sha256 = sha256_file(output_path))
readr::write_tsv(summary, "logs/ren_qc_summary.tsv")
print(summary, n = Inf)
