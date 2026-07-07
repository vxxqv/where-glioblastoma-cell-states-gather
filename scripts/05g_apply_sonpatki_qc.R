invisible(lapply(c("R/utilities.R", "R/io.R", "R/qc.R"), source))
files <- sort(list.files("data_processed/sonpatki_2026/scores", pattern = "_scores[.]tsv[.]gz$", full.names = TRUE))
thresholds <- readr::read_tsv("config/qc_sonpatki.tsv", show_col_types = FALSE)
if (length(files) != 28L || any(thresholds$status != "approved")) cli::cli_abort("Sonpatki score files or approved QC thresholds are incomplete.")
output_dir <- "data_processed/sonpatki_2026/qc_scores"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
summary_rows <- list()
for (index in seq_along(files)) {
  scores <- readr::read_tsv(files[[index]], show_col_types = FALSE, progress = FALSE) |>
    dplyr::mutate(percent_mt = 0)
  evaluated <- apply_qc_thresholds(scores, thresholds, approved = TRUE)
  output_path <- file.path(output_dir, basename(files[[index]]))
  readr::write_tsv(evaluated, output_path, na = "")
  summary_rows[[index]] <- qc_summary(evaluated) |>
    dplyr::mutate(
      retained_fraction = .data$passes_core_qc / .data$input,
      output_file = output_path,
      output_sha256 = sha256_file(output_path)
    )
}
summary <- dplyr::bind_rows(summary_rows)
readr::write_tsv(summary, "logs/sonpatki_qc_summary.tsv")
print(dplyr::summarise(summary, sections = dplyr::n(), input = sum(.data$input), retained = sum(.data$passes_core_qc), retained_fraction = .data$retained / .data$input))
