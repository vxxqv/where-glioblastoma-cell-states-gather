invisible(lapply(c("R/utilities.R", "R/qc.R", "R/plotting.R"), source))
files <- sort(list.files("data_processed/sonpatki_2026/scores", pattern = "_scores[.]tsv[.]gz$", full.names = TRUE))
thresholds <- readr::read_tsv("logs/sonpatki_qc_threshold_proposals.tsv", show_col_types = FALSE)
review <- dplyr::bind_rows(lapply(files, function(path) {
  scores <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE) |>
    dplyr::mutate(percent_mt = 0)
  evaluated <- apply_qc_thresholds(scores, thresholds, approved = TRUE)
  dplyr::summarise(
    evaluated,
    patient_id = dplyr::first(.data$patient_id),
    sample_id = dplyr::first(.data$sample_id),
    input = dplyr::n(),
    retained = sum(.data$passes_core_qc),
    retained_fraction = mean(.data$passes_core_qc)
  )
}))
plot <- ggplot2::ggplot(review, ggplot2::aes(x = stats::reorder(sample_id, retained_fraction), y = retained_fraction, colour = patient_id)) +
  ggplot2::geom_segment(ggplot2::aes(xend = sample_id, y = 0.85, yend = retained_fraction), linewidth = 0.8, alpha = 0.7) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::geom_hline(yintercept = 0.85, linetype = 2, colour = "#8A8A8A") +
  ggplot2::coord_flip() +
  ggplot2::scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0.82, 1.005)) +
  ggplot2::labs(title = "Sonpatki QC retains the central expression range", subtitle = "Each point is one spatial section after section-specific robust filtering", x = NULL, y = "Spots retained", colour = "Patient") +
  gbm_theme() +
  ggplot2::theme(legend.position = "right")
dir.create("figures/supplementary", recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave("figures/supplementary/FigS01_sonpatki_qc.png", plot, width = 8.4, height = 8.2, dpi = 320, bg = "white")
ggplot2::ggsave("figures/supplementary/FigS01_sonpatki_qc.pdf", plot, width = 8.4, height = 8.2, device = grDevices::cairo_pdf, bg = "white")
ggplot2::ggsave("figures/supplementary/FigS01_sonpatki_qc.tiff", plot, width = 8.4, height = 8.2, dpi = 500, compression = "lzw", bg = "white")
readr::write_tsv(review, "logs/sonpatki_qc_review_summary.tsv")
print(dplyr::summarise(review, sections = dplyr::n(), minimum_retained = min(.data$retained_fraction), median_retained = stats::median(.data$retained_fraction), total_retained = sum(.data$retained), total_input = sum(.data$input)))
