invisible(lapply(c("R/utilities.R", "R/qc.R", "R/plotting.R"), source))
scores <- readr::read_tsv("data_processed/ren_2023/ren_state_niche_scores.tsv.gz", show_col_types = FALSE, progress = FALSE)
thresholds <- readr::read_tsv("logs/ren_qc_threshold_proposals.tsv", show_col_types = FALSE)
evaluated <- apply_qc_thresholds(scores, thresholds, approved = TRUE)
summary <- qc_summary(evaluated) |>
  dplyr::mutate(retained_fraction = .data$passes_core_qc / .data$input)
plot_data <- dplyr::select(scores, sample_id, total_counts, detected_features, percent_mt) |>
  tidyr::pivot_longer(c(total_counts, detected_features, percent_mt), names_to = "metric", values_to = "value") |>
  dplyr::mutate(
    display_value = dplyr::if_else(.data$metric == "percent_mt", .data$value, log10(.data$value + 1)),
    metric = factor(.data$metric, levels = c("total_counts", "detected_features", "percent_mt"), labels = c("log10 total expression", "log10 detected genes", "mitochondrial percentage"))
  )
threshold_data <- dplyr::bind_rows(
  dplyr::transmute(thresholds, sample_id, metric = "log10 total expression", lower = log10(.data$min_counts + 1), upper = log10(.data$max_counts + 1)),
  dplyr::transmute(thresholds, sample_id, metric = "log10 detected genes", lower = log10(.data$min_features + 1), upper = log10(.data$max_features + 1)),
  dplyr::transmute(thresholds, sample_id, metric = "mitochondrial percentage", lower = NA_real_, upper = .data$max_percent_mt)
)
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = sample_id, y = display_value, fill = sample_id)) +
  ggplot2::geom_violin(scale = "width", trim = TRUE, colour = "white", linewidth = 0.25) +
  ggplot2::geom_point(data = threshold_data, ggplot2::aes(x = sample_id, y = lower), inherit.aes = FALSE, shape = 25, size = 2.2, fill = "#1B1F23", colour = "white") +
  ggplot2::geom_point(data = threshold_data, ggplot2::aes(x = sample_id, y = upper), inherit.aes = FALSE, shape = 24, size = 2.2, fill = "#1B1F23", colour = "white") +
  ggplot2::facet_wrap(~metric, scales = "free_y", nrow = 1) +
  ggplot2::scale_fill_manual(values = c(GBM_2 = "#00A6A6", GBM_3 = "#F18F01", GBM_5 = "#7A5195")) +
  ggplot2::labs(title = "Ren cohort QC retains the central spatial distributions", subtitle = "Downward and upward triangles mark the proposed lower and upper limits", x = NULL, y = NULL) +
  gbm_theme() +
  ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(face = "bold"))
dir.create("figures/supplementary", recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave("figures/supplementary/FigS03_ren_qc.png", plot, width = 10, height = 4.2, dpi = 320, bg = "white")
ggplot2::ggsave("figures/supplementary/FigS03_ren_qc.pdf", plot, width = 10, height = 4.2, device = grDevices::cairo_pdf, bg = "white")
ggplot2::ggsave("figures/supplementary/FigS03_ren_qc.tiff", plot, width = 10, height = 4.2, dpi = 500, compression = "lzw", bg = "white")
readr::write_tsv(summary, "logs/ren_qc_review_summary.tsv")
print(summary, n = Inf)
