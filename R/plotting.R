state_palette <- function() c(NPC = "#0072B2", OPC = "#56B4E9", AC = "#009E73", MES = "#D55E00", Mixed = "#7F7F7F")

gbm_theme <- function(base_size = 9, base_family = "Arial") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.12), margin = ggplot2::margin(b = 7)),
      plot.subtitle = ggplot2::element_text(color = "#4D4D4D", margin = ggplot2::margin(b = 9)),
      axis.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linewidth = 0.25, color = "#E6E6E6"),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(8, 10, 8, 8)
    )
}

save_plot_bundle <- function(plot, stem, width, height, dpi = 300, plotted_data = NULL, parameters = list()) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  image_paths <- paste0(stem, c(".pdf", ".svg", ".png", ".tiff"))
  ggplot2::ggsave(image_paths[1], plot, width = width, height = height, units = "in", device = grDevices::cairo_pdf)
  ggplot2::ggsave(image_paths[2], plot, width = width, height = height, units = "in")
  ggplot2::ggsave(image_paths[3], plot, width = width, height = height, units = "in", dpi = dpi)
  ggplot2::ggsave(image_paths[4], plot, width = width, height = height, units = "in", dpi = max(500, dpi), compression = "lzw")
  output_paths <- image_paths
  if (!is.null(plotted_data)) output_paths <- c(output_paths, atomic_write_tsv(plotted_data, paste0(stem, ".tsv")))
  output_paths <- c(output_paths, write_json_sidecar(image_paths[1], target = basename(stem), parameters = parameters))
  normalizePath(output_paths, winslash = "/", mustWork = TRUE)
}

plot_spatial_score <- function(meta, score, title = NULL) {
  assert_columns(meta, c("x_coord", "y_coord", "sample_id", score), "spatial plot data")
  ggplot2::ggplot(meta, ggplot2::aes(x = .data$x_coord, y = .data$y_coord, color = .data[[score]])) +
    ggplot2::geom_point(size = 0.4) +
    ggplot2::facet_wrap(~sample_id, scales = "free") +
    ggplot2::scale_y_reverse() +
    ggplot2::coord_equal() +
    ggplot2::scale_color_viridis_c(option = "C") +
    ggplot2::labs(title = title, color = score) +
    ggplot2::theme_void(base_size = 8, base_family = "Arial") +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold"))
}

plot_landscape <- function(grid, x, y, value = "probability") {
  assert_columns(grid, c(x, y, value, "in_support"), "landscape plot data")
  ggplot2::ggplot(dplyr::filter(grid, .data$in_support), ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[value]])) +
    ggplot2::geom_raster(interpolate = TRUE) +
    ggplot2::geom_contour(ggplot2::aes(z = .data[[value]]), color = "white", alpha = 0.75, linewidth = 0.28) +
    ggplot2::scale_fill_viridis_c(option = "magma", direction = -1) +
    ggplot2::coord_equal() +
    ggplot2::labs(fill = if (value == "probability") "MES probability" else "Effective potential") +
    gbm_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

plot_lopo_performance <- function(performance, metric = "log_loss") {
  assert_columns(performance, c("model_id", "patient_id", metric), "LOPO performance")
  ggplot2::ggplot(performance, ggplot2::aes(.data$model_id, .data[[metric]], group = .data$patient_id)) +
    ggplot2::geom_line(color = "#777777", alpha = 0.24, linewidth = 0.35) +
    ggplot2::geom_point(ggplot2::aes(color = .data$model_id), size = 1.65, alpha = 0.82, show.legend = FALSE) +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.62, linewidth = 0.55, color = "#111111") +
    ggplot2::scale_color_viridis_d(option = "turbo", end = 0.88) +
    ggplot2::labs(x = "Predeclared model", y = gsub("_", " ", metric), subtitle = "Lines connect the same held-out patient") +
    gbm_theme()
}

plot_counterfactual_phase <- function(results, axis_a = "hypoxia_score", axis_b = "mechano_score") {
  surface <- results |>
    dplyr::filter(.data$axis_a == axis_a, .data$axis_b == axis_b, .data$in_support) |>
    dplyr::group_by(.data$shift_a, .data$shift_b) |>
    dplyr::summarise(probability = mean(.data$probability, na.rm = TRUE), .groups = "drop")
  if (!nrow(surface)) cli::cli_abort("No supported joint counterfactual grid is available.")
  surface <- dplyr::mutate(surface, label_colour = dplyr::if_else(.data$probability >= 0.55, "white", "#111111"))
  ggplot2::ggplot(surface, ggplot2::aes(.data$shift_a, .data$shift_b, fill = .data$probability)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$probability), color = .data$label_colour), fontface = "bold", size = 3) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(surface$shift_a))) +
    ggplot2::scale_y_continuous(breaks = sort(unique(surface$shift_b))) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "Hypoxia proxy shift (SD)", y = "ECM/mechanotransduction proxy shift (SD)", fill = "MES probability", subtitle = "Model-based, non-causal re-equilibration") +
    gbm_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}
