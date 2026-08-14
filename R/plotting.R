state_palette <- function() c(NPC = "#0072B2", OPC = "#56B4E9", AC = "#009E73", MES = "#D55E00", Mixed = "#7F7F7F")

gbm_theme <- function(base_size = 9, base_family = "sans") {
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
  ggplot2::ggsave(image_paths[2], plot, width = width, height = height, units = "in", device = grDevices::svg)
  ggplot2::ggsave(image_paths[3], plot, width = width, height = height, units = "in", dpi = dpi)
  ggplot2::ggsave(image_paths[4], plot, width = width, height = height, units = "in", dpi = max(500, dpi), compression = "lzw")
  output_paths <- image_paths
  if (!is.null(plotted_data)) output_paths <- c(output_paths, atomic_write_tsv(plotted_data, paste0(stem, ".tsv")))
  output_paths <- c(output_paths, write_json_sidecar(image_paths[1], target = basename(stem), parameters = parameters))
  normalizePath(output_paths, winslash = "/", mustWork = TRUE)
}

plot_qc_distributions <- function(meta, thresholds) {
  assert_columns(meta, c("patient_id", "sample_id", "source_region_annotation", "detected_features", "total_counts", "percent_mt"), "QC plot metadata")
  assert_columns(thresholds, c("sample_id", "min_features", "max_features", "min_counts", "max_counts", "max_percent_mt"), "QC threshold proposals")
  labels <- meta |>
    dplyr::distinct(.data$patient_id, .data$sample_id, .data$source_region_annotation) |>
    dplyr::arrange(.data$patient_id, .data$sample_id) |>
    dplyr::mutate(section_label = paste(.data$patient_id, .data$sample_id, .data$source_region_annotation, sep = " | "))
  observed <- meta |>
    dplyr::left_join(labels, by = c("patient_id", "sample_id", "source_region_annotation")) |>
    dplyr::select(sample_id, section_label, detected_features, total_counts, percent_mt) |>
    tidyr::pivot_longer(dplyr::all_of(c("detected_features", "total_counts", "percent_mt")), names_to = "metric", values_to = "raw_value") |>
    dplyr::mutate(
      metric_label = dplyr::recode(.data$metric, detected_features = "Detected genes (log10)", total_counts = "Total counts (log10)", percent_mt = "Mitochondrial reads (%)"),
      plot_value = dplyr::if_else(.data$metric == "percent_mt", .data$raw_value, log10(pmax(.data$raw_value, 1)))
    )
  proposed <- thresholds |>
    dplyr::left_join(dplyr::select(labels, sample_id, section_label), by = "sample_id") |>
    dplyr::transmute(
      .data$sample_id,
      .data$section_label,
      min_features = .data$min_features,
      max_features = .data$max_features,
      min_counts = .data$min_counts,
      max_counts = .data$max_counts,
      max_percent_mt = .data$max_percent_mt
    ) |>
    tidyr::pivot_longer(dplyr::all_of(c("min_features", "max_features", "min_counts", "max_counts", "max_percent_mt")), names_to = "threshold", values_to = "raw_value") |>
    dplyr::mutate(
      metric = dplyr::case_when(grepl("features", .data$threshold) ~ "detected_features", grepl("counts", .data$threshold) ~ "total_counts", TRUE ~ "percent_mt"),
      bound = dplyr::if_else(startsWith(.data$threshold, "min"), "Lower proposal", "Upper proposal"),
      metric_label = dplyr::recode(.data$metric, detected_features = "Detected genes (log10)", total_counts = "Total counts (log10)", percent_mt = "Mitochondrial reads (%)"),
      plot_value = dplyr::if_else(.data$metric == "percent_mt", .data$raw_value, log10(pmax(.data$raw_value, 1)))
    )
  label_levels <- rev(labels$section_label)
  observed$section_label <- factor(observed$section_label, levels = label_levels)
  proposed$section_label <- factor(proposed$section_label, levels = label_levels)
  plot <- ggplot2::ggplot(observed, ggplot2::aes(.data$plot_value, .data$section_label)) +
    ggplot2::geom_boxplot(width = 0.58, outlier.alpha = 0.10, outlier.size = 0.35, fill = "#B9D9EB", color = "#163A59", linewidth = 0.38) +
    ggplot2::geom_point(data = proposed, ggplot2::aes(shape = .data$bound), size = 2.15, stroke = 0.55, fill = "#F2C14E", color = "#624A00") +
    ggplot2::facet_wrap(~metric_label, ncol = 1, scales = "free_x") +
    ggplot2::scale_shape_manual(values = c("Lower proposal" = 24, "Upper proposal" = 25)) +
    ggplot2::labs(
      title = "Greenwald section-level QC distributions",
      subtitle = "Input Visium spots across 13 sections and five patients (n = 25,488)",
      x = NULL,
      y = NULL,
      shape = NULL,
      caption = "Gold triangles mark proposed review bounds. No exclusions have been applied."
    ) +
    gbm_theme(base_size = 9.5) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.major.y = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0, color = "#163A59"),
      axis.text.y = ggplot2::element_text(size = 7.2, color = "#222222"),
      plot.caption = ggplot2::element_text(hjust = 0, color = "#555555")
    )
  list(plot = plot, observed = observed, proposed = proposed)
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
    ggplot2::theme_void(base_size = 8, base_family = "sans") +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold"))
}

plot_landscape <- function(grid, x, y, value = "probability", title = NULL, subtitle = NULL, limits = NULL) {
  assert_columns(grid, c(x, y, value, "in_support"), "landscape plot data")
  labels <- c(
    hypoxia_score = "Hypoxia programme score (SD)",
    glycolysis_score = "Glycolysis programme score (SD)",
    mechano_score = "ECM and mechanotransduction score (SD)",
    myeloid_score = "Myeloid programme score (SD)"
  )
  supported <- dplyr::filter(grid, .data$in_support)
  if (!nrow(supported)) cli::cli_abort("Landscape has no empirically supported grid points.")
  ggplot2::ggplot(supported, ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[value]])) +
    ggplot2::geom_tile(width = diff(range(grid[[x]])) / (dplyr::n_distinct(grid[[x]]) - 1), height = diff(range(grid[[y]])) / (dplyr::n_distinct(grid[[y]]) - 1)) +
    ggplot2::geom_contour(
      ggplot2::aes(x = .data[[x]], y = .data[[y]], z = .data[[value]]),
      inherit.aes = FALSE,
      color = "white",
      alpha = 0.8,
      linewidth = 0.33,
      bins = 7
    ) +
    ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, limits = limits, na.value = "white") +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = labels[[x]] %||% x,
      y = labels[[y]] %||% y,
      fill = if (value == "probability") "Fitted MES\nprobability" else "Effective\npotential"
    ) +
    gbm_theme(base_size = 9.5) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 11),
      legend.key.height = grid::unit(0.7, "in")
    )
}

plot_landscape_pair <- function(hypoxia_mechano, glycolysis_myeloid) {
  require_namespaces("cowplot", "Install cowplot to assemble the landscape figure.")
  limits <- range(c(
    hypoxia_mechano$probability[hypoxia_mechano$in_support],
    glycolysis_myeloid$probability[glycolysis_myeloid$in_support]
  ))
  a <- plot_landscape(
    hypoxia_mechano,
    "hypoxia_score",
    "mechano_score",
    title = "Hypoxia and tissue remodelling",
    subtitle = sprintf("%.1f%% of the grid lies within empirical support", 100 * mean(hypoxia_mechano$in_support)),
    limits = limits
  )
  b <- plot_landscape(
    glycolysis_myeloid,
    "glycolysis_score",
    "myeloid_score",
    title = "Glycolysis and myeloid context",
    subtitle = sprintf("%.1f%% of the grid lies within empirical support", 100 * mean(glycolysis_myeloid$in_support)),
    limits = limits
  )
  legend <- cowplot::get_legend(a + ggplot2::theme(legend.position = "right"))
  panels <- cowplot::plot_grid(
    a + ggplot2::theme(legend.position = "none"),
    b + ggplot2::theme(legend.position = "none"),
    legend,
    nrow = 1,
    rel_widths = c(1, 1, 0.13)
  )
  header <- cowplot::ggdraw() +
    cowplot::draw_label("Where MES-like states gather in the fitted tissue landscape", x = 0, y = 0.78, hjust = 0, fontface = "bold", size = 15) +
    cowplot::draw_label("Patient-balanced predictions from the frozen M4 model | white space marks unsupported combinations", x = 0, y = 0.18, hjust = 0, color = "#4D4D4D", size = 10)
  footer <- cowplot::ggdraw() +
    cowplot::draw_label("Probabilities are predictive associations, not physical energy or causal treatment effects.", x = 0, hjust = 0, color = "#475569", size = 8.5)
  cowplot::plot_grid(header, panels, footer, ncol = 1, rel_heights = c(0.14, 1, 0.07))
}

plot_lopo_performance <- function(performance) {
  metrics <- c(log_loss = "Log loss | lower is better", auroc = "AUROC | higher is better", auprc = "AUPRC | higher is better")
  assert_columns(performance, c("model_id", "patient_id", names(metrics)), "LOPO performance")
  long <- performance |>
    dplyr::mutate(model_id = factor(.data$model_id, levels = paste0("M", 0:4))) |>
    tidyr::pivot_longer(dplyr::all_of(names(metrics)), names_to = "metric", values_to = "value") |>
    dplyr::mutate(metric = factor(.data$metric, levels = names(metrics), labels = unname(metrics)))
  medians <- long |>
    dplyr::group_by(.data$model_id, .data$metric) |>
    dplyr::summarise(value = stats::median(.data$value), .groups = "drop")
  ggplot2::ggplot(long, ggplot2::aes(.data$model_id, .data$value, group = .data$patient_id)) +
    ggplot2::geom_line(color = "#8B949E", alpha = 0.42, linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$model_id), shape = 21, color = "white", stroke = 0.5, size = 2.7, alpha = 0.9, show.legend = FALSE) +
    ggplot2::geom_point(data = medians, ggplot2::aes(group = NULL), shape = 23, fill = "#F7C948", color = "#111827", stroke = 0.65, size = 3.6) +
    ggplot2::geom_text(data = medians, ggplot2::aes(label = sprintf("%.2f", .data$value), group = NULL), nudge_y = 0.055, fontface = "bold", size = 2.6, color = "#111827") +
    ggplot2::facet_wrap(~metric, scales = "free_y", nrow = 1) +
    ggplot2::scale_fill_manual(values = c(M0 = "#CBD5E1", M1 = "#93C5FD", M2 = "#60A5FA", M3 = "#2563EB", M4 = "#DC2626")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.14))) +
    ggplot2::labs(
      title = "Neighbourhood context sharpens held-out patient predictions",
      subtitle = "Five patients and 22,944 spatial locations | gold diamonds show patient medians",
      x = "Predeclared model",
      y = NULL,
      caption = "Each grey line follows one held-out patient. M4 adds section-local neighbourhood information."
    ) +
    gbm_theme(base_size = 10) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(color = "#0F172A", size = 9.4),
      plot.caption = ggplot2::element_text(hjust = 0, color = "#475569"),
      axis.text.x = ggplot2::element_text(face = "bold")
    )
}

plot_counterfactual_phase <- function(summary) {
  assert_columns(summary, c("axis_a", "shift_a", "axis_b", "shift_b", "patient_id", "probability_change"), "counterfactual summary")
  axes <- c("hypoxia_score", "mechano_score", "glycolysis_score", "myeloid_score")
  labels <- c(
    hypoxia_score = "Hypoxia",
    mechano_score = "Tissue remodelling",
    glycolysis_score = "Glycolysis",
    myeloid_score = "Myeloid context"
  )
  singles <- summary |>
    dplyr::filter(.data$axis_a %in% axes, .data$shift_a == -1, is.na(.data$axis_b)) |>
    dplyr::group_by(.data$axis_a) |>
    dplyr::summarise(change = stats::median(.data$probability_change), .groups = "drop") |>
    dplyr::transmute(axis_x = .data$axis_a, axis_y = .data$axis_a, .data$change)
  joints <- summary |>
    dplyr::filter(.data$axis_a %in% axes, .data$axis_b %in% axes, .data$shift_a == -1, .data$shift_b == -1) |>
    dplyr::group_by(.data$axis_a, .data$axis_b) |>
    dplyr::summarise(change = stats::median(.data$probability_change), .groups = "drop")
  matrix <- dplyr::bind_rows(
    singles,
    dplyr::transmute(joints, axis_x = .data$axis_a, axis_y = .data$axis_b, .data$change),
    dplyr::transmute(joints, axis_x = .data$axis_b, axis_y = .data$axis_a, .data$change)
  ) |>
    dplyr::mutate(
      axis_x = factor(labels[.data$axis_x], levels = unname(labels)),
      axis_y = factor(labels[.data$axis_y], levels = rev(unname(labels))),
      label = sprintf("%+.1f pp", 100 * .data$change),
      label_colour = dplyr::if_else(abs(.data$change) >= 0.12, "white", "#111827")
    )
  limit <- max(abs(matrix$change))
  patient_count <- dplyr::n_distinct(summary$patient_id)
  ggplot2::ggplot(matrix, ggplot2::aes(.data$axis_x, .data$axis_y, fill = .data$change)) +
    ggplot2::geom_tile(color = "white", linewidth = 2) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label, color = .data$label_colour), fontface = "bold", size = 4.2) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#FFF7E6", high = "#D97706", midpoint = 0, limits = c(-limit, limit)) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "Predicted MES shifts under one-SD niche reductions",
      subtitle = paste0("Diagonal cells show single-axis shifts | off-diagonal cells show paired shifts | median across ", patient_count, " patients"),
      x = NULL,
      y = NULL,
      fill = "MES probability\nchange",
      caption = "Percentage-point changes are model-based, restricted to empirical support, and are not causal treatment effects."
    ) +
    gbm_theme(base_size = 10.5) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 28, hjust = 1, face = "bold"),
      axis.text.y = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, color = "#475569")
    )
}
