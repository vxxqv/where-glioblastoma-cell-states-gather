invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
require_namespaces("cowplot", "Final multipanel figures require cowplot.")
ink <- "#172033"
muted <- "#667085"
cohort_colours <- c(Sonpatki = "#3478A8", Greenwald = "#6A3D9A", Ren = "#F28E5B")
programme_levels <- c("Hypoxia", "Glycolysis", "Tissue remodelling", "Myeloid context", "Vascular", "Invasive neuronal")
spatial <- readr::read_tsv("tables/main/Table02_spatial_programme_associations.tsv", show_col_types = FALSE) |>
  dplyr::mutate(
    programme = factor(.data$programme, levels = rev(programme_levels)),
    cohort = factor(.data$cohort, levels = c("Sonpatki", "Greenwald", "Ren")),
    result = dplyr::if_else(.data$significant, "Permutation supported", "Not supported")
  )
fig02 <- ggplot2::ggplot(spatial, ggplot2::aes(y = .data$programme)) +
  ggplot2::geom_segment(ggplot2::aes(x = .data$null_mean, xend = .data$observed, yend = .data$programme), colour = "#BCC5D1", linewidth = 1.25) +
  ggplot2::geom_point(ggplot2::aes(x = .data$null_mean), shape = 21, fill = "white", colour = "#7B8794", stroke = 0.75, size = 2.8) +
  ggplot2::geom_point(ggplot2::aes(x = .data$observed, fill = .data$cohort, shape = .data$result), colour = "white", stroke = 0.7, size = 3.6) +
  ggplot2::geom_vline(xintercept = 0, colour = "#D5DBE4", linewidth = 0.45) +
  ggplot2::facet_wrap(~cohort, nrow = 1) +
  ggplot2::scale_fill_manual(values = cohort_colours, guide = "none") +
  ggplot2::scale_shape_manual(
    values = c("Permutation supported" = 21, "Not supported" = 24),
    guide = ggplot2::guide_legend(
      override.aes = list(fill = c("#3478A8", "white"), colour = c("white", "#172033"), size = 3.6)
    )
  ) +
  ggplot2::labs(
    title = "Spatial programme associations recur across independent cohorts",
    subtitle = "Filled symbols show observed bivariate Moran statistics | open circles show section-preserving permutation means | 1,000 permutations per programme",
    x = "Spatial association with MES-like state probability",
    y = NULL,
    shape = NULL,
    caption = "The Ren myeloid association was the only result not supported after multiplicity correction."
  ) +
  gbm_theme(base_size = 10.5) +
  ggplot2::theme(
    legend.position = "top",
    panel.grid.major.y = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 10.5, colour = ink),
    axis.text.y = ggplot2::element_text(colour = ink),
    plot.caption = ggplot2::element_text(hjust = 0, colour = muted)
  )
save_plot_bundle(fig02, "figures/main/Fig02_spatial_programme_associations", 12, 5.5, dpi = 320, plotted_data = spatial)
performance_files <- c(
  Sonpatki = "tables/main/sonpatki_model_performance.tsv",
  Greenwald = "tables/main/model_performance.tsv",
  Ren = "tables/main/ren_external_performance.tsv"
)
performance <- purrr::imap_dfr(performance_files, function(path, cohort) {
  readr::read_tsv(path, show_col_types = FALSE) |>
    dplyr::filter(.data$model_id %in% c("M1", "M4")) |>
    dplyr::select(patient_id, model_id, log_loss, brier, auroc, auprc) |>
    tidyr::pivot_wider(names_from = model_id, values_from = c(log_loss, brier, auroc, auprc), names_sep = "__") |>
    dplyr::transmute(
      cohort = cohort,
      patient_id,
      log_loss = .data$log_loss__M1 - .data$log_loss__M4,
      brier = .data$brier__M1 - .data$brier__M4,
      auroc = .data$auroc__M4 - .data$auroc__M1,
      auprc = .data$auprc__M4 - .data$auprc__M1
    )
}) |>
  tidyr::pivot_longer(c(log_loss, brier, auroc, auprc), names_to = "metric", values_to = "improvement") |>
  dplyr::filter(is.finite(.data$improvement)) |>
  dplyr::mutate(
    cohort = factor(.data$cohort, levels = c("Sonpatki", "Greenwald", "Ren")),
    metric = factor(.data$metric, levels = c("log_loss", "brier", "auroc", "auprc"), labels = c("Log loss", "Brier score", "AUROC", "AUPRC"))
  )
medians <- performance |>
  dplyr::group_by(.data$cohort, .data$metric) |>
  dplyr::summarise(improvement = stats::median(.data$improvement), .groups = "drop")
fig03 <- ggplot2::ggplot(performance, ggplot2::aes(x = .data$improvement, y = .data$cohort)) +
  ggplot2::geom_vline(xintercept = 0, colour = "#6B7280", linewidth = 0.6) +
  ggplot2::geom_point(ggplot2::aes(fill = .data$cohort), shape = 21, colour = "white", stroke = 0.55, size = 2.7, alpha = 0.72, position = ggplot2::position_jitter(height = 0.11, width = 0, seed = 19082019), show.legend = FALSE) +
  ggplot2::geom_point(data = medians, ggplot2::aes(fill = .data$cohort), shape = 23, colour = ink, stroke = 0.7, size = 4.3, show.legend = FALSE) +
  ggplot2::facet_wrap(~metric, scales = "free_x", nrow = 1) +
  ggplot2::scale_fill_manual(values = cohort_colours) +
  ggplot2::labs(
    title = "Neighbourhood context improves prediction in held-out and external patients",
    subtitle = "Each circle is one patient | diamonds show cohort medians | positive values favour M4 over the hypoxia-only M1 model",
    x = "Patient-level improvement",
    y = NULL,
    caption = "AUROC and AUPRC are omitted when a held-out patient contains only one outcome class. Ren evaluates frozen Sonpatki-model transfer."
  ) +
  gbm_theme(base_size = 10.5) +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(colour = ink),
    axis.text.y = ggplot2::element_text(face = "bold", colour = ink),
    plot.caption = ggplot2::element_text(hjust = 0, colour = muted)
  )
save_plot_bundle(fig03, "figures/main/Fig03_predictive_validation", 12, 4.8, dpi = 320, plotted_data = performance)
hypoxia_mechano <- readr::read_tsv("data_processed/sonpatki_2026/model/landscape_hypoxia_mechano.tsv.gz", show_col_types = FALSE)
glycolysis_myeloid <- readr::read_tsv("data_processed/sonpatki_2026/model/landscape_glycolysis_myeloid.tsv.gz", show_col_types = FALSE)
fig04 <- plot_landscape_pair(hypoxia_mechano, glycolysis_myeloid)
save_plot_bundle(
  fig04,
  "figures/main/Fig04_sonpatki_state_landscapes",
  12,
  6.2,
  dpi = 320,
  plotted_data = dplyr::bind_rows(
    dplyr::mutate(hypoxia_mechano, landscape = "hypoxia_mechano"),
    dplyr::mutate(glycolysis_myeloid, landscape = "glycolysis_myeloid")
  )
)
counterfactual <- readr::read_tsv("tables/main/sonpatki_counterfactual_summary.tsv", show_col_types = FALSE)
fig05 <- plot_counterfactual_phase(counterfactual)
save_plot_bundle(fig05, "figures/main/Fig05_supported_counterfactuals", 9, 7, dpi = 320, plotted_data = counterfactual)
ablation <- readr::read_tsv("tables/supplementary/sonpatki_axis_ablation_comparison.tsv", show_col_types = FALSE) |>
  dplyr::mutate(programme = sub("M4_without_", "", .data$model_id)) |>
  dplyr::mutate(programme = dplyr::recode(.data$programme, hypoxia_score = "Hypoxia", glycolysis_score = "Glycolysis", mechano_score = "Tissue remodelling", myeloid_score = "Myeloid context", vascular_score = "Vascular", invasive_neuronal_score = "Invasive neuronal"))
ablation_summary <- ablation |>
  dplyr::group_by(.data$programme) |>
  dplyr::summarise(median_cost = stats::median(.data$log_loss_cost), lower = stats::quantile(.data$log_loss_cost, 0.25), upper = stats::quantile(.data$log_loss_cost, 0.75), .groups = "drop") |>
  dplyr::mutate(programme = factor(.data$programme, levels = .data$programme[order(.data$median_cost)]))
panel_a <- ggplot2::ggplot(ablation_summary, ggplot2::aes(.data$median_cost, .data$programme)) +
  ggplot2::geom_vline(xintercept = 0, colour = "#6B7280", linewidth = 0.5) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lower, xmax = .data$upper), width = 0, colour = "#91A0B2", linewidth = 1) +
  ggplot2::geom_point(shape = 21, fill = "#3478A8", colour = "white", stroke = 0.65, size = 3.4) +
  ggplot2::labs(title = "A  Programme removal", subtitle = "Median and interquartile patient cost", x = "Increase in held-out log loss", y = NULL) +
  gbm_theme(base_size = 10) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
k <- readr::read_tsv("tables/supplementary/sonpatki_knn_sensitivity_coefficients.tsv", show_col_types = FALSE) |>
  dplyr::filter(.data$term %in% c("lag_mes_probability", "lag_myeloid_score")) |>
  dplyr::mutate(term = factor(.data$term, levels = c("lag_mes_probability", "lag_myeloid_score"), labels = c("Neighbouring MES probability", "Neighbouring myeloid score")))
panel_b <- ggplot2::ggplot(k, ggplot2::aes(.data$k, .data$estimate, colour = .data$term, shape = .data$term)) +
  ggplot2::geom_hline(yintercept = 0, colour = "#6B7280", linewidth = 0.5) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 3.2, stroke = 0.7) +
  ggplot2::scale_colour_manual(values = c("Neighbouring MES probability" = "#6A3D9A", "Neighbouring myeloid score" = "#F28E5B")) +
  ggplot2::scale_x_continuous(breaks = c(4, 8, 12)) +
  ggplot2::labs(title = "B  Neighbourhood size", subtitle = "Coefficient direction across registered k values", x = "Nearest neighbours", y = "Standardized coefficient", colour = NULL, shape = NULL) +
  gbm_theme(base_size = 10) +
  ggplot2::theme(legend.position = "top")
figs <- cowplot::plot_grid(panel_a, panel_b, nrow = 1, rel_widths = c(1.1, 1))
header <- cowplot::ggdraw() + cowplot::draw_label("Core conclusions are stable to programme removal and neighbourhood size", x = 0, hjust = 0, fontface = "bold", size = 15) + cowplot::draw_label("Sonpatki discovery cohort | 13 patient-held-out folds per ablation | converged final models for k = 4, 8, and 12", x = 0, y = 0.28, hjust = 0, colour = muted, size = 9.5)
figs01 <- cowplot::plot_grid(header, figs, ncol = 1, rel_heights = c(0.16, 1))
save_plot_bundle(figs01, "figures/supplementary/FigS04_robustness", 12, 5.5, dpi = 320, plotted_data = dplyr::bind_rows(dplyr::mutate(ablation, analysis = "ablation"), dplyr::mutate(k, analysis = "knn_sensitivity")))
audit <- tibble::tibble(
  main_figures_generated = 4L,
  supplementary_figures_generated = 1L,
  figure_one_locked = file.exists("figures/main/Spatial_State_Atlas_All_Cohorts.tiff"),
  status = "rendered"
)
readr::write_tsv(audit, "logs/final_figure_audit.tsv")
print(audit)
