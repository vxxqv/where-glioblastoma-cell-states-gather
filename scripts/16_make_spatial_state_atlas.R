library(ggplot2)
library(grid)
library(scales)
read_features <- function(path, dataset) {
  readr::read_tsv(path, show_col_types = FALSE, progress = FALSE) |>
    dplyr::transmute(
      dataset = dataset,
      patient_id = as.character(.data$patient_id),
      sample_id = as.character(.data$sample_id),
      x_coord = as.numeric(.data$x_coord),
      y_coord = as.numeric(.data$y_coord),
      mes_probability = as.numeric(.data$mes_probability)
    ) |>
    dplyr::group_by(.data$sample_id) |>
    dplyr::mutate(
      x = if (diff(range(.data$x_coord)) > 0) rescale(.data$x_coord) else 0.5,
      y = if (diff(range(.data$y_coord)) > 0) 1 - rescale(.data$y_coord) else 0.5,
      section_label = paste0(.data$patient_id[1], "  |  ", .data$sample_id[1])
    ) |>
    dplyr::ungroup()
}
sonpatki <- read_features("data_processed/sonpatki_2026/canonical_features.tsv.gz", "Sonpatki discovery cohort")
greenwald <- read_features("data_processed/combined/canonical_features.tsv.gz", "Greenwald replication cohort")
ren <- read_features("data_processed/ren_2023/canonical_replication_features.tsv.gz", "Ren replication cohort")
atlas <- dplyr::bind_rows(sonpatki, greenwald, ren)
if (nrow(atlas) != 126367L || dplyr::n_distinct(atlas$sample_id) != 44L) stop("Spatial atlas inputs are incomplete.")
palette <- c("#FFF3B0", "#FDB36B", "#E45A77", "#7B2A8A", "#24103D")
make_map <- function(data, columns, point_size, strip_size) {
  ggplot(data, aes(.data$x, .data$y, colour = .data$mes_probability)) +
    geom_point(size = point_size, shape = 16, stroke = 0, alpha = 0.95) +
    facet_wrap(vars(.data$section_label), ncol = columns) +
    scale_colour_gradientn(colours = palette, limits = c(0, 1), oob = squish) +
    coord_equal(xlim = c(-0.02, 1.02), ylim = c(-0.02, 1.02), expand = FALSE) +
    theme_void(base_family = "Arial") +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "#EEF1F6", colour = NA),
      strip.text = element_text(size = strip_size, face = "bold", colour = "#263247", margin = margin(3, 2, 3, 2)),
      panel.spacing = unit(2.6, "mm"),
      plot.margin = margin(2, 4, 2, 4)
    )
}
draw_atlas <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#F7F8FC", col = NA))
  grid.text("Spatial state maps across all analysed glioblastoma cohorts", x = 0.035, y = 0.965, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 25, fontface = "bold", col = "#172033"))
  grid.text("Every retained tissue section is shown on one MES-like state probability scale  |  126,367 spatial locations  |  21 patients  |  44 sections", x = 0.035, y = 0.932, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 11.5, col = "#667085"))
  grid.text("Sonpatki discovery cohort  |  13 patients  |  28 sections  |  97,265 locations", x = 0.035, y = 0.895, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 14, fontface = "bold", col = "#172033"))
  pushViewport(viewport(x = 0.47, y = 0.655, width = 0.89, height = 0.45))
  grid.draw(ggplotGrob(make_map(sonpatki, 7, 0.17, 6.7)))
  popViewport()
  grid.text("Greenwald replication cohort  |  5 patients  |  13 sections  |  22,944 locations", x = 0.035, y = 0.405, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 14, fontface = "bold", col = "#172033"))
  pushViewport(viewport(x = 0.47, y = 0.275, width = 0.89, height = 0.23))
  grid.draw(ggplotGrob(make_map(greenwald, 7, 0.22, 7.2)))
  popViewport()
  grid.text("Ren replication cohort  |  3 patients  |  3 sections  |  6,158 locations", x = 0.035, y = 0.135, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 14, fontface = "bold", col = "#172033"))
  pushViewport(viewport(x = 0.27, y = 0.066, width = 0.47, height = 0.10))
  grid.draw(ggplotGrob(make_map(ren, 3, 0.33, 8)))
  popViewport()
  gradient <- matrix(rev(grDevices::colorRampPalette(palette)(256)), ncol = 1)
  pushViewport(viewport(x = 0.945, y = 0.50, width = 0.012, height = 0.64))
  grid.raster(gradient, interpolate = TRUE)
  grid.rect(gp = gpar(fill = NA, col = "#263247", lwd = 0.8))
  popViewport()
  grid.text("MES-like state\nprobability", x = 0.945, y = 0.855, gp = gpar(fontfamily = "Arial", fontsize = 9.5, fontface = "bold", col = "#172033"))
  grid.text("1.0", x = 0.962, y = 0.82, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 9, col = "#263247"))
  grid.text("0.5", x = 0.962, y = 0.50, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 9, col = "#263247"))
  grid.text("0.0", x = 0.962, y = 0.18, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 9, col = "#263247"))
  grid.text("Coordinates are normalized within each section for comparison of spatial pattern, not physical scale.", x = 0.63, y = 0.025, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 8.8, col = "#667085"))
}
dir.create("figures/main", recursive = TRUE, showWarnings = FALSE)
png("figures/main/Spatial_State_Atlas_All_Cohorts.png", width = 4200, height = 3000, res = 200, bg = "#F7F8FC")
draw_atlas()
dev.off()
grDevices::cairo_pdf("figures/main/Spatial_State_Atlas_All_Cohorts.pdf", width = 21, height = 15, bg = "#F7F8FC")
draw_atlas()
dev.off()
grDevices::tiff("figures/main/Spatial_State_Atlas_All_Cohorts.tiff", width = 21, height = 15, units = "in", res = 500, compression = "lzw", bg = "#F7F8FC")
draw_atlas()
dev.off()
readr::write_tsv(
  atlas |>
    dplyr::count(.data$dataset, .data$patient_id, .data$sample_id, name = "locations"),
  "figures/main/Spatial_State_Atlas_All_Cohorts.tsv"
)
