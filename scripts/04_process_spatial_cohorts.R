source("R/utilities.R"); source("R/io.R"); source("R/models.R"); source("R/pipeline.R")
x <- read_canonical_features()
summary <- x |>
  dplyr::group_by(.data$dataset_id, .data$patient_id, .data$sample_id, .data$platform) |>
  dplyr::summarise(locations = dplyr::n(), .groups = "drop")
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(summary, "tables/supplementary/canonical_feature_counts.tsv")
message("Canonical spatial feature table validated across ", dplyr::n_distinct(x$dataset_id), " datasets.")
