invisible(lapply(c("R/utilities.R", "R/io.R", "R/pipeline.R"), source))
files <- sort(list.files("data_processed/sonpatki_2026/qc_scores", pattern = "_scores[.]tsv[.]gz$", full.names = TRUE))
if (length(files) != 28L) cli::cli_abort("Expected 28 QC-scored Sonpatki sections.")
axes <- c("hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score")
rows <- lapply(files, function(path) {
  x <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE) |>
    dplyr::filter(.data$passes_core_qc) |>
    dplyr::select(
      dataset_id, patient_id, sample_id, platform, feature_id, x_coord, y_coord,
      source_platform, source_anatomical_feature, source_anatomical_feature_cnv,
      source_metaprogram, source_greenwald_metaprogram, source_malignancy,
      cna_malignancy_score, npc_probability, opc_probability, ac_probability,
      mes_probability, mes_dominant, state_confidence, mixed_state, state_entropy,
      dplyr::all_of(axes)
    )
  x
})
canonical <- dplyr::bind_rows(rows)
if (nrow(canonical) != 97265L) cli::cli_abort("Sonpatki canonical assembly did not retain the approved 97,265 spots.")
canonical <- validate_canonical_metadata(canonical)
if (anyNA(canonical[canonical_feature_columns()]) || any(!is.finite(canonical$cna_malignancy_score))) cli::cli_abort("Sonpatki canonical features contain missing or non-finite model values.")
path <- "data_processed/sonpatki_2026/canonical_features.tsv.gz"
readr::write_tsv(canonical, path, na = "")
validated <- read_canonical_features(path)
audit <- tibble::tibble(
  qc_passing_spots = nrow(validated),
  patients = dplyr::n_distinct(validated$patient_id),
  sections = dplyr::n_distinct(validated$sample_id),
  cna_min = min(validated$cna_malignancy_score),
  cna_max = max(validated$cna_malignancy_score),
  output_file = path,
  output_sha256 = sha256_file(path)
)
readr::write_tsv(audit, "logs/sonpatki_feature_assembly_audit.tsv")
print(audit)
