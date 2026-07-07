invisible(lapply(c("R/utilities.R", "R/io.R", "R/pipeline.R"), source))
state_files <- sort(list.files("data_processed/greenwald_2024/state_scores", pattern = "_state_scores[.]tsv[.]gz$", full.names = TRUE))
niche_files <- sort(list.files("data_processed/greenwald_2024/niche_scores", pattern = "_niche_scores[.]tsv[.]gz$", full.names = TRUE))
if (length(state_files) != 13L || length(niche_files) != 13L) cli::cli_abort("Expected 13 state and 13 niche files.")
states <- dplyr::bind_rows(lapply(state_files, readr::read_tsv, show_col_types = FALSE, progress = FALSE))
niches <- dplyr::bind_rows(lapply(niche_files, readr::read_tsv, show_col_types = FALSE, progress = FALSE))
axes <- c("hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score")
assert_columns(states, c("feature_key", "npc_probability", "opc_probability", "ac_probability", "mes_probability", "mes_dominant"), "state scores")
assert_columns(niches, c("feature_key", "passes_core_qc", axes), "niche scores")
if (anyDuplicated(states$feature_key) || anyDuplicated(niches$feature_key)) cli::cli_abort("Feature keys must be unique before canonical assembly.")
features <- dplyr::inner_join(
  dplyr::select(states, dataset_id, patient_id, sample_id, platform, feature_id, feature_key, x_coord, y_coord, source_region_annotation, total_counts, detected_features, percent_mt, npc_probability, opc_probability, ac_probability, mes_probability, mes_dominant, state_confidence, mixed_state, state_entropy),
  dplyr::select(niches, feature_key, passes_core_qc, dplyr::all_of(axes)),
  by = "feature_key"
)
if (nrow(features) != 25488L) cli::cli_abort("State and niche joins did not preserve all spots.")
features <- dplyr::filter(features, .data$passes_core_qc)
if (nrow(features) != 23991L) cli::cli_abort("Approved QC did not retain the expected 23,991 spots.")
author_path <- "data_raw/greenwald_2024/author_processed"
malignancy <- readRDS(file.path(author_path, "mal_lev.rds"))
author_metadata <- readr::read_csv(file.path(author_path, "visium_metadata.csv"), show_col_types = FALSE, progress = FALSE)
sample_map <- c(GSM7596587 = "MGH258", GSM7596588 = "ZH881inf", GSM7596589 = "ZH881T1", GSM7596590 = "ZH916bulk", GSM7596591 = "ZH916inf", GSM7596592 = "ZH916T1", GSM7596593 = "ZH1007inf", GSM7596594 = "ZH1007nec", GSM7596595 = "ZH1019inf", GSM7596596 = "ZH1019T1", GSM7596597 = "ZH8811Abulk", GSM7596598 = "ZH8811Bbulk", GSM7596599 = "ZH8812bulk")
cna <- dplyr::bind_rows(lapply(names(sample_map), function(sample_id) {
  author_name <- sample_map[[sample_id]]
  values <- malignancy[[author_name]]
  if (is.null(values) || is.null(names(values))) cli::cli_abort("Author CNA malignancy values are missing identifiers for {author_name}.")
  bins <- dplyr::filter(author_metadata, .data$sample == author_name)
  tibble::tibble(sample_id = sample_id, feature_id = names(values), cna_malignancy_score = as.numeric(values)) |>
    dplyr::left_join(dplyr::select(bins, feature_id = spot_id, source_cna_bin = cna_bin), by = "feature_id")
}))
if (anyDuplicated(cna[c("sample_id", "feature_id")]) || anyNA(cna$source_cna_bin)) cli::cli_abort("Author CNA metadata are incomplete or duplicated.")
canonical <- dplyr::inner_join(features, cna, by = c("sample_id", "feature_id")) |>
  dplyr::select(-passes_core_qc)
if (nrow(canonical) != 22944L) cli::cli_abort("Expected 22,944 QC-passing spots with author CNA scores.")
canonical <- validate_canonical_metadata(canonical)
if (anyNA(canonical) || any(!is.finite(canonical$cna_malignancy_score)) || any(canonical$cna_malignancy_score < 0 | canonical$cna_malignancy_score > 1)) cli::cli_abort("Canonical features contain invalid or missing values.")
dir.create("data_processed/combined", recursive = TRUE, showWarnings = FALSE)
path <- "data_processed/combined/canonical_features.tsv.gz"
readr::write_tsv(canonical, path, na = "")
validated <- read_canonical_features(path)
if (nrow(validated) != nrow(canonical)) cli::cli_abort("Canonical readback changed the row count.")
audit <- tibble::tibble(
  qc_passing_spots = nrow(features),
  cna_matched_spots = nrow(canonical),
  excluded_without_author_cna = nrow(features) - nrow(canonical),
  patients = dplyr::n_distinct(canonical$patient_id),
  sections = dplyr::n_distinct(canonical$sample_id),
  status = "validated",
  output_file = path,
  output_sha256 = sha256_file(path)
)
readr::write_tsv(audit, "logs/greenwald_feature_assembly_audit.tsv")
print(audit)
