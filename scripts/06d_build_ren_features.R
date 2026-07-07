invisible(lapply(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)), source))
x <- readr::read_tsv("data_processed/ren_2023/ren_state_niche_qc.tsv.gz", show_col_types = FALSE, progress = FALSE)
axes <- read_yaml_config("config/model.yml")$models$M2
assert_columns(x, c("passes_core_qc", "feature_key", "state_confidence", "mixed_state", "state_entropy", "npc_probability", "opc_probability", "ac_probability", "mes_probability", "mes_dominant", axes), "Ren scored features")
x <- dplyr::filter(x, .data$passes_core_qc)
if (nrow(x) != 6158L || dplyr::n_distinct(x$patient_id) != 3L) cli::cli_abort("Approved Ren QC must retain 6,158 spots from three patients.")
features <- dplyr::select(
  x,
  dataset_id, patient_id, sample_id, platform, feature_id, x_coord, y_coord,
  npc_probability, opc_probability, ac_probability, mes_probability,
  mes_dominant, state_confidence, mixed_state, state_entropy,
  dplyr::all_of(axes), feature_key
)
if (anyNA(features) || anyDuplicated(features$feature_key)) cli::cli_abort("Ren replication features are incomplete or duplicated.")
probabilities <- as.matrix(features[c("npc_probability", "opc_probability", "ac_probability", "mes_probability")])
if (any(abs(rowSums(probabilities) - 1) > 1e-6)) cli::cli_abort("Ren state probabilities do not sum to one.")
path <- "data_processed/ren_2023/canonical_replication_features.tsv.gz"
readr::write_tsv(features, path)
audit <- tibble::tibble(
  spots = nrow(features),
  patients = dplyr::n_distinct(features$patient_id),
  sections = dplyr::n_distinct(features$sample_id),
  cna_covariate = "unavailable",
  status = "validated",
  output_file = path,
  output_sha256 = sha256_file(path)
)
readr::write_tsv(audit, "logs/ren_feature_assembly_audit.tsv")
print(audit)
