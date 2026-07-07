read_data_manifest <- function(path = "metadata/data_manifest.tsv") {
  manifest <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  required <- c(
    "dataset_id", "patient_id", "sample_id", "platform", "disease_context",
    "modality", "source_accession", "source_url", "local_raw_path",
    "local_processed_path", "status"
  )
  assert_columns(manifest, required, "data manifest")
  if (anyDuplicated(paste(manifest$dataset_id, manifest$source_accession, manifest$expected_filename))) {
    cli::cli_abort("Data manifest contains duplicated logical source rows.")
  }
  manifest
}

read_sample_manifest <- function(path = "metadata/sample_manifest.tsv") {
  x <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  assert_columns(x, c("dataset_id", "patient_id", "sample_id", "platform"), "sample manifest")
  if (nrow(x) && anyDuplicated(paste(x$dataset_id, x$sample_id, sep = "::"))) {
    cli::cli_abort("sample_id must be unique within dataset_id.")
  }
  x
}

validate_data_manifest <- function(manifest, require_local = FALSE) {
  assert_no_missing(manifest, c("dataset_id", "source_accession", "source_url", "status"), "data manifest")
  allowed <- c("manual_download_required", "access_review_required", "optional_not_downloaded", "ready", "failed_optional")
  if (any(!manifest$status %in% allowed)) {
    cli::cli_abort("Unknown manifest status: {paste(unique(manifest$status[!manifest$status %in% allowed]), collapse=', ')}")
  }
  ready <- manifest$status == "ready"
  if (any(ready)) {
    assert_no_missing(manifest[ready, ], c("local_raw_path", "expected_filename", "sha256"), "ready manifest rows")
    if (any(!grepl("^[0-9a-fA-F]{64}$", manifest$sha256[ready]))) cli::cli_abort("Ready manifest checksums must be 64 hexadecimal characters.")
    paths <- file.path(manifest$local_raw_path[ready], manifest$expected_filename[ready])
    missing <- paths[!file.exists(paths)]
    if (length(missing)) cli::cli_abort("Files marked ready are missing: {paste(missing, collapse=', ')}")
    observed <- vapply(paths, sha256_file, character(1))
    expected <- tolower(manifest$sha256[ready])
    if (any(observed != expected)) cli::cli_abort("Checksum mismatch for one or more ready files.")
  }
  if (require_local && !any(ready)) cli::cli_abort("No source is marked ready. Complete the data manifest first.")
  ready_count <- sum(ready)
  pending_count <- sum(!ready)
  tibble::tibble(rows = nrow(manifest), ready = ready_count, pending = pending_count)
}

load_analysis_object <- function(path) {
  if (!file.exists(path)) cli::cli_abort("Input object not found: {.path {path}}")
  lower <- tolower(path)
  if (grepl("\\.rds$", lower)) return(readRDS(path))
  if (grepl("\\.h5ad$", lower)) {
    require_namespaces("zellkonverter", "Install Bioconductor package zellkonverter.")
    return(zellkonverter::readH5AD(path, use_hdf5 = TRUE))
  }
  if (grepl("\\.parquet$", lower)) return(arrow::read_parquet(path))
  if (grepl("\\.tsv(\\.gz)?$", lower)) return(readr::read_tsv(path, show_col_types = FALSE))
  if (grepl("\\.csv(\\.gz)?$", lower)) return(readr::read_csv(path, show_col_types = FALSE))
  cli::cli_abort("Unsupported object extension for {.path {path}}. Add an explicit audited adapter.")
}

canonical_key <- function(dataset_id, patient_id, sample_id, feature_id) {
  parts <- list(dataset_id, patient_id, sample_id, feature_id)
  if (any(vapply(parts, function(x) any(is.na(x) | grepl("::", x, fixed = TRUE)), logical(1)))) {
    cli::cli_abort("Canonical key fields cannot be missing or contain '::'.")
  }
  paste(dataset_id, patient_id, sample_id, feature_id, sep = "::")
}

validate_canonical_metadata <- function(x) {
  required <- c("dataset_id", "patient_id", "sample_id", "platform", "feature_id", "x_coord", "y_coord")
  assert_no_missing(x, required, "canonical metadata")
  if (any(!is.finite(x$x_coord)) || any(!is.finite(x$y_coord))) cli::cli_abort("Spatial coordinates must be finite.")
  keys <- canonical_key(x$dataset_id, x$patient_id, x$sample_id, x$feature_id)
  if (anyDuplicated(keys)) cli::cli_abort("Canonical feature keys are not unique.")
  x$feature_key <- keys
  x
}

save_checkpoint <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(object, path, compress = "xz")
  sha256_file(path)
}
