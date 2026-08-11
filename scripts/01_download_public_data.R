invisible(lapply(c("R/utilities.R", "R/io.R"), source))
manifest <- read_data_manifest()
pending <- dplyr::filter(manifest, .data$status %in% c("manual_download_required", "access_review_required")) |>
  dplyr::select(.data$dataset_id, .data$source_accession, .data$source_url, .data$local_raw_path, .data$license_or_access_note, .data$notes)
dir.create("logs", showWarnings = FALSE)
readr::write_tsv(pending, "logs/manual_download_instructions.tsv")
print(pending, n = Inf)
message("Downloads are intentionally manual to preserve access terms and provenance.")
message("After download, record exact filename, SHA-256, retrieval date, and status='ready' in metadata/data_manifest.tsv.")
