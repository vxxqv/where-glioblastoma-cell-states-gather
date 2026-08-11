invisible(lapply(c("R/utilities.R", "R/io.R", "R/pipeline.R"), source))
args <- commandArgs(trailingOnly = TRUE)
manifest <- read_data_manifest()
summary <- validate_data_manifest(manifest, require_local = FALSE)

audit <- dplyr::transmute(
  manifest,
  dataset_id = .data$dataset_id,
  source_accession = .data$source_accession,
  source_url = .data$source_url,
  declared_status = .data$status,
  local_ready = .data$status == "ready",
  remote_status = "not_checked_local_only"
)

if ("--network" %in% args) {
  require_namespaces("curl", "Network source checks require curl.")
  audit$remote_status <- vapply(audit$source_url, function(url) {
    tryCatch({
      response <- curl::curl_fetch_memory(url, handle = curl::new_handle(nobody = TRUE, followlocation = TRUE, timeout = 20))
      paste0("http_", response$status_code)
    }, error = function(e) paste0("manual_review: ", conditionMessage(e)))
  }, character(1))
}

dir.create("logs", showWarnings = FALSE)
readr::write_tsv(audit, "logs/source_audit.tsv")
print(summary)
message("Wrote logs/source_audit.tsv. No files were downloaded.")
