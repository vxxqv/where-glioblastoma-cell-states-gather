invisible(lapply(c("R/utilities.R", "R/io.R", "R/sonpatki_adapter.R"), source))
data_dir <- "data_raw/sonpatki_2026/visium"
output_dir <- "data_processed/sonpatki_2026/matrix_sections"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source_metadata <- utils::read.delim(file.path(data_dir, "meta.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
names(source_metadata)[[1]] <- "feature_id"
runs <- rle(source_metadata$orig.ident)
ends <- cumsum(runs$lengths)
starts <- c(1L, head(ends, -1L) + 1L)
patients <- source_metadata$sample[starts]
diagnoses <- source_metadata$Diagnosis[starts]
idh1 <- source_metadata$IDH1[starts]
section_file <- gsub("[^A-Za-z0-9]+", "_", runs$values)
ranges <- data.frame(
  range_index = seq_along(starts),
  section_id = runs$values,
  section_file = section_file,
  global_start = starts,
  global_end = ends,
  columns = runs$lengths,
  keep = as.integer(diagnoses == "Glioblastoma multiforme" & idh1 == "WT"),
  patient_id = patients,
  diagnosis = diagnoses,
  idh1 = idh1,
  stringsAsFactors = FALSE
)
range_path <- file.path(output_dir, "section_ranges.tsv")
utils::write.table(ranges, range_path, sep = "\t", row.names = FALSE, quote = FALSE)
counts_path <- file.path(output_dir, "section_nonzero.tsv")
matrix_path <- file.path(data_dir, "matrix.mtx.gz")
splitter_path <- "scripts/split_sonpatki_matrix.pl"
perl_candidates <- c(Sys.which("perl"), "C:/Program Files/Git/usr/bin/perl.exe")
perl_path <- perl_candidates[file.exists(perl_candidates)][[1]]
bash_candidates <- c(Sys.which("bash"), "C:/Program Files/Git/bin/bash.exe")
bash_path <- bash_candidates[file.exists(bash_candidates)][[1]]
if (!length(perl_path) || !nzchar(perl_path) || !length(bash_path) || !nzchar(bash_path)) cli::cli_abort("Git Bash and Perl are required for the memory-safe split.")
command <- paste(
  "set -o pipefail; gzip -dc", shQuote(matrix_path), "|",
  shQuote(perl_path), shQuote(splitter_path), "-", shQuote(range_path), shQuote(output_dir), shQuote(counts_path)
)
status <- system2(bash_path, c("-lc", shQuote(command)))
if (status != 0L || !file.exists(counts_path)) cli::cli_abort("The Sonpatki matrix split did not complete.")
counts <- readr::read_tsv(counts_path, show_col_types = FALSE)
selected_ranges <- dplyr::filter(ranges, .data$keep == 1L)
if (!identical(counts$section_file, selected_ranges$section_file)) cli::cli_abort("Split output sections disagree with the source manifest.")
copy_binary <- function(source, destination, append = FALSE) {
  input <- file(source, "rb")
  on.exit(close(input))
  output <- file(destination, if (append) "ab" else "wb")
  on.exit(close(output), add = TRUE)
  repeat {
    block <- readBin(input, "raw", n = 1024L * 1024L)
    if (!length(block)) break
    writeBin(block, output)
  }
}
barcodes <- readLines(gzfile(file.path(data_dir, "barcodes.tsv.gz")))
coordinates <- readr::read_tsv(
  file.path(data_dir, "Visium.coords.tsv.gz"),
  col_names = c("feature_id", "x_coord", "y_coord"),
  col_types = readr::cols(feature_id = readr::col_character(), x_coord = readr::col_double(), y_coord = readr::col_double()),
  progress = FALSE
)
for (index in seq_len(nrow(selected_ranges))) {
  section <- selected_ranges[index, , drop = FALSE]
  count_row <- counts[index, , drop = FALSE]
  body_path <- file.path(output_dir, paste0(section$section_file, ".body.gz"))
  matrix_output <- file.path(output_dir, paste0(section$section_file, "_matrix.mtx.gz"))
  header_path <- tempfile(fileext = ".gz")
  header_connection <- gzfile(header_path, "wt")
  writeLines(c("%%MatrixMarket matrix coordinate real general", paste(27573L, section$columns, count_row$nonzero)), header_connection)
  close(header_connection)
  copy_binary(header_path, matrix_output)
  copy_binary(body_path, matrix_output, append = TRUE)
  unlink(c(header_path, body_path))
  selected <- seq.int(section$global_start, section$global_end)
  metadata_output <- source_metadata[selected, , drop = FALSE]
  coordinates_output <- coordinates[selected, , drop = FALSE]
  if (!identical(metadata_output$feature_id, barcodes[selected]) || !identical(coordinates_output$feature_id, barcodes[selected])) cli::cli_abort("Section rows disagree for {section$section_id}.")
  readr::write_tsv(metadata_output, file.path(output_dir, paste0(section$section_file, "_metadata.tsv.gz")))
  readr::write_tsv(coordinates_output, file.path(output_dir, paste0(section$section_file, "_coordinates.tsv.gz")), col_names = FALSE)
  barcode_connection <- gzfile(file.path(output_dir, paste0(section$section_file, "_barcodes.tsv.gz")), "wt")
  writeLines(barcodes[selected], barcode_connection)
  close(barcode_connection)
}
manifest <- dplyr::left_join(selected_ranges, counts, by = c("range_index", "section_file", "columns")) |>
  dplyr::mutate(
    matrix_path = file.path(output_dir, paste0(.data$section_file, "_matrix.mtx.gz")),
    metadata_path = file.path(output_dir, paste0(.data$section_file, "_metadata.tsv.gz")),
    coordinates_path = file.path(output_dir, paste0(.data$section_file, "_coordinates.tsv.gz")),
    barcodes_path = file.path(output_dir, paste0(.data$section_file, "_barcodes.tsv.gz"))
  )
readr::write_tsv(manifest, file.path(output_dir, "section_manifest.tsv"))
if (sum(manifest$columns) != sum(ranges$columns[ranges$keep == 1L])) cli::cli_abort("The split did not retain every eligible Sonpatki spot.")
print(dplyr::select(manifest, patient_id, section_id, columns, nonzero), n = Inf)
