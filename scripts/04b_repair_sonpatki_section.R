args <- commandArgs(trailingOnly = TRUE)
section_id <- sub("^--section=", "", args[grepl("^--section=", args)])
if (length(section_id) != 1L) stop("Provide exactly one --section value.")
output_dir <- "data_processed/sonpatki_2026/matrix_sections"
ranges <- read.delim(file.path(output_dir, "section_ranges.tsv"), stringsAsFactors = FALSE)
ranges$keep <- as.integer(ranges$section_id == section_id)
if (sum(ranges$keep) != 1L) stop("Requested section was not found.")
repair_dir <- file.path(output_dir, "repair")
dir.create(repair_dir, recursive = TRUE, showWarnings = FALSE)
range_path <- file.path(repair_dir, "ranges.tsv")
counts_path <- file.path(repair_dir, "counts.tsv")
write.table(ranges, range_path, sep = "\t", row.names = FALSE, quote = FALSE)
perl_path <- "C:/Program Files/Git/usr/bin/perl.exe"
bash_path <- "C:/Program Files/Git/bin/bash.exe"
matrix_path <- "data_raw/sonpatki_2026/visium/matrix.mtx.gz"
splitter_path <- "scripts/split_sonpatki_matrix.pl"
command <- paste("set -o pipefail; gzip -dc", shQuote(matrix_path), "|", shQuote(perl_path), shQuote(splitter_path), "-", shQuote(range_path), shQuote(repair_dir), shQuote(counts_path))
status <- system2(bash_path, c("-lc", shQuote(command)))
if (status != 0L) stop("Section repair stream failed.")
count <- read.delim(counts_path, stringsAsFactors = FALSE)
row <- ranges[ranges$keep == 1L, , drop = FALSE]
body_path <- file.path(repair_dir, paste0(row$section_file, ".body.gz"))
destination <- file.path(output_dir, paste0(row$section_file, "_matrix.mtx.gz"))
temporary <- paste0(destination, ".repair")
header_path <- tempfile(fileext = ".gz")
connection <- gzfile(header_path, "wt")
writeLines(c("%%MatrixMarket matrix coordinate real general", paste(27573L, row$columns, count$nonzero)), connection)
close(connection)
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
copy_binary(header_path, temporary)
copy_binary(body_path, temporary, append = TRUE)
file.rename(temporary, destination)
unlink(c(header_path, body_path, range_path, counts_path))
cat("Repaired", section_id, "with", count$nonzero, "entries\n")
