write_gzip_lines <- function(lines, path) {
  connection <- gzfile(path, "wt")
  on.exit(close(connection))
  writeLines(lines, connection)
}

testthat::test_that("Sonpatki adapter preserves aligned GBM spots", {
  directory <- withr::local_tempdir()
  matrix_path <- file.path(directory, "matrix.mtx")
  counts <- Matrix::Matrix(matrix(c(3, 0, 1, 4, 1, 2, 0, 0, 0, 3, 2, 1), nrow = 3), sparse = TRUE)
  Matrix::writeMM(counts, matrix_path)
  matrix_connection <- file(matrix_path, "rb")
  gzip_connection <- gzfile(file.path(directory, "matrix.mtx.gz"), "wb")
  writeBin(readBin(matrix_connection, "raw", n = file.info(matrix_path)$size), gzip_connection)
  close(matrix_connection)
  close(gzip_connection)
  write_gzip_lines(c("MT-CO1", "EGFR", "VIM"), file.path(directory, "features.tsv.gz"))
  write_gzip_lines(c("a", "b", "c", "d"), file.path(directory, "barcodes.tsv.gz"))
  write_gzip_lines(c("a\t1\t2", "b\t2\t3", "c\t3\t4", "d\t4\t5"), file.path(directory, "Visium.coords.tsv.gz"))
  header <- paste(c("", "orig.ident", "sample", "source", "Diagnosis", "IDH1", "nCount_Spatial", "nFeature_Spatial", "inferCNV", "greenwald_metaprograms", "metaprogram", "AF", "AF_CNV"), collapse = "\t")
  rows <- c(
    "a\tS1A\tS1\tFFPE\tGlioblastoma multiforme\tWT\t4\t2\t3.1\tMES (malig.)\tCT\tCT\tCT",
    "b\tS1A\tS1\tFFPE\tGlioblastoma multiforme\tWT\t7\t3\t2.8\tAC (malig.)\tCT\tCT\tCT",
    "c\tS2A\tS2\tFFPE\tAstrocytoma, IDH-mutant, grade 4\tmutant\t3\t2\t1.2\tOligo\tLE\tLE\tLE",
    "d\tS3A\tS3\tFrozen\tGlioblastoma multiforme\tWT\t5\t3\t2.3\tMac\timmune\tPNZ\tIT"
  )
  writeLines(c(header, rows), file.path(directory, "meta.tsv"))
  object <- read_sonpatki_visium(directory)
  testthat::expect_equal(dim(object$counts), c(3, 3))
  testthat::expect_identical(object$metadata$feature_id, c("a", "b", "d"))
  testthat::expect_identical(object$metadata$patient_id, c("S1", "S1", "S3"))
  testthat::expect_equal(object$metadata$x_coord, c(1, 2, 4))
  testthat::expect_true(all(is.finite(object$metadata$percent_mt)))
  testthat::expect_equal(audit_sonpatki_visium(object)$patients, 2)
})
