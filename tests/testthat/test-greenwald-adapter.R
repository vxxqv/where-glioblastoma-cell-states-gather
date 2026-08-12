write_gzip_fixture <- function(path, lines) {
  connection <- gzfile(path, "wt")
  on.exit(close(connection))
  writeLines(lines, connection)
}

testthat::test_that("Greenwald adapter preserves sparse counts and converts coordinates", {
  directory <- withr::local_tempdir()
  prefix <- file.path(directory, "GSM1_fixture")
  counts_path <- paste0(prefix, "_matrix.mtx.gz")
  positions_path <- paste0(prefix, "_tissue_positions_list.csv.gz")
  write_gzip_fixture(counts_path, c(
    "%%MatrixMarket matrix coordinate integer general",
    "%",
    "3 2 4",
    "1 1 2",
    "2 1 1",
    "2 2 3",
    "3 2 4"
  ))
  write_gzip_fixture(paste0(prefix, "_features.tsv.gz"), c(
    "ENSG1\tMT-A\tGene Expression",
    "ENSG2\tGENE2\tGene Expression",
    "ENSG3\tGENE3\tGene Expression"
  ))
  write_gzip_fixture(paste0(prefix, "_barcodes.tsv.gz"), c("b1", "b2"))
  write_gzip_fixture(positions_path, c("b2,1,1,1,40,60", "b1,1,0,0,20,30"))
  write_gzip_fixture(paste0(prefix, "_scalefactors_json.json.gz"), '{"spot_diameter_fullres":110}')
  sample <- tibble::tibble(
    dataset_id = "greenwald_2024",
    patient_id = "p1",
    sample_id = "GSM1",
    platform = "Visium",
    disease_context = "primary IDH-wild-type glioblastoma",
    counts_path = counts_path,
    metadata_path = positions_path,
    source_region_annotation = "bulk",
    mgmt_status = "methylated"
  )
  object <- read_greenwald_visium_sample(sample)
  testthat::expect_s4_class(object$counts, "CsparseMatrix")
  testthat::expect_equal(dim(object$counts), c(3, 2))
  testthat::expect_identical(colnames(object$counts), c("b1", "b2"))
  testthat::expect_equal(object$metadata$x_coord, c(15, 30))
  testthat::expect_equal(object$metadata$y_coord, c(10, 20))
  testthat::expect_equal(object$metadata$total_counts, c(3, 7))
  testthat::expect_equal(object$metadata$detected_features, c(2, 2))
  testthat::expect_equal(object$metadata$percent_mt, c(200 / 3, 0))
  testthat::expect_identical(object$metadata$feature_id, c("b1", "b2"))
})

testthat::test_that("Greenwald duplicate gene symbols are collapsed by sparse summation", {
  counts <- Matrix::Matrix(c(1, 3, 5, 2, 4, 6), nrow = 3, sparse = TRUE, dimnames = list(c("g1", "g2", "g3"), c("b1", "b2")))
  genes <- tibble::tibble(gene_id = c("g1", "g2", "g3"), gene_symbol = c("A", "A", "B"), feature_type = "Gene Expression")
  collapsed <- collapse_greenwald_gene_symbols(counts, genes)
  testthat::expect_s4_class(collapsed, "CsparseMatrix")
  testthat::expect_identical(rownames(collapsed), c("A", "B"))
  testthat::expect_equal(as.matrix(collapsed), matrix(c(4, 5, 6, 6), nrow = 2, dimnames = list(c("A", "B"), c("b1", "b2"))))
})
