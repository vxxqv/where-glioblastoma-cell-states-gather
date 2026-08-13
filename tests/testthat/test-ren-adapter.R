testthat::test_that("Ren adapter retains only IDH-wild-type GBM", {
  path <- withr::local_tempfile(fileext = ".RDS")
  counts <- Matrix::Matrix(matrix(seq_len(15), nrow = 3), sparse = TRUE)
  rownames(counts) <- c("EGFR", "VIM", "OLIG2")
  colnames(counts) <- paste0("spot", seq_len(5))
  metadata <- data.frame(
    nCount_Spatial = c(10, 20, 30, 40, 50),
    nFeature_Spatial = c(3, 3, 3, 3, 3),
    percent.mito = c(1, 2, 3, 4, 5),
    imagerow = c(1, 2, 3, 4, 5),
    imagecol = c(5, 4, 3, 2, 1),
    group = c("GBM_1", "GBM_2", "GBM_2", "GBM_3", "DMG_1"),
    IDH1 = c("mutant", "wild", "wild", "wild", "wild"),
    module_id_Banksy = c(1, 2, 2, 3, 4),
    RG_like = 0, Neuron = 0, AC = 0, AC_like = 0, OPC = 0, OPC_like = 0,
    OC_like = 0, MG_MP = 0, Pericyte_Endothelial = 0, B_cell = 0,
    row.names = colnames(counts)
  )
  assay <- structure(list(), counts = counts)
  object <- structure(list(), assays = list(SCT = assay), meta.data = metadata)
  saveRDS(object, path)
  result <- read_ren_spatial(path)
  testthat::expect_equal(dim(result$counts), c(3, 3))
  testthat::expect_identical(result$metadata$patient_id, c("GBM_2", "GBM_2", "GBM_3"))
  testthat::expect_equal(result$metadata$x_coord, c(4, 3, 2))
  testthat::expect_equal(audit_ren_spatial(result)$patients, 2)
})
