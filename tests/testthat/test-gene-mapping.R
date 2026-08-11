testthat::test_that("duplicate genes collapse without densifying sparse counts", {
  counts <- Matrix::Matrix(
    matrix(c(1, 0, 2, 3, 4, 0), nrow = 3, byrow = TRUE),
    sparse = TRUE
  )
  out <- collapse_duplicate_genes(counts, c("A", "B", "A"), method = "sum")
  testthat::expect_s4_class(out, "Matrix")
  testthat::expect_identical(rownames(out), c("A", "B"))
  testthat::expect_equal(as.matrix(out), rbind(A = c(5, 0), B = c(2, 3)))
})
