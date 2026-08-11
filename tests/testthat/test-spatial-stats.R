testthat::test_that("blocked permutations keep interleaved sections in place", {
  x <- letters[1:6]
  section <- c("a", "b", "a", "b", "a", "b")
  out <- permute_within_sections(x, section, seed = 42)
  testthat::expect_setequal(out[c(1, 3, 5)], x[c(1, 3, 5)])
  testthat::expect_setequal(out[c(2, 4, 6)], x[c(2, 4, 6)])
})

testthat::test_that("bivariate Moran input dimensions are checked", {
  W <- Matrix::Diagonal(2)
  testthat::expect_error(bivariate_moran(1:2, 1:3, W), "Invalid")
})
