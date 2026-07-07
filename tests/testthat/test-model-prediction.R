testthat::test_that("binary probabilities form a valid two-class distribution", {
  p <- stats::plogis(c(-20, -1, 0, 1, 20))
  probability_matrix <- cbind(non_mes = 1 - p, mes = p)
  testthat::expect_equal(rowSums(probability_matrix), rep(1, length(p)), tolerance = 1e-12)
  testthat::expect_true(all(probability_matrix >= 0 & probability_matrix <= 1))
})

testthat::test_that("formula interactions resolve to raw columns", {
  testthat::expect_setequal(raw_formula_variables(c("a:b", "c")), c("a", "b", "c"))
})

testthat::test_that("constant adjustment terms are omitted", {
  data <- tibble::tibble(dataset_id = "greenwald_2024", platform = "Visium", score = c(0.1, 0.2, 0.3))
  terms <- estimable_terms(data, c("dataset_id", "platform", "score", "score:platform"))
  testthat::expect_identical(terms, "score")
})

testthat::test_that("binary metrics reject invalid probabilities", {
  testthat::expect_error(binary_metrics(c(0, 1), c(0.2)), "same positive length")
  testthat::expect_error(binary_metrics(c(0, 1), c(0.2, 1.2)), "lie in")
})
