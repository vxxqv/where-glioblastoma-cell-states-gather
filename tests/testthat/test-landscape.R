testthat::test_that("landscape reference weights patients equally", {
  reference <- tibble::tibble(patient_id = c(rep("p1", 10), rep("p2", 4)), feature_key = sprintf("f%02d", 1:14), value = 1:14)
  selected <- balanced_landscape_reference(reference, per_patient = 3L)
  testthat::expect_identical(as.integer(table(selected$patient_id)), c(3L, 3L))
  testthat::expect_equal(dplyr::n_distinct(selected$feature_key), 6L)
})
