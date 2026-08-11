testthat::test_that("recurrence testing rejects duplicate patient contexts", {
  scores <- tibble::tibble(
    patient_id = c("p1", "p1", "p1"),
    disease_context = c("primary", "primary", "recurrent"),
    program_score = c(0.1, 0.2, 0.3)
  )
  testthat::expect_error(paired_recurrence_test(scores), "one value")
})
