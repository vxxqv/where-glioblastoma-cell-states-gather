testthat::test_that("signature overlap is removed and coverage is explicit", {
  outcome <- list(MES = c("A", "B", "C"))
  predictors <- list(hypoxia = c("B", "D", "E"), myeloid = c("F", "G"))
  result <- audit_signature_overlap(outcome, predictors, maximum_fraction_removed = 0.5)
  testthat::expect_false("B" %in% result$signatures$hypoxia)
  coverage <- signature_coverage(result$signatures, c("D", "F"))
  testthat::expect_named(coverage, c("signature", "total_genes", "present_genes", "coverage"))
  testthat::expect_true(all(coverage$coverage >= 0 & coverage$coverage <= 1))
})

testthat::test_that("excessive outcome-predictor overlap stops", {
  testthat::expect_error(
    audit_signature_overlap(list(MES = c("A", "B")), list(axis = c("A", "B", "C")), maximum_fraction_removed = 0.5),
    "exceeds limit"
  )
})
