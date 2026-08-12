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

testthat::test_that("frozen niche signatures match the six-axis model", {
  root <- if (dir.exists("metadata")) "." else file.path("..", "..")
  signatures <- load_niche_signatures(file.path(root, "metadata/signatures/msigdb_hallmark.tsv"), file.path(root, "metadata/signatures/niche_curated.tsv"))
  testthat::expect_named(signatures, c("hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score"))
  testthat::expect_length(signatures$hypoxia_score, 200)
  testthat::expect_length(signatures$glycolysis_score, 200)
  outcome <- read_state_signatures(file.path(root, "metadata/signatures/neftel2019_table_s2.tsv"))
  audit <- audit_signature_overlap(outcome, signatures)
  testthat::expect_true(all(audit$audit$fraction_removed <= 0.35))
  testthat::expect_false(any(unlist(audit$signatures, use.names = FALSE) %in% unique(unlist(outcome, use.names = FALSE))))
})
