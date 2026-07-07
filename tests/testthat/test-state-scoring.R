testthat::test_that("state probabilities are finite, normalized, and row-order invariant", {
  scores <- tibble::tibble(NPC = c(1, 2, 3), OPC = c(2, 1, 0), AC = c(0, 2, 1), MES = c(3, 0, 2))
  a <- state_scores_to_probabilities(scores)
  order <- c(3, 1, 2)
  b <- state_scores_to_probabilities(scores[order, ])[order(order), ]
  pcols <- c("npc_probability", "opc_probability", "ac_probability", "mes_probability")
  testthat::expect_equal(a[pcols], b[pcols])
  testthat::expect_true(all(is.finite(as.matrix(a[pcols]))))
  testthat::expect_equal(rowSums(a[pcols]), rep(1, nrow(a)), tolerance = 1e-12)
  testthat::expect_true(all(state_entropy(a[pcols]) >= 0 & state_entropy(a[pcols]) <= 1))
  testthat::expect_error(state_scores_to_probabilities(scores, margin = -0.1), "margin")
})

testthat::test_that("authoritative Neftel signatures have the expected modules and sizes", {
  path <- if (file.exists("metadata/signatures/neftel2019_table_s2.tsv")) "metadata/signatures/neftel2019_table_s2.tsv" else file.path("..", "..", "metadata", "signatures", "neftel2019_table_s2.tsv")
  signatures <- read_state_signatures(path)
  testthat::expect_equal(sort(names(signatures)), sort(c("AC", "OPC", "NPC1", "NPC2", "MES1", "MES2")))
  testthat::expect_equal(lengths(signatures)[c("AC", "OPC", "NPC1", "NPC2", "MES1", "MES2")], c(AC = 39L, OPC = 50L, NPC1 = 50L, NPC2 = 50L, MES1 = 50L, MES2 = 50L))
})

testthat::test_that("UCell matrix scoring is finite and preserves feature order", {
  testthat::skip_if_not_installed("UCell")
  testthat::skip_if_not_installed("BiocParallel")
  matrix <- Matrix::Matrix(c(9, 2, 0, 0, 1, 8), nrow = 3, sparse = TRUE, dimnames = list(c("A", "B", "C"), c("spot1", "spot2")))
  result <- score_ucell_matrix(matrix, list(test = c("A", "B")), minimum_coverage = 1, max_rank = 3)
  testthat::expect_identical(rownames(result$scores), c("spot1", "spot2"))
  testthat::expect_identical(colnames(result$scores), "test")
  testthat::expect_true(all(is.finite(result$scores)))
  testthat::expect_true(all(result$scores >= 0 & result$scores <= 1))
})
