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
