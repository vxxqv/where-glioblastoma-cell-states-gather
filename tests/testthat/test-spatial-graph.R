testthat::test_that("section graph has reciprocal edges and no cross-section links", {
  meta <- tibble::tibble(
    dataset_id = rep(c("d1", "d2"), each = 3), patient_id = rep(c("p1", "p2"), each = 3),
    sample_id = rep("same_source_name", 6), platform = "test", feature_id = paste0("f", 1:6),
    x_coord = rep(0:2, 2), y_coord = rep(c(0, 1, 0), 2)
  )
  graph <- build_section_graph(meta, k = 1, symmetric = TRUE)
  testthat::expect_invisible(assert_no_cross_section_edges(graph$edges, graph$metadata))
  reciprocal <- paste(graph$edges$to, graph$edges$from) %in% paste(graph$edges$from, graph$edges$to)
  testthat::expect_true(all(reciprocal))
  testthat::expect_equal(as.numeric(Matrix::rowSums(graph$adjacency)), rep(1, 6))
  testthat::expect_error(graph_lag(graph$adjacency, c(rep(1, 5), NA)), "finite")
})
