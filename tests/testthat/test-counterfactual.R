testthat::test_that("counterfactual shifts are selective and non-mutating", {
  x <- tibble::tibble(a = c(0, 1), b = c(2, 3))
  original <- x
  shifted <- apply_standardized_shifts(x, c(a = -0.5))
  testthat::expect_identical(x, original)
  testthat::expect_equal(shifted$a, x$a - 0.5)
  testthat::expect_identical(shifted$b, x$b)
  testthat::expect_error(apply_standardized_shifts(x, c(missing = 1)), "Unknown")
  testthat::expect_error(apply_standardized_shifts(x, c(1)), "must be named")
})

testthat::test_that("counterfactual scenarios contain only unique comparisons", {
  scenarios <- make_counterfactual_scenarios(c("a", "b", "c", "d"))
  testthat::expect_equal(nrow(scenarios), 33L)
  testthat::expect_equal(sum(scenarios$scenario == "baseline"), 1L)
  testthat::expect_false(any(!is.na(scenarios$axis_b) & (scenarios$shift_a == 0 | scenarios$shift_b == 0)))
})

testthat::test_that("fixed-point update converges on a row-normalized fixture", {
  W <- Matrix::Matrix(matrix(c(0, 1, 1, 0), 2, 2), sparse = TRUE)
  fit <- fixed_point_binary(c(-0.2, 0.2), 0.8, W, damping = 0.5)
  testthat::expect_true(fit$converged)
  testthat::expect_true(fit$locally_stable)
  testthat::expect_true(all(fit$probability > 0 & fit$probability < 1))
  testthat::expect_error(fixed_point_binary(c(0, 0), 0.8, W, tolerance = 0), "tolerance")
  testthat::expect_error(fixed_point_binary(c(0, 0), 0.8, W, max_iterations = 0), "max_iterations")
})

testthat::test_that("counterfactual support replaces the fitted probability cleanly", {
  data <- tibble::tibble(a = c(0, 1))
  W <- Matrix::Diagonal(2)
  result <- NULL
  testthat::expect_warning(
    result <- counterfactual_scenario(
      data,
      c(a = 0.25),
      function(x) x$a,
      0,
      W,
      support_function = function(x) c(TRUE, FALSE)
    ),
    "outside empirical support"
  )
  testthat::expect_equal(sum(names(result) == "probability"), 1)
  testthat::expect_true(is.finite(result$probability[1]))
  testthat::expect_true(is.na(result$probability[2]))
  testthat::expect_identical(result$in_support, c(TRUE, FALSE))
})

testthat::test_that("landscape support masks distant points", {
  train <- tibble::tibble(x = seq(-1, 1, length.out = 30), y = seq(-1, 1, length.out = 30))
  grid <- tibble::tibble(x = c(0, 20), y = c(0, 20))
  result <- mask_grid_support(grid, train, c("x", "y"), k = 3)
  testthat::expect_true(result$in_support[1])
  testthat::expect_false(result$in_support[2])
})
