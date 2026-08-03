test_that("a small scenario returns complete tidy results", {
  config <- publication_config(
    mc = 3L,
    threshold_exponents = c(0.2, 0.4),
    gamma = c(0.6, 0.8),
    n_growth = 100L
  )
  result <- simulate_scenario(
    "near-singular", 100L, config = config, progress = FALSE
  )

  expect_equal(nrow(result$fixed), 3L * 2L)
  expect_equal(nrow(result$threshold), 2L * 2L)
  expect_equal(nrow(result$adaptive), 2L * 3L)
  expect_equal(nrow(result$selection), 2L * 2L * 2L)
  expect_true(all(is.finite(result$fixed$squared_error)))
  expect_true(all(result$selection$probability >= 0))
  expect_true(all(result$selection$probability <= 1))
})

