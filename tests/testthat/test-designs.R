test_that("population designs and targets match the manuscript", {
  designs <- build_designs()
  beta0 <- c(3, 1.5, 0, 0, 2, 0, 0, 0)

  expect_equal(qr(designs$Qr)$rank, 8L)
  expect_equal(qr(designs$Q0)$rank, 7L)
  expect_equal(diag(designs$Qr), rep(1, 8))
  expect_equal(diag(designs$Q0), rep(1, 8), tolerance = 1e-12)

  target <- replicateProxEst:::ridgeless_target("singular", beta0, designs)
  expect_equal(
    target,
    c(3, 1.892820323, 0.392820323, 0, 1.319615242, 0, 0, 0),
    tolerance = 1e-8
  )
})

test_that("near-singular covariance has the stated interpolation", {
  designs <- build_designs()
  n <- 100L
  expected <- (1 - n^(-1 / 2)) * designs$Q0 + n^(-1 / 2) * designs$Qr
  actual <- replicateProxEst:::design_covariance("near-singular", n, designs)
  expect_equal(actual, expected)
  expect_true(min(eigen(actual, symmetric = TRUE, only.values = TRUE)$values) > 0)
})
