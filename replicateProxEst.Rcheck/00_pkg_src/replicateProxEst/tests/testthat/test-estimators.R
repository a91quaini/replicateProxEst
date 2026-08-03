test_that("Ridgeless and completed metric satisfy their defining identities", {
  Q <- diag(c(2, 1, 0))
  delta <- c(4, 1, 0)
  estimate <- ridgeless_estimator(Q, delta)

  expect_equal(estimate$beta, c(2, 1, 0), tolerance = 1e-12)
  expect_equal(estimate$metric, diag(c(2, 1, 1)), tolerance = 1e-12)
  expect_true(min(eigen(estimate$metric, symmetric = TRUE)$values) > 0)
})

test_that("modified Ridgeless discards eigenvalues below nu", {
  Q <- diag(c(2, 0.01))
  delta <- c(1, 1)
  estimate <- modified_ridgeless_estimator(Q, delta, threshold = 0.1)

  expect_equal(estimate$rank, 1L)
  expect_equal(estimate$beta, c(0.5, 0), tolerance = 1e-12)
  expect_equal(estimate$metric, diag(c(2, 1)), tolerance = 1e-12)
  # This confirms why the proximal criterion must be centered at beta_MRL:
  # W beta_MRL is the retained projection of delta, not delta itself.
  expect_false(isTRUE(all.equal(
    drop(estimate$metric %*% estimate$beta), delta
  )))
})

test_that("adaptive proximal solver gives exact orthogonal soft thresholding", {
  theta <- c(2, -0.5, 0)
  estimate <- adaptive_prox(
    theta = theta,
    metric = diag(3),
    lambda = 0.4,
    weight_tolerance = 1e-12
  )
  expect_equal(estimate, c(1.8, 0, 0), tolerance = 1e-10)
})

test_that("general-metric adaptive solution satisfies KKT conditions", {
  theta <- c(1.5, -0.7, 0.2)
  W <- matrix(c(2, 0.4, 0.1, 0.4, 1.5, 0.2, 0.1, 0.2, 1), 3, 3)
  lambda <- 0.15
  estimate <- adaptive_prox(theta, W, lambda)
  weights <- 1 / abs(theta)
  gradient <- drop(W %*% (estimate - theta))
  active <- abs(estimate) > 1e-8

  expect_equal(
    gradient[active] + lambda * weights[active] * sign(estimate[active]),
    rep(0, sum(active)), tolerance = 1e-7
  )
  expect_true(all(abs(gradient[!active]) <= lambda * weights[!active] + 1e-7))
})

test_that("compiled warm-start path agrees with standalone proximal solves", {
  config <- publication_config(mc = 1L, gamma = c(0.6, 0.7, 0.8))
  theta <- c(1.5, -0.7, 0.2)
  W <- matrix(c(2, 0.4, 0.1, 0.4, 1.5, 0.2, 0.1, 0.2, 1), 3, 3)
  lambda <- 100^(-config$gamma)
  path <- replicateProxEst:::adaptive_prox_path(theta, W, lambda, config)
  separate <- vapply(
    lambda,
    function(value) adaptive_prox(theta, W, value),
    numeric(length(theta))
  )
  expect_equal(path, separate, tolerance = 1e-8)
})
