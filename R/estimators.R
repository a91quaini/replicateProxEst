metric_completion <- function(matrix, inverse) {
  p <- nrow(matrix)
  symmetrize(matrix + diag(p) - matrix %*% inverse)
}

#' Ridgeless estimator and completed design metric
#'
#' @param Q Sample design matrix X'X/n.
#' @param delta Sample cross moment X'Y/n.
#' @param tolerance Relative eigenvalue tolerance used for the pseudoinverse.
#' @return A list containing the estimator, completed metric, pseudoinverse,
#'   and estimated rank.
#' @export
ridgeless_estimator <- function(Q, delta,
                                tolerance = sqrt(.Machine$double.eps)) {
  inverse <- symmetric_pinv(Q, tolerance)
  list(
    beta = drop(inverse %*% delta),
    metric = metric_completion(Q, inverse),
    inverse = inverse,
    rank = qr(Q, tol = tolerance)$rank
  )
}

#' Modified Ridgeless estimator based on spectral hard thresholding
#'
#' @param Q Sample design matrix X'X/n.
#' @param delta Sample cross moment X'Y/n.
#' @param threshold Eigenvalue threshold nu_n.
#' @param tolerance Numerical tolerance.
#' @return A list containing the estimator, thresholded design, completed
#'   metric, pseudoinverse, retained eigenvalues, and estimated rank.
#' @export
modified_ridgeless_estimator <- function(
    Q, delta, threshold,
    tolerance = sqrt(.Machine$double.eps)) {
  decomposition <- symmetric_eigen(Q)
  keep <- decomposition$values > threshold
  values <- decomposition$values * keep
  checked <- symmetrize(
    decomposition$vectors %*% diag(values, nrow = length(values)) %*%
      t(decomposition$vectors)
  )
  inverse <- if (any(keep)) {
    vectors <- decomposition$vectors[, keep, drop = FALSE]
    symmetrize(vectors %*% (t(vectors) / decomposition$values[keep]))
  } else {
    matrix(0, nrow(Q), ncol(Q))
  }
  list(
    beta = drop(inverse %*% delta),
    checked_Q = checked,
    metric = metric_completion(checked, inverse),
    inverse = inverse,
    eigenvalues = decomposition$values,
    keep = keep,
    rank = sum(keep)
  )
}

soft_threshold <- function(x, threshold) {
  sign(x) * pmax(abs(x) - threshold, 0)
}

adaptive_weights <- function(theta, tolerance) {
  weights <- rep(Inf, length(theta))
  nonzero <- abs(theta) > tolerance
  weights[nonzero] <- 1 / abs(theta[nonzero])
  weights
}

weighted_l1_prox <- function(theta, metric, lambda, weights,
                             initial = theta, tolerance = 1e-10,
                             max_iterations = 10000L) {
  p <- length(theta)
  beta <- as.numeric(initial)
  fixed_zero <- !is.finite(weights)
  beta[fixed_zero] <- 0
  residual <- beta - theta

  for (iteration in seq_len(max_iterations)) {
    largest_change <- 0
    for (j in seq_len(p)) {
      old <- beta[j]
      if (fixed_zero[j]) {
        updated <- 0
      } else {
        cross_term <- sum(metric[j, ] * residual) -
          metric[j, j] * residual[j]
        center <- theta[j] - cross_term / metric[j, j]
        updated <- soft_threshold(
          center, lambda * weights[j] / metric[j, j]
        )
      }
      beta[j] <- updated
      residual[j] <- updated - theta[j]
      largest_change <- max(largest_change, abs(updated - old))
    }
    if (largest_change <= tolerance * (1 + max(abs(beta)))) {
      return(beta)
    }
  }
  stop("Weighted L1 coordinate descent did not converge.", call. = FALSE)
}

#' Adaptive-Lasso proximal estimator
#'
#' Computes the estimator exactly as defined in the article, centered at the
#' supplied benchmark under the supplied positive-definite metric.
#'
#' @param theta Benchmark estimator.
#' @param metric Positive-definite proximal metric.
#' @param lambda Positive penalty parameter.
#' @param weight_tolerance Values of the benchmark below this tolerance are
#'   assigned infinite adaptive weight.
#' @param initial Optional warm start.
#' @param solver_tolerance Coordinate-descent convergence tolerance.
#' @param max_iterations Maximum coordinate-descent sweeps.
#' @return The adaptive proximal estimator.
#' @export
adaptive_prox <- function(
    theta, metric, lambda, weight_tolerance = 1e-12,
    initial = theta, solver_tolerance = 1e-10,
    max_iterations = 10000L) {
  weights <- adaptive_weights(theta, weight_tolerance)
  weighted_l1_prox(
    theta = theta,
    metric = metric,
    lambda = lambda,
    weights = weights,
    initial = initial,
    tolerance = solver_tolerance,
    max_iterations = max_iterations
  )
}

adaptive_prox_path <- function(theta, metric, lambda, config) {
  weights <- adaptive_weights(theta, config$support_tolerance)
  weighted_l1_path_cpp(
    theta = theta,
    metric = metric,
    lambda = lambda,
    weights = weights,
    tolerance = config$solver_tolerance,
    max_iterations = config$solver_max_iterations
  )
}
