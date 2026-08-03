symmetrize <- function(x) (x + t(x)) / 2

symmetric_eigen <- function(x) {
  eigen(symmetrize(x), symmetric = TRUE)
}

symmetric_pinv <- function(x, tolerance = sqrt(.Machine$double.eps)) {
  decomposition <- symmetric_eigen(x)
  cutoff <- tolerance * max(1, max(abs(decomposition$values)))
  keep <- decomposition$values > cutoff
  if (!any(keep)) return(matrix(0, nrow(x), ncol(x)))
  vectors <- decomposition$vectors[, keep, drop = FALSE]
  symmetrize(vectors %*% (t(vectors) / decomposition$values[keep]))
}

#' Construct the population designs used in the Monte Carlo study
#'
#' @return A list containing the regular and singular population covariance
#'   matrices.
#' @export
build_designs <- function() {
  p <- 8L
  Qr <- outer(seq_len(p), seq_len(p), function(j, k) 0.5^abs(j - k))

  # The fifth regressor is the variance-normalized sum of regressors 2 and 3.
  retained <- setdiff(seq_len(p), 5L)
  R <- Qr[retained, retained, drop = FALSE]
  theta_tilde <- c(0, 1, 1, 0, 0, 0, 0)
  theta <- theta_tilde / sqrt(drop(t(theta_tilde) %*% R %*% theta_tilde))

  Q0 <- Qr
  Q0[retained, 5L] <- drop(R %*% theta)
  Q0[5L, retained] <- Q0[retained, 5L]
  Q0[5L, 5L] <- 1

  list(Qr = symmetrize(Qr), Q0 = symmetrize(Q0))
}

design_covariance <- function(design, n, designs = build_designs()) {
  switch(
    design,
    regular = designs$Qr,
    singular = designs$Q0,
    `near-singular` = (1 - n^(-1 / 2)) * designs$Q0 +
      n^(-1 / 2) * designs$Qr,
    stop("Unknown design: ", design, call. = FALSE)
  )
}

ridgeless_target <- function(design, beta0, designs = build_designs(),
                             tolerance = sqrt(.Machine$double.eps)) {
  if (identical(design, "regular")) return(beta0)
  Q0_plus <- symmetric_pinv(designs$Q0, tolerance)
  drop(Q0_plus %*% designs$Q0 %*% beta0)
}

rmvnorm_psd <- function(n, covariance,
                        tolerance = sqrt(.Machine$double.eps)) {
  decomposition <- symmetric_eigen(covariance)
  cutoff <- tolerance * max(1, max(abs(decomposition$values)))
  keep <- decomposition$values > cutoff
  if (!any(keep)) return(matrix(0, nrow = n, ncol = nrow(covariance)))
  loadings <- decomposition$vectors[, keep, drop = FALSE] %*%
    diag(sqrt(decomposition$values[keep]), nrow = sum(keep))
  matrix(stats::rnorm(n * sum(keep)), nrow = n) %*% t(loadings)
}

