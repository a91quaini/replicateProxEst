#' Publication Monte Carlo configuration
#'
#' Returns the complete simulation configuration used by the supplementary
#' material. Arguments are exposed so that a small smoke run can use the same
#' code path as the publication run.
#'
#' @param mc Number of Monte Carlo replications.
#' @param seed Base random-number seed.
#' @param n_main Sample sizes used in the six-panel comparisons.
#' @param n_growth Sample sizes used in the normalized-error figure.
#' @param threshold_exponents Exponents alpha in nu_n = n^(-alpha).
#' @param gamma Adaptive-Lasso exponents in lambda_n = n^(-gamma).
#' @return A validated configuration list.
#' @export
publication_config <- function(
    mc = 5000L,
    seed = 17L,
    n_main = c(100L, 200L),
    n_growth = seq.int(100L, 1000L, by = 25L),
    threshold_exponents = seq(0.10, 0.49, length.out = 50L),
    gamma = seq(0.51, 0.99, length.out = 50L)) {
  config <- list(
    mc = as.integer(mc),
    seed = as.integer(seed),
    p = 8L,
    beta0 = c(3, 1.5, 0, 0, 2, 0, 0, 0),
    error_variance = 2,
    n_main = as.integer(n_main),
    n_growth = as.integer(n_growth),
    fixed_threshold_exponent = 3 / 8,
    threshold_exponents = as.numeric(threshold_exponents),
    gamma = as.numeric(gamma),
    support_tolerance = 1e-8,
    eigen_tolerance = sqrt(.Machine$double.eps),
    solver_tolerance = 1e-10,
    solver_max_iterations = 10000L
  )
  validate_config(config)
  config
}

validate_config <- function(config) {
  stopifnot(
    config$mc >= 1L,
    config$p == length(config$beta0),
    config$error_variance > 0,
    all(config$n_main > config$p),
    all(config$n_growth > config$p),
    config$fixed_threshold_exponent > 0,
    config$fixed_threshold_exponent < 1 / 2,
    all(config$threshold_exponents > 0),
    all(config$threshold_exponents < 1 / 2),
    all(config$gamma > 1 / 2),
    all(config$gamma < 1)
  )
  invisible(TRUE)
}

scenario_seed <- function(config, design, n) {
  design_id <- match(design, c("regular", "singular", "near-singular"))
  if (is.na(design_id)) stop("Unknown design: ", design, call. = FALSE)
  as.integer(config$seed + design_id * 100000L + as.integer(n))
}

