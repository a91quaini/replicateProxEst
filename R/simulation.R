squared_error <- function(estimate, target) {
  sum((estimate - target)^2)
}

quantile_columns <- function(values) {
  if (is.null(dim(values))) values <- matrix(values, ncol = 1L)
  quantiles <- apply(
    values, 2L, stats::quantile,
    probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7
  )
  if (is.null(dim(quantiles))) quantiles <- matrix(quantiles, ncol = 1L)
  t(quantiles)
}

modified_from_decomposition <- function(decomposition, delta, threshold) {
  keep <- decomposition$values > threshold
  p <- length(decomposition$values)
  if (any(keep)) {
    vectors <- decomposition$vectors[, keep, drop = FALSE]
    inverse <- symmetrize(
      vectors %*% (t(vectors) / decomposition$values[keep])
    )
    checked <- symmetrize(
      vectors %*% (t(vectors) * decomposition$values[keep])
    )
  } else {
    inverse <- matrix(0, p, p)
    checked <- matrix(0, p, p)
  }
  list(
    beta = drop(inverse %*% delta),
    metric = metric_completion(checked, inverse),
    rank = sum(keep)
  )
}

simulate_dataset <- function(n, covariance, beta0, error_variance,
                             eigen_tolerance) {
  X <- rmvnorm_psd(n, covariance, eigen_tolerance)
  epsilon <- stats::rnorm(n, mean = 0, sd = sqrt(error_variance))
  Y <- drop(X %*% beta0 + epsilon)
  list(
    Q = crossprod(X) / n,
    delta = drop(crossprod(X, Y) / n)
  )
}

scenario_fixed_table <- function(errors, design, n) {
  mc <- nrow(errors)
  data.frame(
    design = design,
    n = n,
    replication = rep(seq_len(mc), times = 2L),
    estimator = rep(c("RL", "MRL"), each = mc),
    squared_error = c(errors[, 1L], errors[, 2L]),
    stringsAsFactors = FALSE
  )
}

scenario_threshold_table <- function(rl_error, mrl_error, alpha, design, n) {
  rl_quantiles <- quantile_columns(rl_error)
  mrl_quantiles <- quantile_columns(mrl_error)
  rl_quantiles <- rl_quantiles[rep(1L, length(alpha)), , drop = FALSE]
  values <- rbind(rl_quantiles, mrl_quantiles)
  data.frame(
    design = design,
    n = n,
    alpha = rep(alpha, times = 2L),
    estimator = rep(c("RL", "MRL"), each = length(alpha)),
    q25 = values[, 1L],
    median = values[, 2L],
    q75 = values[, 3L],
    stringsAsFactors = FALSE
  )
}

scenario_adaptive_table <- function(adaptive_error, mrl_error, gamma,
                                    design, n) {
  rl_quantiles <- quantile_columns(adaptive_error[, , 1L])
  mrlal_quantiles <- quantile_columns(adaptive_error[, , 2L])
  mrl_quantiles <- quantile_columns(mrl_error)
  mrl_quantiles <- mrl_quantiles[rep(1L, length(gamma)), , drop = FALSE]
  values <- rbind(rl_quantiles, mrlal_quantiles, mrl_quantiles)
  data.frame(
    design = design,
    n = n,
    gamma = rep(gamma, times = 3L),
    estimator = rep(c("RLAL", "MRLAL", "MRL"), each = length(gamma)),
    q25 = values[, 1L],
    median = values[, 2L],
    q75 = values[, 3L],
    stringsAsFactors = FALSE
  )
}

scenario_selection_table <- function(exact, inclusion, gamma, design, n) {
  methods <- c("RLAL", "MRLAL")
  exact_probability <- apply(exact, c(2L, 3L), mean)
  inclusion_probability <- apply(inclusion, c(2L, 3L), mean)
  data.frame(
    design = design,
    n = n,
    gamma = rep(gamma, times = 4L),
    estimator = rep(rep(methods, each = length(gamma)), times = 2L),
    event = rep(c("exact", "inclusion"), each = 2L * length(gamma)),
    probability = c(
      exact_probability[, 1L], exact_probability[, 2L],
      inclusion_probability[, 1L], inclusion_probability[, 2L]
    ),
    stringsAsFactors = FALSE
  )
}

#' Simulate one design and sample-size scenario
#'
#' The same simulated datasets are used for fixed-threshold, threshold-
#' sensitivity, and adaptive-proximal comparisons within a scenario.
#'
#' @param design One of regular, singular, or near-singular.
#' @param n Sample size.
#' @param config Simulation configuration.
#' @param designs Population design matrices from [build_designs()].
#' @param progress Print a scenario-level progress message.
#' @return A list of tidy result tables.
#' @export
simulate_scenario <- function(design, n, config = publication_config(),
                              designs = build_designs(), progress = TRUE) {
  validate_config(config)
  if (progress) {
    message("Simulating ", design, ", n = ", n,
            " (", config$mc, " replications)")
  }

  set.seed(scenario_seed(config, design, n))
  covariance <- design_covariance(design, n, designs)
  target <- ridgeless_target(
    design, config$beta0, designs, config$eigen_tolerance
  )
  active <- abs(target) > config$support_tolerance
  alpha <- config$threshold_exponents
  gamma <- config$gamma
  lambda <- n^(-gamma)

  fixed_error <- matrix(0, nrow = config$mc, ncol = 2L)
  threshold_mrl_error <- matrix(
    0, nrow = config$mc, ncol = length(alpha)
  )
  adaptive_error <- array(
    0, dim = c(config$mc, length(gamma), 2L)
  )
  exact <- array(FALSE, dim = c(config$mc, length(gamma), 2L))
  inclusion <- array(FALSE, dim = c(config$mc, length(gamma), 2L))

  for (replication in seq_len(config$mc)) {
    dataset <- simulate_dataset(
      n, covariance, config$beta0, config$error_variance,
      config$eigen_tolerance
    )
    decomposition <- symmetric_eigen(dataset$Q)
    rl <- ridgeless_estimator(
      dataset$Q, dataset$delta, config$eigen_tolerance
    )
    fixed_mrl <- modified_from_decomposition(
      decomposition, dataset$delta,
      threshold = n^(-config$fixed_threshold_exponent)
    )

    fixed_error[replication, 1L] <- squared_error(rl$beta, target)
    fixed_error[replication, 2L] <- squared_error(fixed_mrl$beta, target)

    for (alpha_index in seq_along(alpha)) {
      sensitivity_mrl <- modified_from_decomposition(
        decomposition, dataset$delta, threshold = n^(-alpha[alpha_index])
      )
      threshold_mrl_error[replication, alpha_index] <-
        squared_error(sensitivity_mrl$beta, target)
    }

    rl_path <- adaptive_prox_path(rl$beta, rl$metric, lambda, config)
    mrl_path <- adaptive_prox_path(
      fixed_mrl$beta, fixed_mrl$metric, lambda, config
    )

    for (gamma_index in seq_along(gamma)) {
      adaptive_error[replication, gamma_index, 1L] <-
        squared_error(rl_path[, gamma_index], target)
      adaptive_error[replication, gamma_index, 2L] <-
        squared_error(mrl_path[, gamma_index], target)

      rl_support <- abs(rl_path[, gamma_index]) > config$support_tolerance
      mrl_support <- abs(mrl_path[, gamma_index]) > config$support_tolerance
      exact[replication, gamma_index, 1L] <- all(rl_support == active)
      exact[replication, gamma_index, 2L] <- all(mrl_support == active)
      inclusion[replication, gamma_index, 1L] <- all(rl_support[active])
      inclusion[replication, gamma_index, 2L] <- all(mrl_support[active])
    }
  }

  list(
    fixed = scenario_fixed_table(fixed_error, design, n),
    threshold = scenario_threshold_table(
      fixed_error[, 1L], threshold_mrl_error, alpha, design, n
    ),
    adaptive = scenario_adaptive_table(
      adaptive_error, fixed_error[, 2L], gamma, design, n
    ),
    selection = scenario_selection_table(
      exact, inclusion, gamma, design, n
    )
  )
}

simulate_normalized_growth <- function(config, designs, progress = TRUE) {
  output <- vector("list", length(config$n_growth))
  target <- ridgeless_target(
    "near-singular", config$beta0, designs, config$eigen_tolerance
  )

  for (n_index in seq_along(config$n_growth)) {
    n <- config$n_growth[n_index]
    if (progress && (n_index == 1L || n_index %% 5L == 0L ||
                     n_index == length(config$n_growth))) {
      message("Normalized-error curve: n = ", n,
              " (", n_index, "/", length(config$n_growth), ")")
    }
    set.seed(scenario_seed(config, "near-singular", n))
    covariance <- design_covariance("near-singular", n, designs)
    errors <- matrix(0, nrow = config$mc, ncol = 2L)

    for (replication in seq_len(config$mc)) {
      dataset <- simulate_dataset(
        n, covariance, config$beta0, config$error_variance,
        config$eigen_tolerance
      )
      rl <- ridgeless_estimator(
        dataset$Q, dataset$delta, config$eigen_tolerance
      )
      mrl <- modified_ridgeless_estimator(
        dataset$Q, dataset$delta,
        threshold = n^(-config$fixed_threshold_exponent),
        tolerance = config$eigen_tolerance
      )
      errors[replication, 1L] <- n * squared_error(rl$beta, target)
      errors[replication, 2L] <- n * squared_error(mrl$beta, target)
    }

    quantiles <- rbind(
      quantile_columns(errors[, 1L]),
      quantile_columns(errors[, 2L])
    )
    output[[n_index]] <- data.frame(
      design = "near-singular",
      n = n,
      estimator = c("RL", "MRL"),
      q25 = quantiles[, 1L],
      median = quantiles[, 2L],
      q75 = quantiles[, 3L],
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, output)
}

