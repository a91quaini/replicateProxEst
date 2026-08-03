#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

inline double soft_threshold_cpp(const double value, const double threshold) {
  if (value > threshold) return value - threshold;
  if (value < -threshold) return value + threshold;
  return 0.0;
}

// Coordinate descent for
//   0.5 * (beta - theta)' W (beta - theta)
//       + lambda * sum_j weights_j * |beta_j|.
// The lambda sequence is traversed in the supplied order with warm starts.
// [[Rcpp::export]]
NumericMatrix weighted_l1_path_cpp(
    NumericVector theta,
    NumericMatrix metric,
    NumericVector lambda,
    NumericVector weights,
    double tolerance,
    int max_iterations) {
  const int p = theta.size();
  const int path_length = lambda.size();
  if (metric.nrow() != p || metric.ncol() != p || weights.size() != p) {
    stop("Incompatible dimensions in weighted_l1_path_cpp.");
  }

  NumericVector beta = clone(theta);
  NumericVector residual(p);
  LogicalVector fixed_zero(p);
  for (int j = 0; j < p; ++j) {
    fixed_zero[j] = !R_finite(weights[j]);
    if (fixed_zero[j]) beta[j] = 0.0;
    residual[j] = beta[j] - theta[j];
  }

  NumericMatrix estimates(p, path_length);
  for (int path_index = 0; path_index < path_length; ++path_index) {
    bool converged = false;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
      double largest_change = 0.0;
      for (int j = 0; j < p; ++j) {
        const double old_value = beta[j];
        double updated = 0.0;
        if (!fixed_zero[j]) {
          double cross_term = 0.0;
          for (int k = 0; k < p; ++k) {
            if (k != j) cross_term += metric(j, k) * residual[k];
          }
          const double center = theta[j] - cross_term / metric(j, j);
          updated = soft_threshold_cpp(
            center, lambda[path_index] * weights[j] / metric(j, j)
          );
        }
        beta[j] = updated;
        residual[j] = updated - theta[j];
        largest_change = std::max(largest_change, std::abs(updated - old_value));
      }

      double maximum_beta = 0.0;
      for (int j = 0; j < p; ++j) {
        maximum_beta = std::max(maximum_beta, std::abs(beta[j]));
      }
      if (largest_change <= tolerance * (1.0 + maximum_beta)) {
        converged = true;
        break;
      }
    }
    if (!converged) {
      stop("Weighted L1 coordinate descent did not converge.");
    }
    for (int j = 0; j < p; ++j) estimates(j, path_index) = beta[j];
  }
  return estimates;
}

