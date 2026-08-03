# `replicateProxEst`: replication package

This R package reproduces every Monte Carlo result and all 33 simulation panel
files used by the supplementary material for *Proximal Estimation and
Inference*.

The package replaces the legacy `simulatePLSEs` notebooks. In particular, it
uses the simulation design stated in the current manuscript:

- Gaussian errors with variance 2;
- regular, singular, and nearly singular Gaussian designs;
- 5,000 Monte Carlo replications and base seed 17;
- the fixed spectral threshold `nu_n = n^(-3/8)`;
- a sensitivity grid `nu_n = n^(-alpha)`, with `0.10 <= alpha < 0.50`;
- adaptive tuning `lambda_n = n^(-gamma)`, with `0.50 < gamma < 1`;
- the MRLAL criterion centered at the modified Ridgeless benchmark under the
  completed thresholded-design metric.

## Install

From the package directory:

```sh
R CMD INSTALL .
```

The runtime dependencies are deliberately small: `ggplot2` and `Rcpp`.
`testthat` is needed only for tests. A short Rcpp routine accelerates
the weighted-Lasso coordinate-descent path; all simulation orchestration and
output generation are written in R.

## Reproduce the publication results

```sh
Rscript inst/scripts/run_replication.R \
  --output=publication-output \
  --mc=5000 \
  --seed=17
```

The same run can be launched from R:

```r
library(replicateProxEst)
run_replication(
  output_directory = "publication-output",
  config = publication_config(mc = 5000, seed = 17)
)
```

For a quick end-to-end check, use `--quick`; it follows the same code path with
20 replications and shorter tuning/sample-size grids:

```sh
Rscript inst/scripts/run_replication.R \
  --output=smoke-output \
  --quick
```

## Outputs

The repository includes the verified output from the publication run in
`publication-output/`. Rerunning the command recreates these files:

```text
publication-output/
├── figures/   # the 33 vector-PDF panel files referenced by the supplement
└── results/
    ├── adaptive_error_summary.csv
    ├── design_matrices.csv
    ├── fixed_squared_errors.csv
    ├── normalized_error_summary.csv
    ├── replication_results.rds
    ├── run_metadata.txt
    ├── selection_probabilities.csv
    └── threshold_sensitivity_summary.csv
```

The figure filenames intentionally match the existing LaTeX includes. The
legacy string `NSAL` is therefore retained in adaptive figure filenames, while
the plotted estimator and the result tables use the current name `MRLAL`.

`run_metadata.txt` records the complete configuration and R session
information. `replication_results.rds` stores the configuration, population
designs, and all result tables in one archive.

## Tests

```sh
R CMD check .
```

The tests verify the population design, the Ridgeless targets, the spectral
thresholding identities, the positive-definite completed metrics, and the
weighted Adaptive-Lasso proximal solver.
