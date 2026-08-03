design_matrix_table <- function(designs) {
  make_table <- function(matrix, name) {
    indices <- expand.grid(row = seq_len(nrow(matrix)), column = seq_len(ncol(matrix)))
    indices$matrix <- name
    indices$value <- as.vector(matrix)
    indices[, c("matrix", "row", "column", "value")]
  }
  rbind(make_table(designs$Qr, "Qr"), make_table(designs$Q0, "Q0"))
}

write_run_metadata <- function(path, config) {
  connection <- file(path, open = "wt")
  on.exit(close(connection), add = TRUE)
  writeLines(c(
    "Replication package for Proximal Estimation and Inference",
    paste0("Run timestamp: ", format(Sys.time(), tz = "UTC"), " UTC"),
    "",
    "Configuration:"
  ), connection)
  dput(config, connection)
  writeLines(c("", "Session information:"), connection)
  writeLines(utils::capture.output(utils::sessionInfo()), connection)
}

#' Run the complete replication pipeline
#'
#' Produces tidy CSV results, an RDS archive, run metadata, and all 33 panel
#' files included in the supplementary Monte Carlo section.
#'
#' @param output_directory Destination directory.
#' @param config Configuration returned by [publication_config()].
#' @param progress Print scenario-level progress messages.
#' @return Invisibly, a list containing the configuration and result tables.
#' @export
run_replication <- function(output_directory,
                            config = publication_config(),
                            progress = TRUE) {
  validate_config(config)
  output_directory <- normalizePath(
    output_directory, winslash = "/", mustWork = FALSE
  )
  result_directory <- file.path(output_directory, "results")
  figure_directory <- file.path(output_directory, "figures")
  dir.create(result_directory, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

  designs <- build_designs()
  scenario_results <- list()
  index <- 1L
  for (design in c("regular", "singular", "near-singular")) {
    for (n in config$n_main) {
      scenario_results[[index]] <- simulate_scenario(
        design, n, config, designs, progress
      )
      index <- index + 1L
    }
  }

  results <- list(
    fixed = do.call(rbind, lapply(scenario_results, `[[`, "fixed")),
    threshold = do.call(rbind, lapply(scenario_results, `[[`, "threshold")),
    adaptive = do.call(rbind, lapply(scenario_results, `[[`, "adaptive")),
    selection = do.call(rbind, lapply(scenario_results, `[[`, "selection")),
    normalized = simulate_normalized_growth(config, designs, progress)
  )
  rownames(results$fixed) <- NULL
  rownames(results$threshold) <- NULL
  rownames(results$adaptive) <- NULL
  rownames(results$selection) <- NULL
  rownames(results$normalized) <- NULL

  utils::write.csv(
    design_matrix_table(designs),
    file.path(result_directory, "design_matrices.csv"), row.names = FALSE
  )
  utils::write.csv(
    results$fixed,
    file.path(result_directory, "fixed_squared_errors.csv"), row.names = FALSE
  )
  utils::write.csv(
    results$threshold,
    file.path(result_directory, "threshold_sensitivity_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    results$normalized,
    file.path(result_directory, "normalized_error_summary.csv"), row.names = FALSE
  )
  utils::write.csv(
    results$adaptive,
    file.path(result_directory, "adaptive_error_summary.csv"), row.names = FALSE
  )
  utils::write.csv(
    results$selection,
    file.path(result_directory, "selection_probabilities.csv"), row.names = FALSE
  )
  saveRDS(
    list(config = config, designs = designs, results = results),
    file.path(result_directory, "replication_results.rds"),
    compress = "xz"
  )
  write_run_metadata(
    file.path(result_directory, "run_metadata.txt"), config
  )
  generated <- generate_figures(results, designs, figure_directory)

  expected_count <- 33L
  if (length(generated) != expected_count) {
    stop(
      "Expected ", expected_count, " figure panels but generated ",
      length(generated), ".", call. = FALSE
    )
  }
  if (progress) {
    message("Replication complete: ", output_directory)
    message("Generated ", length(generated), " figure panels.")
  }
  invisible(list(config = config, designs = designs, results = results))
}
