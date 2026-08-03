replication_theme <- function(base_size = 18) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      legend.title = ggplot2::element_blank()
    )
}

save_panel <- function(plot, filename, width = 8, height = 4) {
  ggplot2::ggsave(
    filename = filename,
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
}

design_title <- function(design, n) {
  paste0("n = ", n, " | ", design, " setting")
}

plot_design_heatmap <- function(matrix, name, figure_directory) {
  values <- expand.grid(row = seq_len(nrow(matrix)), column = seq_len(ncol(matrix)))
  values$value <- as.vector(matrix)
  plot <- ggplot2::ggplot(
    values, ggplot2::aes(x = column, y = row, fill = value)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::scale_x_continuous(breaks = seq_len(ncol(matrix))) +
    ggplot2::scale_y_reverse(breaks = seq_len(nrow(matrix))) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = name, x = NULL, y = NULL) +
    replication_theme(16)
  save_panel(plot, file.path(figure_directory, paste0(name, ".pdf")), 5, 4)
}

plot_fixed_errors <- function(data, design, n, figure_directory) {
  subset <- data[data$design == design & data$n == n, , drop = FALSE]
  subset$estimator <- factor(subset$estimator, levels = c("RL", "MRL"))
  plot <- ggplot2::ggplot(
    subset, ggplot2::aes(x = estimator, y = squared_error)
  ) +
    ggplot2::geom_boxplot(width = 0.45, outlier.shape = 1) +
    ggplot2::labs(title = design_title(design, n), x = NULL, y = NULL) +
    replication_theme(20)
  filename <- paste0("SE", design, "N", n, ".pdf")
  save_panel(plot, file.path(figure_directory, filename), 6, 6)
}

plot_threshold_sensitivity <- function(data, design, n, figure_directory) {
  subset <- data[data$design == design & data$n == n, , drop = FALSE]
  subset$estimator <- factor(subset$estimator, levels = c("RL", "MRL"))
  plot <- ggplot2::ggplot(
    subset,
    ggplot2::aes(
      x = alpha, y = median, color = estimator,
      linetype = estimator, fill = estimator
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = q25, ymax = q75),
      alpha = 0.22, color = NA
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_color_manual(values = c(RL = "black", MRL = "blue")) +
    ggplot2::scale_fill_manual(values = c(RL = "black", MRL = "blue")) +
    ggplot2::scale_linetype_manual(values = c(RL = "solid", MRL = "dashed")) +
    ggplot2::labs(
      title = design_title(design, n),
      x = expression(alpha), y = NULL
    ) +
    replication_theme(18) +
    ggplot2::theme(legend.position = "top", legend.direction = "horizontal")
  filename <- paste0("RL_MRL_SEQuantiles", design, "N", n, ".pdf")
  save_panel(plot, file.path(figure_directory, filename), 8, 4)
}

plot_normalized_growth <- function(data, figure_directory) {
  data$estimator <- factor(data$estimator, levels = c("RL", "MRL"))
  plot <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = n, y = median, color = estimator,
      linetype = estimator, fill = estimator
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = q25, ymax = q75),
      alpha = 0.22, color = NA
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_color_manual(values = c(RL = "black", MRL = "blue")) +
    ggplot2::scale_fill_manual(values = c(RL = "black", MRL = "blue")) +
    ggplot2::scale_linetype_manual(values = c(RL = "solid", MRL = "solid")) +
    ggplot2::labs(x = expression(n), y = NULL) +
    replication_theme(18) +
    ggplot2::theme(legend.position = "top", legend.direction = "horizontal")
  save_panel(plot, file.path(figure_directory, "QSEnear-singular.pdf"), 8, 6)
}

plot_adaptive_errors <- function(data, design, n, figure_directory) {
  subset <- data[data$design == design & data$n == n, , drop = FALSE]
  adaptive <- subset[subset$estimator != "MRL", , drop = FALSE]
  baseline <- subset[subset$estimator == "MRL", , drop = FALSE]
  adaptive$estimator <- factor(adaptive$estimator, levels = c("RLAL", "MRLAL"))
  baseline$estimator <- factor(
    baseline$estimator, levels = c("RLAL", "MRLAL", "MRL")
  )

  plot <- ggplot2::ggplot(
    adaptive,
    ggplot2::aes(
      x = gamma, y = median, color = estimator,
      linetype = estimator, fill = estimator
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = q25, ymax = q75),
      alpha = 0.22, color = NA
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_line(
      data = baseline, ggplot2::aes(x = gamma, y = q25),
      inherit.aes = FALSE, color = "black", linetype = "dotted", linewidth = 0.8
    ) +
    ggplot2::geom_line(
      data = baseline,
      ggplot2::aes(
        x = gamma, y = median, color = estimator, linetype = estimator
      ),
      inherit.aes = FALSE, linewidth = 0.8
    ) +
    ggplot2::geom_line(
      data = baseline, ggplot2::aes(x = gamma, y = q75),
      inherit.aes = FALSE, color = "black", linetype = "dotted", linewidth = 0.8
    ) +
    ggplot2::scale_color_manual(
      values = c(RLAL = "blue", MRLAL = "red", MRL = "black")
    ) +
    ggplot2::scale_fill_manual(values = c(RLAL = "blue", MRLAL = "red")) +
    ggplot2::scale_linetype_manual(
      values = c(RLAL = "solid", MRLAL = "dashed", MRL = "dotted")
    ) +
    ggplot2::labs(
      title = design_title(design, n),
      x = expression(gamma), y = NULL
    ) +
    ggplot2::guides(fill = "none") +
    replication_theme(18) +
    ggplot2::theme(legend.position = "top", legend.direction = "horizontal")

  filename <- paste0("RLAL_NSAL_SEQuantiles", design, "N", n, ".pdf")
  save_panel(plot, file.path(figure_directory, filename), 8, 4)
}

plot_selection <- function(data, design, n, event, figure_directory) {
  subset <- data[
    data$design == design & data$n == n & data$event == event,
    , drop = FALSE
  ]
  subset$estimator <- factor(subset$estimator, levels = c("RLAL", "MRLAL"))
  plot <- ggplot2::ggplot(
    subset,
    ggplot2::aes(
      x = gamma, y = probability, color = estimator,
      linetype = estimator
    )
  ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_color_manual(values = c(RLAL = "blue", MRLAL = "red")) +
    ggplot2::scale_linetype_manual(
      values = c(RLAL = "solid", MRLAL = "dashed")
    ) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = design_title(design, n),
      x = expression(gamma), y = NULL
    ) +
    replication_theme(18) +
    ggplot2::theme(legend.position = "top", legend.direction = "horizontal")
  descriptor <- if (identical(event, "exact")) "equal" else "inclusion"
  filename <- paste0("RLAL_NSAL", descriptor, design, "N", n, ".pdf")
  save_panel(plot, file.path(figure_directory, filename), 8, 4)
}

#' Generate every Monte Carlo panel used by the supplementary material
#'
#' @param results Result tables returned by [run_replication()].
#' @param designs Population design matrices.
#' @param figure_directory Destination directory.
#' @return Invisibly, the generated file paths.
#' @export
generate_figures <- function(results, designs, figure_directory) {
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  plot_design_heatmap(designs$Qr, "Qr", figure_directory)
  plot_design_heatmap(designs$Q0, "Qs", figure_directory)

  designs_to_plot <- c("regular", "singular", "near-singular")
  sample_sizes <- sort(unique(results$fixed$n))
  for (design in designs_to_plot) {
    for (n in sample_sizes) {
      plot_fixed_errors(results$fixed, design, n, figure_directory)
      plot_threshold_sensitivity(
        results$threshold, design, n, figure_directory
      )
      plot_adaptive_errors(results$adaptive, design, n, figure_directory)
      plot_selection(
        results$selection, design, n, "exact", figure_directory
      )
      plot_selection(
        results$selection, design, n, "inclusion", figure_directory
      )
    }
  }
  plot_normalized_growth(results$normalized, figure_directory)
  invisible(list.files(
    figure_directory, pattern = "[.]pdf$", full.names = TRUE
  ))
}
