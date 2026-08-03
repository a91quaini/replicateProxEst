#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)

option_value <- function(name, default = NULL) {
  prefix <- paste0("--", name, "=")
  match <- arguments[startsWith(arguments, prefix)]
  if (!length(match)) return(default)
  sub(prefix, "", match[[1L]], fixed = TRUE)
}

has_flag <- function(name) paste0("--", name) %in% arguments

if (has_flag("help") || has_flag("h")) {
  cat(
    "Usage: run_replication.R [options]\n",
    "\n",
    "Options:\n",
    "  --output=PATH  Output directory (default: replication-output)\n",
    "  --mc=INTEGER   Monte Carlo replications (default: 5000)\n",
    "  --seed=INTEGER Base RNG seed (default: 17)\n",
    "  --quick        Small end-to-end smoke run\n",
    "  --help         Show this message\n",
    sep = ""
  )
  quit(status = 0L)
}

suppressPackageStartupMessages(library(replicateProxEst))

output <- option_value("output", "replication-output")
mc <- as.integer(option_value("mc", "5000"))
seed <- as.integer(option_value("seed", "17"))

if (has_flag("quick")) {
  config <- publication_config(
    mc = 20L,
    seed = seed,
    n_growth = c(100L, 200L, 500L, 1000L),
    threshold_exponents = seq(0.10, 0.49, length.out = 8L),
    gamma = seq(0.55, 0.95, length.out = 8L)
  )
} else {
  config <- publication_config(mc = mc, seed = seed)
}

run_replication(output, config = config, progress = TRUE)
