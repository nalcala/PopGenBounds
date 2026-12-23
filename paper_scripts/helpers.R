# Shared setup for the paper scripts. Run every script from the package root, e.g.
#   source("paper_scripts/fig7_toad.R")
library(PopGenBounds)
library(ggplot2)
library(patchwork)

dir_results <- "paper_scripts/results"   # saved bootstrap results
dir_output  <- "paper_scripts/output"    # figures and tables
dir.create(dir_output, showWarnings = FALSE)
