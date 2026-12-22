# Shared setup for the paper scripts. Run every script from the package root, e.g.
#   source("paper_scripts/fig7_toad.R")
library(PopGenBounds)
library(ggplot2)
library(patchwork)

dir_results <- "paper_scripts/results"   # saved bootstrap results
dir_output  <- "paper_scripts/output"    # figures and tables
dir.create(dir_output, showWarnings = FALSE)

# standard error of the mean over loci
sem <- function(x) { x <- x[!is.na(x)]; sd(x) / sqrt(length(x)) }

# standard error of the mean over all points (values), with points grouped by unit (locus)
# and units weighted by their number of points
se_cluster <- function(value, unit) {
  ok  <- !is.na(value)
  value <- value[ok]
  unit <- unit[ok]
  n_u <- tapply(value, unit, length) # for each locus, counts the values (the non-missing pairs at that locus)
  m_u <- tapply(value, unit, mean)  # for each locus, takes the mean of the values
  w   <- n_u / sum(n_u)  # weight of each locus = its share of the points
  m <- sum(w * m_u) # overall mean
  U <- length(m_u) # number of loci
  sqrt(U / (U - 1) * sum(w^2 * (m_u - m)^2))
}
