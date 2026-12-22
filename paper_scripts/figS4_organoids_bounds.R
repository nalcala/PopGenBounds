# Figure S4: organoid statistics against M, one column per experiment, with mean +/- SE over loci.
# (a) raw statistics, (b) normalised statistics. No bootstrap needed.
source("paper_scripts/helpers_organoids.R")

n <- length(organoid_order)

# mean +/- SEM of the given statistics, in the format ggbounds() expects
sem_ci <- function(e, stats) {
  t <- organoid_sem[organoid_sem$experiment == e & organoid_sem$statistic %in% stats, ]
  data.frame(statistic = t$statistic, value = t$value,
             value_lower = t$value - t$SEM_loci, value_upper = t$value + t$SEM_loci)
}

bounds_panels <- function(normalize) {
  stats <- if (normalize) c("M", "FST_norm", "G'ST_norm", "D_norm") else c("M", "FST", "G'ST", "D")
  out <- lapply(organoid_order, function(e) {
    d <- organoid_stats[[e]]$stats
    ggbounds(M = d[, "M"], FST = d[, "FST"], GpST = d[, "G'ST"], D = d[, "D"],
             K = organoid_stats[[e]]$K, normalize = normalize, ci = sem_ci(e, stats),
             ci_style = "cross", mean_style = "bound", mean_linetype = "dashed",
             mean_linewidth = 0.6, mean_point_size = 2.5,
             ci_color = "red", ci_linewidth = 0.6, ci_cap = 0.05,
             density_colors = TRUE, show_colorbar = normalize)
  })
  names(out) <- organoid_order
  out
}

# 3 rows (FST, G'ST, D) x one column per experiment
make_block <- function(plot_lists, x_limits) {
  for (e in organoid_order) {
    plot_lists[[e]][[1]] <- plot_lists[[e]][[1]] + ggtitle(organoid_titles[[e]]) +
      theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5))
  }
  panels <- unlist(lapply(1:3, function(i) lapply(organoid_order, function(e) plot_lists[[e]][[i]])),
                   recursive = FALSE)
  wrap_plots(panels, ncol = n) + plot_layout(guides = "collect", axes = "collect") &
    coord_cartesian(xlim = x_limits, ylim = c(0, 1), expand = FALSE) &
    scale_x_continuous(labels = function(x) format(x, drop0trailing = TRUE)) &
    scale_y_continuous(labels = function(x) format(x, drop0trailing = TRUE)) &
    theme(legend.position = "bottom")
}

fig_raw  <- make_block(bounds_panels(normalize = FALSE), x_limits = c(0, 1))
fig_norm <- make_block(bounds_panels(normalize = TRUE),  x_limits = c(0.5, 1))
fig_raw[[1]]  <- fig_raw[[1]]  + labs(tag = "(a)")     # tag only the first panel of each block
fig_norm[[1]] <- fig_norm[[1]] + labs(tag = "(b)")

ggsave(file.path(dir_output, "FigureS4_organoids_bounds.pdf"), fig_raw / fig_norm,
       width = 1.6 * n, height = 1.6 * 6 + 1)
