# Figures 5 (K = 2), S1 (K = 6) and S2 (K = 40): joint density of M and each statistic over the
# simulated replicates, with the mean (red) and +/- 1 SD (yellow).
# Panel letters, titles and the mean/sd legend were added by hand.
source("paper_scripts/helpers_simulations.R")
library(ggpointdensity)

y_labels <- list(FST = expression(italic(F)[ST]), GpST = expression(italic(G)*"'"[ST]), D = expression(italic(D)))

# dashed reference curves: FST for M < 1/K, D for M > 1/K
dashed <- function(K, s) {
  if (s == "FST") { M <- seq(0, 1/K, length.out = 100); return(tibble(M = M, y = (K - 1) * M / (1 - M))) }
  if (s == "D")   { M <- seq(1/K, 1, length.out = 100); return(tibble(M = M, y = 1 - M * (K * M - 1) / (K - 1))) }
  tibble(M = numeric(), y = numeric())
}

plot_density <- function(Ktmp, s) {
  means <- long_df %>% filter(K == Ktmp, stat == s)
  means$bound <- list(FST = Fup, GpST = Gpup, D = Dup)[[s]](Ktmp, means$M_mean)

  ggplot(results %>% filter(K == Ktmp), aes(x = M, y = .data[[s]])) +
    scale_color_viridis_c(limits = c(0, 1000), oob = scales::squish, name = "density") +
    geom_pointdensity() +
    geom_line(data = dashed(Ktmp, s), aes(x = M, y = y), linetype = "dashed") +
    geom_line(data = bounds %>% filter(K == Ktmp, stat == s), aes(x = M, y = y)) +
    geom_point(data = means, aes(x = M_mean, y = y), col = "red", shape = 16, size = 3, stroke = 2) +
    geom_segment(data = means, aes(x = M_mean, xend = M_mean, y = 0, yend = bound), col = "red", linewidth = 1) +
    geom_errorbar(data = means, aes(x = M_mean, y = y, ymin = y - y_sd, ymax = y + y_sd),
                  width = 0.08, linewidth = 0.8, col = "gold2") +
    geom_errorbar(data = means, aes(y = y, xmin = M_mean - M_sd, xmax = M_mean + M_sd), inherit.aes = FALSE,
                  orientation = "y", width = 0.08, linewidth = 0.8, col = "gold2") +
    ylab(y_labels[[s]]) + xlab(expression(italic(M))) +
    coord_cartesian(expand = FALSE, xlim = c(0, 1), ylim = c(0, 1)) +
    facet_grid(`4Nm` ~ `4Nmu`, drop = FALSE,
               labeller = label_bquote(rows = 4*italic(Nm) == .(`4Nm`), cols = 4*italic(N)*mu == .(`4Nmu`))) +
    theme_simulations +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
}

files <- c("2" = "Figure5_simulations_K2.pdf", "6" = "FigureS1_simulations_K6.pdf", "40" = "FigureS2_simulations_K40.pdf")
for (K in names(files)) {
  p <- wrap_plots(lapply(names(y_labels), plot_density, Ktmp = as.numeric(K))) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
  ggsave(file.path(dir_output, files[[K]]), p, width = 10.5, height = 4.2)
}
