# Figure S5: organoid bootstrap intervals for each locus, ranked by value, one column per experiment.
# Needs results/organoids_bootstrap_B1000.rds (organoids_bootstrap.R).
source("paper_scripts/helpers_organoids.R")   # for organoid_order

res_ccf     <- readRDS(file.path(dir_results, "organoids_bootstrap_B1000.rds"))
experiments <- organoid_order                          # paper order, as in the other figures
n           <- length(experiments)

labels <- list("FST"  = expression(bolditalic(F[ST])),
               "G'ST" = expression(bolditalic(G*minute[ST])),
               "D"    = expression(bolditalic(D)))

caterpillar_ccf <- function(res, stat) {
  f <- res$estimate[res$estimate$statistic == stat & !is.na(res$estimate$value), ]
  f <- f[order(f$value), ]
  f$rank <- seq_len(nrow(f))
  ggplot(f, aes(x = rank, y = value, ymin = value_lower, ymax = value_upper)) +
    geom_linerange(colour = "grey70", linewidth = 0.2) +
    geom_point(size = 0.2) +
    labs(x = "Loci (ranked)", y = labels[[stat]]) +
    coord_cartesian(ylim = c(0, 1)) +
    theme_bw()
}

# rows: FST, G'ST, D; experiment names as column titles on the top row
panels <- unlist(lapply(names(labels), function(s)
  lapply(experiments, function(e) caterpillar_ccf(res_ccf[[e]], s))), recursive = FALSE)
for (j in seq_len(n)) {
  panels[[j]] <- panels[[j]] + ggtitle(organoid_titles[[experiments[j]]]) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5))
}

figS5 <- wrap_plots(panels, ncol = n) + plot_layout(axes = "collect") &
  scale_y_continuous(labels = function(x) format(x, drop0trailing = TRUE))

ggsave(file.path(dir_output, "FigureS5_caterpillar_organoids.pdf"), figS5,
       width = 1.6 * n, height = 1.6 * 3)
