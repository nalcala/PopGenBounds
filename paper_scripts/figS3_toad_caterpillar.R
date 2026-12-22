# Figure S3: toad bootstrap intervals. (a) pairwise means over loci, one point per pair, ranked;
# (b) each locus, all 47 populations. Needs results/toad_bootstrap_B1000.rds (toad_bootstrap.R).
source("paper_scripts/helpers.R")

boot <- readRDS(file.path(dir_results, "toad_bootstrap_B1000.rds"))

labels <- list("FST"  = expression(bolditalic(F[ST])),
               "G'ST" = expression(bolditalic(G*minute[ST])),
               "D"    = expression(bolditalic(D)))

# (a) pairs ranked by value
caterpillar_pairs <- function(tab, stat) {
  f <- tab[tab$statistic == stat, ]
  f <- f[order(f$value), ]
  f$rank <- seq_len(nrow(f))
  ggplot(f, aes(x = rank, y = value, ymin = value_lower, ymax = value_upper)) +
    geom_linerange(colour = "grey60") +
    geom_point(size = 0.4) +
    labs(x = "Population pairs", y = labels[[stat]]) +
    theme_bw() +
    coord_cartesian(ylim = c(0, 1))
}

# (b) loci ranked by value, named on the axis
caterpillar_loci <- function(res, stat) {
  f <- do.call(rbind, lapply(names(res$estimate), function(l) {
    d <- res$estimate[[l]]
    cbind(locus = l, d[d$statistic == stat, c("value", "value_lower", "value_upper")])
  }))
  f$locus <- factor(f$locus, levels = f$locus[order(f$value)])
  ggplot(f, aes(x = locus, y = value, ymin = value_lower, ymax = value_upper)) +
    geom_linerange(colour = "grey60", linewidth = 0.8) +
    geom_point(size = 1.5) +
    labs(x = "Loci", y = labels[[stat]]) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    coord_cartesian(ylim = c(0, 1))
}

row_pairs <- wrap_plots(lapply(names(labels), function(s) caterpillar_pairs(boot$pairwise$mean, s)))
row_loci  <- wrap_plots(lapply(names(labels), function(s) caterpillar_loci(boot$global, s)))

figS3 <- row_pairs / row_loci +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 14))

ggsave(file.path(dir_output, "FigureS3_caterpillar_toad.pdf"), figS3, width = 8, height = 4.8)
