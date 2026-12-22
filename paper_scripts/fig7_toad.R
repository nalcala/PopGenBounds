# Figure 7: toad microsatellites, statistics against M with mean +/- SE over loci.
# (a)-(c) pairwise comparisons (K = 2), (d)-(f) all 47 populations (K = 47). No bootstrap needed.
source("paper_scripts/helpers.R")

stats <- c("M", "FST", "G'ST", "D")
freq  <- microsat_freq(toad_genotypes)

# ---- pairwise (K = 2): pair-locus combinations with M = 1 are NA and dropped ----
pw  <- pairwise_stats(freq)
pts <- do.call(rbind, lapply(names(pw$estimate), function(l) cbind(locus = l, pw$estimate[[l]])))
get_pw <- function(s) pts$value[pts$statistic == s]

se_pw <- do.call(rbind, lapply(stats, function(s) {
  f <- pts[pts$statistic == s, ]
  m <- mean(f$value, na.rm = TRUE)
  e <- se_cluster(f$value, f$locus)              # loci weighted by their number of pairs
  data.frame(statistic = s, value = m, value_lower = m - e, value_upper = m + e)
}))

gg_pw <- ggbounds(M = get_pw("M"), FST = get_pw("FST"), GpST = get_pw("G'ST"), D = get_pw("D"),
                  K = 2, ci = se_pw, ci_style = "cross", mean_style = "bound",
                  mean_linetype = "dotted", relative_density = FALSE, density_limits = c(0, 5000),
                  ci_color = "red", ci_linewidth = 0.6, ci_alpha = 0.1, show_colorbar = TRUE)

# ---- global (K = 47) ----
glob  <- lapply(freq, Diff)
get_g <- function(s) sapply(glob, function(d) d$value[d$statistic == s])

se_g <- do.call(rbind, lapply(stats, function(s) {
  x <- get_g(s)
  m <- mean(x, na.rm = TRUE)
  e <- sem(x)
  data.frame(statistic = s,
             value = m,
             value_lower = m - e,
             value_upper = m + e)
}))

gg_g <- ggbounds(M = get_g("M"), FST = get_g("FST"), GpST = get_g("G'ST"), D = get_g("D"),
                 K = 47, ci = se_g, ci_style = "cross", mean_style = "bound", mean_linetype = "dotted",
                 ci_color = "red", ci_linewidth = 0.6, ci_alpha = 0.08, density_colors = FALSE)

# guides = "collect": one density bar on the right, columns of both rows aligned
fig7 <- (gg_pw[[1]] + gg_pw[[2]] + gg_pw[[3]]) / (gg_g[[1]] + gg_g[[2]] + gg_g[[3]]) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12),
        legend.justification = "top",                          # bar next to the top row
        legend.key.height = unit(0.2, "in"), legend.key.width = unit(0.12, "in"),   # bar length = 5 x key height
        legend.title = element_text(size = 9), legend.text = element_text(size = 8))

# 0.74 in wider than the panels-only version, for the colour bar
ggsave(file.path(dir_output, "Figure7_toad.pdf"), fig7, width = 7.74, height = 4.05)
