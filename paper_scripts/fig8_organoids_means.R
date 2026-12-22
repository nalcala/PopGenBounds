# Figure 8: mean +/- SE over loci of each statistic, raw and normalised, per organoid experiment.
# No bootstrap needed.
source("paper_scripts/helpers_organoids.R")

df <- organoid_sem[organoid_sem$statistic %in% c("FST", "G'ST", "D", "FST_norm", "G'ST_norm", "D_norm"), ]
df$Metric     <- factor(sub("_norm$", "", df$statistic), levels = c("FST", "G'ST", "D"))
df$Normalized <- ifelse(grepl("_norm$", df$statistic), "YES", "NO")
df$Sample     <- factor(df$experiment, levels = organoid_order)

fig8 <- ggplot(df, aes(x = Sample, y = value, color = Metric, linetype = Normalized,
                       group = interaction(Metric, Normalized))) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = value - SEM_loci, ymax = value + SEM_loci),
                width = 0.1, linewidth = 0.3, linetype = "solid") +
  geom_point(size = 3) +
  theme_bw() +
  labs(x = "", y = "Mean value", color = "Statistic", linetype = "Normalized") +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y  = element_text(size = 11),
        legend.title = element_text(face = "bold"),
        legend.text  = element_text(size = 11)) +
  scale_color_manual(values = c("FST" = "#C93842", "G'ST" = "#2678B3", "D" = "#65A856"),
                     labels = c(expression(italic(F[ST])), expression(italic(G*"'"[ST])),
                                expression(italic(D)))) +
  scale_linetype_manual(values = c("NO" = "dotted", "YES" = "solid"))

ggsave(file.path(dir_output, "Figure8_organoids_means.pdf"), fig8, height = 3.5, width = 6)
