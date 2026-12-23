# Figure 6: mean M and mean statistic (+/- SEM, too small to see) over the simulated replicates,
# for each mutation and migration rate.
# Panel letters and the 4Nmu / 4Nm labels were added by hand.
source("paper_scripts/helpers_simulations.R")

# colours: 4Nmu_4Nm
col_map <- c(
  "0.1_0.1" = "#fc8800",   # 4Nmu=0.1, 4Nm=0.1
  "1_0.1"   = "#d44621",   # 4Nmu=1,   4Nm=0.1
  "10_0.1"  = "#a20039",   # 4Nmu=10,  4Nm=0.1
  "0.1_1"   = "#e97ddb",   # 4Nmu=0.1, 4Nm=1
  "1_1"     = "#9f58c7",   # 4Nmu=1,   4Nm=1
  "10_1"    = "#5b38ac",   # 4Nmu=10,  4Nm=1
  "0.1_10"  = "#7cb9f8",   # 4Nmu=0.1, 4Nm=10
  "1_10"    = "#0486d3",   # 4Nmu=1,   4Nm=10
  "10_10"   = "#005897"    # 4Nmu=10,  4Nm=10
)

stat_labels <- c("italic(F)[ST]", "italic(G)*minute[ST]", "italic(D)")

# lines are drawn in order of M
long_df <- arrange(long_df, K, stat, `4Nm`, M_mean)

p_main <- ggplot(long_df, aes(x = M_mean, y = y, color = col_key)) +
  # ── Connecting lines (one line per 4Nm value; grey) ──────────────────────
  geom_line(aes(group = factor(`4Nm`)),
            color = "gray40", linewidth = 0.4, lineend = "round") +
  # ── Connecting lines (one line per 4Nmu value; grey) ──────────────────────
  geom_line(aes(group = factor(`4Nmu`)),
            color = "gray40", linewidth = 0.4, lineend = "round") +
  
  # ── Error bars ────────────────────────────────────────────────────────────
  # Vertical: +/- 1 SEM of the statistic
  geom_errorbar(aes(ymin = y - y_sde, ymax = y + y_sde),width = 0.02, linewidth = 0.35) +
  # Horizontal: +/- 1 SEM of M
  geom_errorbar(aes(xmin = M_mean - M_sde, xmax = M_mean + M_sde), orientation = "y", width = 0.02, linewidth = 0.35) +
  
  # ── Points ────────────────────────────────────────────────────────────────
  geom_point(size = 2.5, shape = 16) +
  
  geom_line(data=bounds,aes(x=M,y=y),inherit.aes = FALSE)+
  
  # ── Facet grid: rows = K, cols = stat ─────────────────────────────────────
  facet_grid(K ~ factor(stat, levels = c("FST", "GpST", "D"), labels = stat_labels), switch = "y",
    labeller = labeller(.rows = function(x) paste("K =", x), .cols = label_parsed)) +
  # ── Scales ────────────────────────────────────────────────────────────────
  scale_color_manual(values = col_map) +
  coord_cartesian(expand = FALSE, xlim=c(0,1),ylim=c(0,1))+
  labs(x = "M", y = "Mean value") +
  
  theme_simulations +
  theme(legend.position = "none")

# legend: 3 x 3 grid of coloured points, connected as in the main plot
legend_df <- expand.grid(
  `4Nmu` = factor(c(0.1, 1, 10), levels = c(0.1, 1, 10)),
  `4Nm`  = factor(c(0.1, 1, 10), levels = c(10, 1, 0.1)),  # top=10, bottom=0.1
  stringsAsFactors = FALSE
) %>%
  mutate(col_key = paste0(as.character(`4Nmu`), "_",
                          as.character(`4Nm`)))

p_legend <- ggplot(legend_df, aes(x = `4Nmu`, y = `4Nm`, color = col_key)) +
  geom_line(aes(group = `4Nm`),  color = "gray40", linewidth = 0.4) +
  geom_line(aes(group = `4Nmu`), color = "gray40", linewidth = 0.4) +
  geom_point(size = 4, shape = 16) +
  scale_color_manual(values = col_map) +
  scale_x_discrete(labels = c("0.1", "1", "10")) +
  scale_y_discrete(limits = rev(levels(legend_df$`4Nm`)),
                   labels = c("0.1", "1", "10")) +
  labs(
    x     = expression(4*N*mu),
    y     = expression(4*N*m),
    title = "Legend"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "none",
    aspect.ratio    = 1,
    plot.title      = element_text(hjust = 0.5, size = 9, face = "bold"),
    axis.text       = element_text(size = 8),
    panel.border    = element_rect(fill = NA, color = "black",
                                   linewidth = 0.5),
    axis.line       = element_blank()
  )

# wrap_elements() keeps the legend together with its title, centred next to the main plot
fig6 <- p_main + wrap_elements(full = p_legend) + plot_layout(widths = c(3, 1))
ggsave(file.path(dir_output, "Figure6_simulation_means.pdf"), fig6, width = 6, height = 4.2)
