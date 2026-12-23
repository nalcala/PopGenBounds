# Simulation results and their means, shared by Figs. 5, 6, S1 and S2.
source("paper_scripts/helpers.R")
library(dplyr)
library(tidyr)

results <- read.csv(file.path(dir_results, "simulation_results.csv"), check.names = FALSE)

# upper bounds, closed at M = 0 and M = 1
Ml <- seq(0.001, 1 - 0.001, 0.001)
bounds <- bind_rows(lapply(c(2, 6, 40), function(k) bind_rows(
  tibble(K = k, stat = "FST",  M = c(0, Ml, 1), y = c(0, Fup(k, Ml), 0)),
  tibble(K = k, stat = "GpST", M = c(0, Ml, 1), y = c(0, Gpup(k, Ml), 0)),
  tibble(K = k, stat = "D",    M = c(0, Ml, 1), y = c(0, Dup(k, Ml), 0)))))

# mean, SD and SEM over replicates, one row per K, 4Nmu, 4Nm and statistic
sum_df <- results %>%
  group_by(K, `4Nmu`, `4Nm`) %>%
  summarise(
    FST_mean  = mean(FST),  FST_sde  = sem(FST),  FST_sd  = sd(FST),
    GpST_mean = mean(GpST), GpST_sde = sem(GpST), GpST_sd = sd(GpST),
    D_mean    = mean(D),    D_sde    = sem(D),    D_sd    = sd(D),
    M_mean    = mean(M),    M_sde    = sem(M),    M_sd    = sd(M),
    .groups   = "drop"
  )

long_df <- sum_df %>%
  pivot_longer(
    cols          = matches("^(FST|GpST|D)_"),
    names_to      = c("stat", ".value"),
    names_pattern = "(.+)_(mean|sde|sd)"
  ) %>%
  rename(y = mean, y_sd = sd, y_sde = sde) %>%
  mutate(
    stat    = factor(stat, levels = c("FST", "GpST", "D")),
    col_key = paste0(`4Nmu`, "_", `4Nm`)
  )

theme_simulations <- theme_classic(base_size = 9) +
  theme(
    strip.background  = element_blank(),
    strip.placement   = "outside",
    strip.text        = element_text(size = 10),
    panel.border      = element_rect(fill = NA, color = "black", linewidth = 0.5),
    axis.line         = element_blank(),
    panel.spacing     = unit(0.35, "cm"),
    axis.text         = element_text(size = 7),
    axis.title        = element_text(size = 9)
  )
