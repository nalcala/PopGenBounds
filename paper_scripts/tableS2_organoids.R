# Table S2: organoid bootstrap results, one sheet per table.
# Needs results/organoids_bootstrap_B1000.rds (organoids_bootstrap.R).
source("paper_scripts/helpers_organoids.R")   # for organoid_order
library(writexl)

res_ccf <- readRDS(file.path(dir_results, "organoids_bootstrap_B1000.rds"))
prep    <- lapply(organoids_ccf_data, ccf_prepare)        # mutation ids (chr, pos, ...) of each locus
stats   <- c("M", "FST", "G'ST", "D")

# ---- per-locus values and intervals, all experiments ----
new_names <- c(value = "value", value_lower = "CI_lower", value_upper = "CI_upper",
               value_bias = "bias", value_corrected = "corrected")

per_locus_wide <- function(e) {
  est <- res_ccf[[e]]$estimate
  ids <- prep[[e]]$data
  id_cols <- intersect(c("chr", "pos", "Ref", "Alt"), names(ids))
  blocks <- lapply(stats, function(s) {               # one block of columns per statistic
    f <- est[est$statistic == s, ]
    f <- f[order(f$locus), intersect(names(new_names), names(f))]
    f <- cbind(f[c("value", "value_lower", "value_upper")], CI_width = f$value_upper - f$value_lower,
               f[c("value_bias", "value_corrected")])
    names(f) <- paste0(s, "_", c(new_names[1:3], "CI_width", new_names[4:5]))
    f
  })
  locus_ids <- sort(est$locus[est$statistic == stats[1]])
  cbind(experiment = e, K = prep[[e]]$K, ids[locus_ids, id_cols, drop = FALSE], do.call(cbind, blocks))
}
tab_per_locus <- do.call(rbind, lapply(organoid_order, per_locus_wide))
rownames(tab_per_locus) <- NULL

# ---- mean over loci, with its interval, per experiment ----
tab_mean <- do.call(rbind, lapply(organoid_order, function(e) {
  est <- res_ccf[[e]]$estimate
  m   <- res_ccf[[e]]$mean
  m   <- m[m$statistic %in% stats, ]                    # normalised statistics not reported
  data.frame(experiment = e, K = prep[[e]]$K,
             n_loci = sum(!is.na(est$value[est$statistic == "FST"])),
             statistic = m$statistic, value = m$value,
             CI_lower = m$value_lower, CI_upper = m$value_upper, CI_width = m$value_upper - m$value_lower,
             value_bias = m$value_bias, value_corrected = m$value_corrected,
             SEM_loci = unname(sapply(m$statistic, function(s) sem(est$value[est$statistic == s]))))
}))

# ---- summary of per-locus intervals, per experiment and statistic ----
tab_summary <- do.call(rbind, lapply(organoid_order, function(e) {
  est <- res_ccf[[e]]$estimate
  do.call(rbind, lapply(stats, function(s) {
    f <- est[est$statistic == s & !is.na(est$value), ]
    w <- f$value_upper - f$value_lower
    data.frame(experiment = e, K = prep[[e]]$K, statistic = s, n_loci = nrow(f),
               value_min = min(f$value), value_median = median(f$value), value_max = max(f$value),
               ci_width_median = median(w, na.rm = TRUE), ci_width_mean = mean(w, na.rm = TRUE),
               ci_width_max = max(w, na.rm = TRUE), bias_median = median(f$value_bias, na.rm = TRUE))
  }))
}))
rownames(tab_summary) <- NULL

# ---- export ----
r1 <- res_ccf[[1]]
tab_readme <- data.frame(
  item = c("Method", "Replicates", "Interval",
           "value", "value_lower / value_upper", "value_bias", "value_corrected", NA, NA,
           "Sheets", "per_locus", "mean_over_loci", "summary_per_experiment"),
  description = c(
    "Parametric bootstrap of sequencing read sampling: CCF* = Binomial(DP, CCF) / DP per locus and sample. Purity and copy number not modelled.",
    paste("B =", r1$B, "replicates per experiment"),
    paste0(r1$level * 100, "% ", r1$type, " bootstrap interval"),
    "Statistic computed on the original data",
    "Confidence limits",
    "Mean of bootstrap values minus value (estimated bias)",
    "value minus value_bias (bias-corrected estimate)",
    NA, NA, NA,
    "Statistics and intervals for each locus (subclonal mutation) and experiment",
    "Mean over loci for each statistic, with interval computed from the mean within each replicate",
    "Summary over loci of values and per-locus interval widths"))

write_xlsx(list(README                 = tab_readme,
                per_locus              = tab_per_locus,
                mean_over_loci         = tab_mean,
                summary_per_experiment = tab_summary),
           file.path(dir_output, "TableS2_organoids_bootstrap.xlsx"))
