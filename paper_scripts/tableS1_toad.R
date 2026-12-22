# Table S1: toad bootstrap results (global K = 47 and pairwise K = 2), one sheet per table.
# Needs results/toad_bootstrap_B1000.rds (toad_bootstrap.R).
source("paper_scripts/helpers.R")
library(writexl)

boot  <- readRDS(file.path(dir_results, "toad_bootstrap_B1000.rds"))
res   <- boot$global
res_pw <- boot$pairwise
stats <- c("M", "FST", "G'ST", "D")

# long table (one row per statistic) -> one row per id, columns M, M_CI_lower, ..., D_CI_width
to_wide <- function(long, id_cols) {
  measures <- c("value", "value_lower", "value_upper", "value_bias", "value_corrected")
  keep <- intersect(c(id_cols, "statistic", measures), names(long))
  w <- reshape(as.data.frame(long[, keep]), idvar = id_cols, timevar = "statistic",
               direction = "wide")
  nm <- names(w)
  nm <- sub("^value_lower\\.(.*)$",     "\\1_CI_lower",  nm)
  nm <- sub("^value_upper\\.(.*)$",     "\\1_CI_upper",  nm)
  nm <- sub("^value_bias\\.(.*)$",      "\\1_bias",      nm)
  nm <- sub("^value_corrected\\.(.*)$", "\\1_corrected", nm)
  nm <- sub("^value\\.(.*)$",           "\\1",           nm)   # must come last
  names(w) <- nm
  for (s in unique(long$statistic)) {
    w[[paste0(s, "_CI_width")]] <- w[[paste0(s, "_CI_upper")]] - w[[paste0(s, "_CI_lower")]]
  }
  cols <- unlist(lapply(unique(long$statistic), function(s)
    paste0(s, c("", "_CI_lower", "_CI_upper", "_CI_width", "_bias", "_corrected"))))
  w <- w[c(id_cols, intersect(cols, names(w)))]          # each CI width next to its interval
  rownames(w) <- NULL
  w
}

# summary over rows of one statistic: values and interval widths
summarise_ci <- function(f, s) {
  w <- f$value_upper - f$value_lower
  data.frame(statistic       = s,
             value_min       = min(f$value, na.rm = TRUE),
             value_median    = median(f$value, na.rm = TRUE),
             value_max       = max(f$value, na.rm = TRUE),
             CI_width_median = median(w, na.rm = TRUE),
             CI_width_mean   = mean(w, na.rm = TRUE),
             CI_width_max    = max(w, na.rm = TRUE),
             median_bias     = median(f$value_bias, na.rm = TRUE))
}

# ---- global (K = 47) ----
gl <- do.call(rbind, lapply(names(res$estimate), function(l) cbind(locus = l, res$estimate[[l]])))
global_per_locus <- to_wide(gl, id_cols = "locus")

m <- as.data.frame(res$mean)
global_mean <- data.frame(
  K = 47, n_loci = length(res$estimate), statistic = m$statistic, value = m$value,
  CI_lower = m$value_lower, CI_upper = m$value_upper, CI_width = m$value_upper - m$value_lower,
  value_bias = m$value_bias, value_corrected = m$value_corrected,
  SEM_loci = unname(sapply(m$statistic, function(s) sem(gl$value[gl$statistic == s]))))

global_summary <- do.call(rbind, lapply(stats, function(s) summarise_ci(gl[gl$statistic == s, ], s)))

# ---- pairwise (K = 2) ----
pairwise_per_pair <- to_wide(res_pw$mean, id_cols = c("pop1", "pop2"))

pts <- do.call(rbind, lapply(names(res_pw$estimate), function(l) cbind(locus = l, res_pw$estimate[[l]])))

o <- as.data.frame(res_pw$overall)
pairwise_overall <- data.frame(
  K = 2, n_loci = length(res_pw$estimate), statistic = o$statistic, value = o$value,
  CI_lower = o$value_lower, CI_upper = o$value_upper, CI_width = o$value_upper - o$value_lower,
  value_bias = o$value_bias, value_corrected = o$value_corrected,
  SE_loci = unname(sapply(o$statistic, function(s) {
    f <- pts[pts$statistic == s, ]
    se_cluster(f$value, f$locus)
  })))

pair_summary <- do.call(rbind, lapply(stats, function(s) {
  t <- summarise_ci(res_pw$mean[res_pw$mean$statistic == s, ], s)
  names(t)[names(t) == "median_bias"] <- "bias_median"
  t
}))

pair_locus_summary <- do.call(rbind, lapply(stats, function(s) {
  f <- pts[pts$statistic == s & !is.na(pts$value), ]
  w <- f$value_upper - f$value_lower
  data.frame(statistic = s, n = nrow(f),
             value_min = min(f$value), value_median = median(f$value), value_max = max(f$value),
             median_ci_width = median(w, na.rm = TRUE), mean_ci_width = mean(w, na.rm = TRUE),
             max_ci_width = max(w, na.rm = TRUE), median_bias = median(f$value_bias, na.rm = TRUE))
}))

pairwise_per_locus <- to_wide(pts, id_cols = c("locus", "pop1", "pop2"))
pairwise_per_locus <- pairwise_per_locus[!is.na(pairwise_per_locus$M), ]   # monomorphic pairs excluded

# ---- export ----
readme <- data.frame(
  item = c("Method", "Interval", "value / <stat>", "CI_lower / CI_upper", "CI_width",
           "value_bias", "value_corrected", "SEM_loci / SE_loci", NA,
           "Sheets", "global_per_locus", "global_mean", "global_summary", "pairwise_mean_per_pair",
           "pairwise_mean_overall", "pairwise_per_locus_summary", "pairwise_mean_summary",
           "pairwise_per_locus"),
  description = c(
    "Bootstrap resampling individuals with replacement within each population; pair-locus combinations with M = 1 excluded in pairwise analyses",
    paste0(res$level * 100, "% ", res$type, " bootstrap interval (B = ", res$B, ")"),
    "Statistic computed on the original data (<stat> = M, FST, G'ST or D)",
    "Confidence limits",
    "CI_upper minus CI_lower",
    "Mean of bootstrap values minus value (estimated bias)",
    "value minus value_bias (bias-corrected estimate)",
    "Standard error of the mean across loci (variation among loci)",
    NA, NA,
    "Statistics and intervals for each locus, all 47 populations (K = 47)",
    "Mean over loci of each statistic, with interval computed from the mean within each replicate",
    "Summary over loci of values and per-locus interval widths for K=47",
    "Mean over loci of each statistic for each pair of populations (K = 2), with intervals",
    "Mean over all pairs and loci of each statistic, with intervals computed from the mean within each replicate",
    "Summary over all pair-locus combinations of values and per-locus interval widths",
    "Summary over all statistics and interval widths for pairs of subpopulations (K=2)",
    "Statistics and intervals for each locus and pair of populations (combinations with M = 1 excluded)"))

write_xlsx(list(README                     = readme,
                global_per_locus           = global_per_locus,
                global_mean                = global_mean,
                global_summary             = global_summary,
                pairwise_mean_per_pair     = pairwise_per_pair,
                pairwise_mean_overall      = pairwise_overall,
                pairwise_per_locus_summary = pair_locus_summary,
                pairwise_mean_summary      = pair_summary,
                pairwise_per_locus         = pairwise_per_locus),
           file.path(dir_output, "TableS1_toad_bootstrap.xlsx"))
