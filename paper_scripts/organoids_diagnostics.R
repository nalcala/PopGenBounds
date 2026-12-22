# Organoid data: descriptive checks behind Figs. 4, 8, S4, S5 and Table S2 (not a paper figure).
# For each experiment: data checks on the loci kept by ccf_prepare(), and sequencing depth (DP),
# which sets the width of the read-resampling bootstrap intervals (CCF* = Binomial(DP, CCF) / DP).
source("paper_scripts/helpers.R")

prep <- lapply(organoids_ccf_data, ccf_prepare)

# ---- data checks ----
checks <- do.call(rbind, lapply(names(prep), function(e) {
  p <- prep[[e]]
  data.frame(experiment     = e,
             K              = p$K,
             n_loci         = nrow(p$data),
             max_CCF        = max(as.matrix(p$data[p$ccf_cols])),
             duplicated     = sum(duplicated(p$data[c("chr", "pos")])),   # same mutation twice
             missing_CCF    = sum(is.na(p$data[p$ccf_cols])),
             missing_DP     = sum(is.na(p$data[p$dp_cols])))
}))
print(checks)

# ---- sequencing depth, per experiment and sample ----
depth <- do.call(rbind, lapply(names(prep), function(e) {
  DP <- as.matrix(prep[[e]]$data[prep[[e]]$dp_cols])
  data.frame(experiment = e,
             sample     = sub("^DP\\.", "", colnames(DP)),
             n_loci     = nrow(DP),
             DP_min     = apply(DP, 2, min),
             DP_median  = apply(DP, 2, median),
             DP_mean    = round(apply(DP, 2, mean), 1),
             DP_mad     = round(apply(DP, 2, mad), 1),
             DP_max     = apply(DP, 2, max),
             row.names  = NULL)
}))
print(depth)

# ---- sequencing depth, all loci and samples ----
all_DP <- unlist(lapply(prep, function(p) as.matrix(p$data[p$dp_cols])), use.names = FALSE)
print(round(c(n = length(all_DP), min = min(all_DP), median = median(all_DP), mean = mean(all_DP),
              sd = sd(all_DP), mad = mad(all_DP), max = max(all_DP)), 1))
