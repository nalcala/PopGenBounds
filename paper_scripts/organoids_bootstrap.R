# Organoid bootstrap (used by Fig. S5 and Table S2): parametric resampling of sequencing
# reads, CCF* = Binomial(DP, CCF) / DP, B = 1000 per experiment. Takes several minutes.
# Writes paper_scripts/results/organoids_bootstrap_B1000.rds
source("paper_scripts/helpers.R")

prep <- lapply(organoids_ccf_data, ccf_prepare)

res_ccf <- lapply(names(prep), function(e) {
  message("== ", e)
  p <- prep[[e]]
  set.seed(2021)
  boot_ccf(p$data, ccf_cols = p$ccf_cols, dp_cols = p$dp_cols, B = 1000)
})
names(res_ccf) <- names(prep)

saveRDS(res_ccf, file.path(dir_results, "organoids_bootstrap_B1000.rds"))
