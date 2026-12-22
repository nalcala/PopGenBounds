# Setup for the organoid scripts: common setup plus per-locus statistics of each experiment.
source("paper_scripts/helpers.R")

# organoid experiments: column order and titles used in the paper
organoid_order  <- c("LNET6", "SINET8", "SINET9", "LNET10", "LCNEC3", "LCNEC4", "PANEC1")
organoid_titles <- c(LNET6 = "LNET6T", SINET8 = "SINET8M", SINET9 = "SINET9M", LNET10 = "LNET10T",
                     LCNEC3 = "LCNEC3T", LCNEC4 = "LCNEC4T", PANEC1 = "PANEC1T")

# per-locus statistics of each organoid experiment (matrix loci x M, FST, ..., D_norm) and its K
organoid_stats <- lapply(organoids_ccf_data, function(raw) {
  p <- ccf_prepare(raw)
  list(stats = diff_biallelic(as.matrix(p$data[p$ccf_cols])), K = p$K)
})

# mean and SEM over loci, one row per experiment and statistic
organoid_sem <- do.call(rbind, lapply(names(organoid_stats), function(e) {
  d <- organoid_stats[[e]]$stats  # wide matrix: loci x stats (M, FST, G'ST, D, FST_norm, G'ST_norm, D_norm)
  data.frame(experiment = e,  # experiment id
             statistic = colnames(d),  # stats names
             value = colMeans(d, na.rm = TRUE),  # means of each stats over loci
             SEM_loci = apply(d, 2, sem), # SEM over loci
             row.names = NULL)
}))
