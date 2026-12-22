# Toad bootstraps (used by Fig. S3 and Table S1): individuals resampled with replacement
# within each population, B = 1000. Takes several minutes.
# Writes paper_scripts/results/toad_bootstrap_B1000.rds
source("paper_scripts/helpers.R")

set.seed(2021)
global <- boot_stat(toad_genotypes, stat_fun = Diff, B = 1000, type = "percentile")   # K = 47

set.seed(2021)
pairwise <- boot_pairwise(toad_genotypes, B = 1000)                                 # K = 2, 1081 pairs

saveRDS(list(global = global, pairwise = pairwise), file.path(dir_results, "toad_bootstrap_B1000.rds"))
