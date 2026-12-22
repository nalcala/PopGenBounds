# Toad data: descriptive checks behind Fig. 7, Fig. S3 and Table S1 (not a paper figure).
# Sample sizes per population, and for each locus: number of alleles, global M, number of
# monomorphic populations and of population pairs with M = 1 (excluded from the pairwise analyses).
source("paper_scripts/helpers.R")

# ---- individuals per population ----
n_per_pop <- table(toad_genotypes$pop)
print(n_per_pop)
cat("median individuals per population:", median(n_per_pop), "\n\n")

# ---- per-locus summary ----
freq <- microsat_freq(toad_genotypes)
pw   <- pairwise_stats(freq)

locus_summary <- data.frame(
  locus      = names(freq),
  n_alleles  = sapply(freq, ncol),
  M_global   = sapply(freq, function(f) max(colMeans(f))),                     # M over all 47 populations
  mono_pops  = sapply(freq, function(f) sum(apply(f, 1, max) >= 1 - 1e-12)),   # populations fixed for one allele
  mono_pairs = sapply(pw$estimate, function(d) sum(is.na(d$value[d$statistic == "FST"]))),  # pairs with M = 1
  row.names  = NULL)
print(locus_summary)
cat("pairs with M = 1, all loci:", sum(locus_summary$mono_pairs), "\n")
