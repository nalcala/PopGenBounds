# Simulations for Figs. 5, 6, S1 and S2.
# Slow and optional: the published replicates are saved in paper_scripts/results/simulation_results.csv.
# This script writes to paper_scripts/output/simulations/, so it never overwrites them.
# No random seed was set, so a rerun gives slightly different values.
#
# Coalescent simulation of allele frequencies under an island migration model,
# following the methodology of Alcala (2022).
#
# Uses phyclust::ms(), which bundles MS internally — no external binary needed.
# Install: install.packages("phyclust")
#
# phyclust::ms() returns the raw MS output as a character vector (one line per
# element). This script parses that vector directly.
#
# Model
# -----
#   K haploid subpopulations; symmetric island model.
#   Each unique haplotype is treated as a distinct allele
#   (infinitely-many-alleles approximation of the IMS output).
#
# Statistics
# ----------
#   FST   Nei's G_ST = (H_T - H_S) / H_T                        [Nei 1973]
#   G'ST  Hedrick's standardised measure = G_ST / G_ST_max       [Hedrick 2005]
#             G_ST_max = (K-1)(1-H_S) / (K-1+H_S)
#   D     Jost's differentiation = K/(K-1) x (H_T-H_S)/(1-H_S)  [Jost 2008]
#
# Output
# ------
#   ms_commands.txt          All MS commands (Supplementary File S1)
#   simulation_results.csv   One row per replicate
#   simulation_summary.csv   Mean +/- SD per parameter combination


# ─────────────────────────────────────────────────────────
# USER SETTINGS
# ─────────────────────────────────────────────────────────

K_VALUES     <- c(2, 6, 40)   # number of subpopulations
THETA_VALUES <- c(0.1, 1, 10) # scaled mutation rate  4Nmu
M_VALUES     <- c(0.1, 1, 10) # scaled migration rate 4Nm (total, MS convention)

N_REPS   <- 1000L  # replicates per parameter combination
N_SAMPLE <- 100L   # haploid sequences sampled per subpopulation

OUT_DIR     <- "paper_scripts/output/simulations"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_RESULTS <- file.path(OUT_DIR, "simulation_results.csv")
OUT_SUMMARY <- file.path(OUT_DIR, "simulation_summary.csv")
OUT_CMDS    <- file.path(OUT_DIR, "ms_commands.txt")


source("paper_scripts/simulation_functions.R")

write_ms_commands <- function(path = OUT_CMDS) {
  grid <- expand.grid(K = K_VALUES, theta = THETA_VALUES, M = M_VALUES)
  cmds <- with(grid, mapply(build_ms_command, K, theta, M))
  writeLines(c(
    "# MS commands for coalescent simulations",
    sprintf("# %d replicates, %d sequences per subpopulation", N_REPS, N_SAMPLE),
    "# Hudson (2002); island model; IMS output treated as IMA",
    "", cmds
  ), path)
  message(sprintf("MS commands written  -> %s", path))
}


# ─────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────

write_ms_commands()

param_grid <- expand.grid(K     = K_VALUES,
                           theta = THETA_VALUES,
                           M     = M_VALUES,
                           stringsAsFactors = FALSE)
n_combos <- nrow(param_grid)

cat(sprintf("\n%s\n %d parameter combinations x %d replicates x %d seq/subpop\n%s\n\n",
            strrep("-", 60), n_combos, N_REPS, N_SAMPLE, strrep("-", 60)))

all_results <- vector("list", n_combos)

for (idx in seq_len(n_combos)) {
  K     <- param_grid$K[idx]
  theta <- param_grid$theta[idx]
  M     <- param_grid$M[idx]

  cat(sprintf("[%2d/%d]  K=%2d  4Nmu=%.1f  4Nm=%.1f ...",
              idx, n_combos, K, theta, M))

  df <- tryCatch(
    simulate_combo(K, theta, M),
    error = function(e) {
      cat(sprintf("  FAILED - %s\n", conditionMessage(e)))
      NULL
    }
  )
  if (!is.null(df)) {
    all_results[[idx]] <- df
    cat(sprintf("  FST=%.4f  G'ST=%.4f  D=%.4f M=%.4f  (n=%d)\n",
                mean(df$FST), mean(df$GpST), mean(df$D), mean(df$M) , nrow(df)))
  }
}

results <- do.call(rbind, Filter(Negate(is.null), all_results))

if (is.null(results) || nrow(results) == 0L)
  stop("No results collected.")

results <- results[, c("K", "4Nmu", "4Nm", "HS", "HT", "FST", "GpST", "D","M")]

write.csv(results, OUT_RESULTS, row.names = FALSE)
cat(sprintf("\nDetailed results     -> %s  (%d rows)\n",
            OUT_RESULTS, nrow(results)))

# Summary: mean and SD per parameter combination
summary_df <- aggregate(
  cbind(FST, GpST, D) ~ K + `4Nmu` + `4Nm`,
  data = results,
  FUN  = function(x) c(mean = mean(x), sd = sd(x))
)
summary_flat <- do.call(data.frame, lapply(names(summary_df), function(nm) {
  col <- summary_df[[nm]]
  if (is.matrix(col))
    as.data.frame(setNames(as.data.frame(col), paste0(nm, c("_mean", "_sd"))))
  else
    setNames(data.frame(col), nm)
}))
summary_flat$n_reps <- aggregate(
  FST ~ K + `4Nmu` + `4Nm`, data = results, FUN = length)$FST

write.csv(summary_flat, OUT_SUMMARY, row.names = FALSE)
cat(sprintf("Summary table        -> %s\n", OUT_SUMMARY))
cat("\nDone.\n")
