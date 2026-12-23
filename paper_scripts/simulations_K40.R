# Simulations of the two largest combinations: K = 40, 4Nmu = 10, with 4Nm = 0.1 and 1.
# Same method as simulations.R, in batches of 5 replicates run in parallel (about 1 hour with 4 workers).
# Each batch has its own seed and is saved, so the results are reproducible, and an interrupted run
# continues where it stopped when the script is run again.
# Writes paper_scripts/output/simulations/simulation_results_K40.csv
n_reps  <- 1000   # replicates per combination
batch   <- 5
workers <- 4      # each needs up to about 1 GB of memory

dir_batches <- "paper_scripts/output/simulations/batches_K40"
dir.create(dir_batches, recursive = TRUE, showWarnings = FALSE)

jobs <- expand.grid(batch = seq_len(n_reps / batch), M = c(0.1, 1))
jobs$seed <- jobs$batch + ifelse(jobs$M == 1, 10000, 0)
jobs$file <- file.path(dir_batches, sprintf("M%g_seed%d.rds", jobs$M, jobs$seed))

run_batch <- function(M, seed, file, batch) {
  source("paper_scripts/simulation_functions.R")
  set.seed(seed)
  df  <- simulate_combo(K = 40, theta = 10, M = M, n_reps = batch, n_sample = 100L)
  tmp <- paste0(file, ".tmp")   # renamed when complete, so an interrupted batch is never kept
  saveRDS(df, tmp)
  file.rename(tmp, file)
}

todo <- jobs[!file.exists(jobs$file), ]
cl <- parallel::makeCluster(workers)
tryCatch(
  for (chunk in split(todo, (seq_len(nrow(todo)) - 1) %/% (5 * workers))) {
    parallel::clusterMap(cl, run_batch, chunk$M, chunk$seed, chunk$file,
                         MoreArgs = list(batch = batch), .scheduling = "dynamic")
    cat(format(Sys.time(), "%H:%M"), "-", sum(file.exists(jobs$file)), "of", nrow(jobs), "batches done\n")
  },
  finally = parallel::stopCluster(cl)
)

results_K40 <- do.call(rbind, lapply(jobs$file, readRDS))
results_K40 <- results_K40[, c("K", "4Nmu", "4Nm", "HS", "HT", "FST", "GpST", "D", "M")]
stopifnot(nrow(results_K40) == 2 * n_reps, !anyNA(results_K40))
write.csv(results_K40, "paper_scripts/output/simulations/simulation_results_K40.csv", row.names = FALSE)
print(aggregate(cbind(FST, GpST, D, M) ~ `4Nm`, results_K40, mean))
