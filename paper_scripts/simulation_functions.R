# Functions that run MS and compute the statistics, used by simulations.R and simulations_K40.R.

# ─────────────────────────────────────────────────────────
# LOAD PHYCLUST
# ─────────────────────────────────────────────────────────

if (!requireNamespace("phyclust", quietly = TRUE))
  stop("Package 'phyclust' is not installed. Run: install.packages('phyclust')")

library(dplyr)
library(purrr)

# ─────────────────────────────────────────────────────────
# MS COMMAND OPTS / DOCUMENTATION
# ─────────────────────────────────────────────────────────

build_ms_opts <- function(K, theta, M,
                           n_sample = N_SAMPLE) {
  sprintf("-t %g -I %d %s %g",
          theta, K,
          paste(rep(n_sample, K), collapse = " "),
          M)
}

build_ms_command <- function(K, theta, M,
                              n_reps = N_REPS, n_sample = N_SAMPLE) {
  sprintf("ms %d %d %s",
          K * n_sample, n_reps,
          build_ms_opts(K, theta, M, n_sample))
}

# ─────────────────────────────────────────────────────────
# PARSE RAW MS OUTPUT (character vector, one element per line)
# ─────────────────────────────────────────────────────────

#' Parse the character vector returned by phyclust::ms() into per-replicate
#' allele frequency tables.
#'
#' phyclust::ms() returns the raw MS stdout as a character vector.
#' Each unique haplotype (row of the 0/1 matrix) is treated as a distinct allele.
#'
#' @param lines    character vector — raw MS output
#' @param K        integer — number of subpopulations
#' @param n_sample integer — sequences per subpopulation
#' @return list of replicates; each replicate is a list of K named numeric
#'         vectors  (haplotype_number -> relative_frequency)
parse_ms_output <- function(lines, K, n_sample = N_SAMPLE) {

  replicates <- list()
  i          <- 1L
  n          <- length(lines)

  while (i <= n) {

    # Advance to the next replicate delimiter "//"
    if (!startsWith(lines[i], "//")) { i <- i + 1L; next }
    i <- i + 1L

    # segsites line
    if (i > n || !startsWith(lines[i], "segsites:")) next
    n_seg <- as.integer(strsplit(trimws(lines[i]), "\\s+")[[1L]][2L])
    i     <- i + 1L

    if (n_seg == 0L) {
      # No mutations: every sequence carries the ancestral haplotype
      pop_freqs  <- replicate(K, c(anc = 1.0), simplify = FALSE)
      replicates <- c(replicates, list(pop_freqs))
      next
    }

    # positions line — discard
    if (i <= n && startsWith(lines[i], "positions:")) i <- i + 1L

    # Read K * n_sample haplotype sequences (lines of 0s and 1s)
    seqs <- trimws(lines[seq(i, min(n, i + K * n_sample - 1L))])
    seqs <- seqs[grepl("^[01]+$", seqs)]
    i    <- i + K * n_sample

    if (length(seqs) != K * n_sample) next   # incomplete replicate — skip

    # Number the haplotypes: the sequences are used as names, which R limits to 10,000 characters
    seqs <- as.character(match(seqs, unique(seqs)))

    # Allele frequencies within each subpopulation
    pop_freqs <- lapply(seq_len(K), function(k) {
      idx    <- ((k - 1L) * n_sample + 1L):(k * n_sample)
      chunk  <- seqs[idx]
      counts <- table(chunk)
      setNames(as.vector(counts) / length(chunk), names(counts))
    })

    replicates <- c(replicates, list(pop_freqs))
  }

  replicates
}


# ─────────────────────────────────────────────────────────
# POPULATION-GENETICS STATISTICS
# ─────────────────────────────────────────────────────────

expected_heterozygosities <- function(pop_freqs) {
  K <- length(pop_freqs)

  HS_k <- vapply(pop_freqs, function(pf)
    1.0 - sum(pf^2),
    numeric(1L))
  HS <- mean(HS_k)

  all_alleles <- unique(unlist(lapply(pop_freqs, names)))
  mean_freq   <- vapply(all_alleles, function(a)
    mean(vapply(pop_freqs,
                function(pf) if (a %in% names(pf)) pf[[a]] else 0.0,
                numeric(1L))),
    numeric(1L))

  HT <- 1.0 - sum(mean_freq^2)
  c(HS = HS, HT = HT)
}

compute_stats <- function(pop_freqs) {
  K  <- length(pop_freqs)
  h  <- expected_heterozygosities(pop_freqs)
  HS <- h["HS"]
  HT <- h["HT"]

  if (HT < 1e-15)
    return(c(HS = unname(HS), HT = unname(HT), FST = 0, GpST = 0, D = 0, M=0))

  FST <- max((HT - HS) / HT, 0.0)

  GST_max <- (K - 1) * (1 - HS) / (K - 1 + HS)
  GpST    <- FST / GST_max #, 1.0) else 0.0
  D       <- (K / (K - 1)) * (HT - HS) / (1 - HS) #, 1e-15), #min(max(
                       #0.0), 1.0)
    
  pop_freqs_mat =  reduce(pop_freqs,bind_rows)
  pop_freqs_mat[is.na(pop_freqs_mat)]=0
    
  M = max(colMeans(pop_freqs_mat))
  return( c(HS = unname(HS), HT = unname(HT), FST = FST, GpST = GpST, D = D,M = M) )
}


# ─────────────────────────────────────────────────────────
# SIMULATE ONE PARAMETER COMBINATION
# ─────────────────────────────────────────────────────────
simulate_combo <- function(K, theta, M,
                           n_reps   = N_REPS,
                           n_sample = N_SAMPLE) {
  
  # phyclust::ms() returns a character vector (raw MS stdout, one line per element).
  # Replicates with zero segregating sites (segsites = 0) yield no allele
  # frequency variation (HT ≈ 0) and are not informative.  We retry until we
  # have collected exactly n_reps replicates that have at least one segregating
  # site (HT > 0).
  
  valid_rows <- vector("list", 0L)
  n_valid    <- 0L
  
  while (n_valid < n_reps) {
    needed     <- n_reps - n_valid
    batch_size <- min(needed, 10L)   # small batches: the output is up to 65 MB per replicate
    
    lines <- phyclust::ms(nsam  = K * n_sample,
                nreps = batch_size,
                opts  = build_ms_opts(K, theta, M, n_sample))
    
    replicates <- parse_ms_output(lines, K, n_sample)
    
    stats_mat <- t(vapply(replicates, compute_stats, numeric(6L)))
    
    df_batch          <- as.data.frame(stats_mat)
    colnames(df_batch) <- c("HS", "HT", "FST", "GpST", "D", "M")
    
    # Keep only replicates with at least one segregating site (HT > 0)
    df_valid <- df_batch[df_batch$HT > 1e-15, , drop = FALSE]
    
    take <- min(nrow(df_valid), needed)
    if (take > 0L) {
      valid_rows <- c(valid_rows, list(df_valid[seq_len(take), , drop = FALSE]))
      n_valid    <- n_valid + take
    }
  }
  
  df        <- do.call(rbind, valid_rows)
  df$K      <- K
  df$`4Nmu` <- theta
  df$`4Nm`  <- M
  df
}
