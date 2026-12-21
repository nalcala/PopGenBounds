#' Computes differentiation statistics
#'
#' @param freqs An allele frequency matrix, where rows are populations and columns alleles. Fixed loci (M=1) return NA.
#'
#' @return A tibble with 4 rows (`M`, `FST`, `G'ST`, `D`) and columns `statistic`, `value`,
#'   `bound` (upper bound at this locus's M) and `bound_closeness` (value / bound);
#'   `bound` and `bound_closeness` are `NA` for the `M` row.
#' @export
#'
#' @examples
#' freqs <- matrix(c(1,0.5,0,0.5),nrow=2)
#' Diff(freqs)
Diff = function(freqs){
  if( !all(round(rowSums(freqs*100))==100) ){
    stop("Rows of freqs matrix do not sum to 1. Do rows correspond to populations and columns to alleles?")
  }

  K = nrow(freqs)
  M = max(colMeans(freqs))
  HS = mean(1-rowSums(freqs**2))
  HT = 1-sum(colMeans(freqs)**2)

  fixed = HT < 1e-12   # no variation (M = 1): statistics undefined
  FST  = if (fixed) NA_real_ else 1 - HS/HT
  GpST = if (fixed) NA_real_ else FST*(K-1+HS)/(K-1)/(1-HS)
  D    = if (fixed) NA_real_ else K/(K-1)*(HT-HS)/(1-HS)
  if (fixed) M = NA_real_

  # one tibble() call instead of several tibbles + joins: Diff is called once per locus
  st <- c(FST, GpST, D)
  bd <- c(Fup(K = K, M = M), Gpup(K = K, M = M), Dup(K = K, M = M))
  return(tibble::tibble(statistic       = c("M", "FST", "G'ST", "D"),
                        value           = c(M, st),
                        bound           = c(NA, bd),
                        bound_closeness = c(NA, st / bd)))
}


#' Differentiation statistics for biallelic loci (vectorised)
#'
#' Same formulas as [Diff()] applied to the matrix `cbind(p, 1 - p)` of each
#' locus, computed for all loci at once.
#'
#' @param P Matrix (loci x sub-populations) of frequencies of the first allele
#'   (e.g. subclonal fractions).
#' @param exclude_fixed If `TRUE` (default), loci without variation (mean
#'   frequency 0 or 1, i.e. M = 1) get `NA` for all statistics.
#' @param normalize If `TRUE` (default), also return each statistic divided by
#'   its upper bound at the locus's \eqn{M} (normalised statistics).
#'
#' @return Matrix with one row per locus and columns `M`, `FST`, `G'ST` and `D`;
#'   if `normalize = TRUE`, also `FST_norm`, `G'ST_norm` and `D_norm`, the
#'   statistics divided by their upper bounds ([Fup()], [Gpup()], [Dup()]) at
#'   the locus's \eqn{M}. Loci without variation (\eqn{M = 1}) are `NA` if
#'   `exclude_fixed = TRUE`.
#' @export
diff_biallelic <- function(P, exclude_fixed = TRUE, normalize = TRUE) {
  K    <- ncol(P)
  pbar <- rowMeans(P)
  HS   <- rowMeans(2 * P * (1 - P))          # = mean over sub-populations of 1 - p^2 - (1 - p)^2
  HT   <- 2 * pbar * (1 - pbar)              # = 1 - pbar^2 - (1 - pbar)^2
  M    <- pmax(pbar, 1 - pbar)               # = max(colMeans(cbind(p, 1 - p)))
  FST  <- ifelse(HT < 1e-12, 0, 1 - HS / HT)
  GpST <- FST * (K - 1 + HS) / (K - 1) / (1 - HS)
  D <- K / (K - 1) * (HT - HS) / (1 - HS)

  out <- cbind(M = M, FST = FST, "G'ST" = GpST, D = D)

  if (normalize){
    out <- cbind(out,
                 FST_norm    = FST  / Fup(K, M),       # value / upper bound at this locus's M
                 "G'ST_norm" = GpST / Gpup(K, M),
                 D_norm      = D    / Dup(K, M))
  }

  if (exclude_fixed) out[HT < 1e-12, ] <- NA
  out
}
