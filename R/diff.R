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
