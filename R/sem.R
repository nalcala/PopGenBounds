#' Standard error of the mean over loci
#'
#' Precision of a mean statistic estimated from a finite number of loci.
#' Use `sem()` when there is one value per locus (e.g. [Diff()] on each locus, or
#' [diff_biallelic()]), and `se_cluster()` when there are several values per locus
#' (e.g. all pairs of populations from [pairwise_stats()]).
#'
#' Values at the same locus are not independent, so `sem()` applied to all
#' pairwise values gives a standard error that is much too small. `se_cluster()`
#' uses the loci as units: it is computed from the locus means, weighted by their
#' number of values, and is the standard error of the mean over all values. With
#' one value per locus it equals `sem()`.
#'
#' Both functions assume that loci are independent. With linked loci, or mutations
#' of the same subclone, the standard error is underestimated.
#'
#' @param x Numeric vector with one value per locus. `NA`s are ignored.
#' @param value Numeric vector with one or more values per locus. `NA`s are ignored.
#' @param unit Vector of the same length as `value`: the locus of each value.
#'
#' @return A single number, the standard error of the mean.
#' @export
#'
#' @examples
#' freq <- microsat_freq(toad_genotypes)
#'
#' # one value per locus (all populations together)
#' fst <- sapply(freq, function(f) Diff(f)$value[2])
#' sem(fst)
#'
#' # several values per locus (all pairs of populations)
#' pw <- pairwise_stats(freq[1:3])$estimate
#' pts <- do.call(rbind, lapply(names(pw), function(l) cbind(locus = l, pw[[l]])))
#' pts <- pts[pts$statistic == "FST", ]
#' se_cluster(pts$value, pts$locus)
sem <- function(x) {
  x <- x[!is.na(x)]
  stats::sd(x) / sqrt(length(x))
}

#' @rdname sem
#' @export
se_cluster <- function(value, unit) {
  stopifnot(length(value) == length(unit))
  ok  <- !is.na(value)
  value <- value[ok]
  unit <- factor(unit[ok])  # factor(): drops loci without any value
  n_u <- tapply(value, unit, length) # for each locus, counts the values (the non-missing pairs at that locus)
  m_u <- tapply(value, unit, mean)  # for each locus, takes the mean of the values
  w   <- n_u / sum(n_u)  # weight of each locus = its share of the points
  m <- sum(w * m_u) # overall mean
  U <- length(m_u) # number of loci
  sqrt(U / (U - 1) * sum(w^2 * (m_u - m)^2))
}
