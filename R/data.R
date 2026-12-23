#' Allele frequencies of the yellow-bellied toad (Pröhl et al. 2021)
#'
#' Allele frequencies at 10 microsatellite loci in 47 subpopulations of
#' *Bombina variegata*, computed from the genotypes in [toad_genotypes].
#'
#' @format ## `Toad_microsat_freq`
#' A named list of 10 matrices, one per locus (`locus_5F`, `locus_B13`, ...), with
#' 47 rows (subpopulations) and one column per allele (fragment length in base pairs).
#' Each row sums to 1.
#' @source Pröhl et al. (2021) Conservation Genetics 22:513--529, \doi{10.1007/s10592-021-01350-5}
"Toad_microsat_freq"

#' Microsatellite genotypes of the yellow-bellied toad (Pröhl et al. 2021)
#'
#' Genotypes of individual *Bombina variegata* at 10 microsatellite loci,
#' in the format returned by [microsat_genotypes()].
#'
#' @format ## `toad_genotypes`
#' A data frame with 885 rows (individuals) and 22 columns:
#' \describe{
#'   \item{id}{Individual identifier}
#'   \item{pop}{Subpopulation (factor, 47 levels)}
#'   \item{columns 3--22}{Alleles at the 10 loci, two consecutive columns per locus
#'     (fragment length in base pairs, `NA` = missing). The first column of each
#'     pair is named after the locus.}
#' }
#' @source Pröhl et al. (2021) Conservation Genetics 22:513--529, \doi{10.1007/s10592-021-01350-5}
"toad_genotypes"

#' Subclonal fractions of somatic mutations in neuroendocrine tumors and their organoids
#'
#' Cancer cell fractions of somatic mutations in seven neuroendocrine tumors and the
#' organoids derived from them (seven of the ten experiments of Dayton et al. 2023),
#' estimated with DPClust from whole-genome sequencing data.
#' [ccf_prepare()] selects the mutations used to measure differentiation.
#'
#' @format ## `organoids_ccf_data`
#' A named list of 7 data frames, one per tumor, with one row per mutation. The columns
#' marked with * are matrices with one column per sample: the tumor, then one or two
#' organoid samples.
#' \describe{
#'   \item{chr, pos}{Chromosome and position of the mutation}
#'   \item{subclonal.fractions*}{Fraction of cancer cells that carry the mutation}
#'   \item{best.assignment.likelihoods, all.assignment.likelihoods}{Likelihoods of the
#'     assignment of the mutation to its cluster, and to each cluster (matrix)}
#'   \item{Cluster}{DPClust cluster of the mutation, or `"Uncertain"`}
#'   \item{DP*}{Read depth at the position of the mutation}
#'   \item{allSameCN}{Logical; not used by the package}
#'   \item{Clonal}{Whether the mutation is clonal: `"TRUE"`, `"FALSE"` or `"Uncertain"`}
#' }
#' @source Dayton et al. (2023) Cancer Cell 41:2083--2099, \doi{10.1016/j.ccell.2023.11.007}.
#'   The sequencing data are available under controlled access from the European
#'   Genome-phenome Archive (EGAS00001005752).
"organoids_ccf_data"
