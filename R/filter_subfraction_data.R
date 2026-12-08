#' Filter subclonal fractions dataframe to exclude clonal mutations.
#'
#' Keep only subclonal mutations ("Clonal" = FALSE) and exclude loci with subfraction frequency = 0.
#'
#' @param df A dataframe with loci in rows and different metrics in columns.
#' @param K Number of subpopulations, K=2 by default.
#' @param filter_fixed bool value, defines whether to filter out loci with 0 frequencies in both subpopulations.
#'
#' @returns A dataframe containing only rows with "Clonal" = FALSE.
#' @export
#'
#' @examples
#' #' library(dplyr)
#' # Simulated example dataset
#' df <- tibble::tibble(
#'   chr = c("1", "1", "1"),
#'   pos = c(12345, 12346, 12347),
#'   sub.frac.Sample1 = c(0.2, 0, 0.5),
#'   sub.frac.Sample2 = c(0.3, 0, 0.5),
#'   Clonal = c("FALSE", "TRUE", "Uncertain")
#' )
#' filtered_data <- filter_clonal(df, K=2)
filter_clonal <- function(df, K=2, filter_fixed=T){
  cat("Initial data dimension: ", dim(df), "\n")
  # Include only subclonal loci
  data_subclonal <- subset(df, Clonal == "FALSE")
  cat("After filtering clonal loci: ", dim(data_subclonal), "\n")

  # Filter loci with 0 frequency in both subclones
  if (filter_fixed == T) {
    if (K == 2) {
      data_subclonal <- data_subclonal[!(data_subclonal[[3]] == 0 & data_subclonal[[4]] == 0),]
    }
    else if (K == 3) {
      data_subclonal <- data_subclonal[
        !(data_subclonal[[3]] == 0 & data_subclonal[[4]] == 0 & data_subclonal[[5]] == 0),]
    }

    cat("After filtering loci with no mutations: ", dim(data_subclonal), "\n")

  # Count the number of loci with fixed alleles
  if (K == 2) {
    cat("Loci having at least one fixed subpop", sum(data_subclonal[[3]] == 0 |
                                                       data_subclonal[[4]] == 0),
        "\n\n")
  }

  else if (K == 3) {
    cat("Loci having at least one fixed subpop", sum(data_subclonal[[3]] == 0 |
                                                       data_subclonal[[4]] == 0 |
                                                       data_subclonal[[5]] == 0), "\n\n")
    }
  }

  return(data_subclonal)
}
