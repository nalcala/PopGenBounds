#' Swap two columns in a dataframe without changing other columns
#'
#' @param df A dataframe with at least two columns.
#' @param col1 Name of the first columns to swap.
#' @param col2 Name of the second column to swap.
#'
#' @returns A datafrme with specified two columns swapped.
#' @export
#'
#' @examples
#' # Create a sample data frame
#' df <- data.frame(A = 1:3, B = 4:6, C = 7:9)
#' # Swap columns B and C
#' swapped_df <- swap_columns(df, "B", "C")
swap_columns <- function(df, col1, col2) {
  cols <- colnames(df)
  idx1 <- which(cols == col1)
  idx2 <- which(cols == col2)
  cols[c(idx1, idx2)] <- cols[c(idx2, idx1)]
  df[, cols]
}

#' Transform a combined column in multiple separate columns
#'
#' If a dataframe column consist of two columns, replaces the combined column by the two separate columns.
#'
#' @param data_list A list of dataframes
#' @param idx Index of the column to replace
#' @importFrom tibble add_column
#' @importFrom rlang :=
#' @export
#'
#' @returns List of modified dataframes
unparse_columns <- function(data_list, idx=3){
  print("Subpopulations:")
  for (i in seq_along(data_list)){
    df <- data_list[[i]]

    subpop_names <- colnames(df[[idx]])
    print(subpop_names)

    # Insert each subclonal fraction column with a generalized name
    for (j in seq_along(subpop_names)) {
      name_j <- subpop_names[j]
      col_vector <- df$subclonal.fractions[, name_j]

      # Insert at position 2 + (j - 1) to keep the new columns adjacent
      df <- add_column(df, !!paste0("subclonal.fractions.", name_j) := col_vector, .after = 1 + j)
    }

    df$subclonal.fractions <- NULL

    # Reassign back to the list
    data_list[[i]] <- df
  }
  return(data_list)
}
