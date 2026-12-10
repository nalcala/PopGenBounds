#' Plots mean values of FST, G'ST and D and their normalised mean values for a given list of samples.
#'
#' @param mean_stats_list A list of named list containing six numeric values:
#' \describe{
#'   \item{FST_mean}{Mean raw FST value across loci}
#'   \item{GST_mean}{Mean raw G'ST value across loci}
#'   \item{D_mean}{Mean raw Jost's D value across loci}
#'   \item{FST_norm_mean}{Mean normalized FST value across loci}
#'   \item{GST_norm_mean}{Mean normalized G'ST value across loci}
#'   \item{D_norm_mean}{Mean normalized Jost's D value across loci}
#' }
#' @param sample_order Order for samples to be plotted
#' Each named list corresponds to a different data sample.
#'
#' @returns A ggplot object
#' @importFrom dplyr bind_rows select
#' @importFrom tibble as_tibble
#' @importFrom tidyr pivot_longer
#' @export
#'
plot_mean_stats_sep <- function(mean_stats_list, sample_order){
  mean_stats_df <- bind_rows(lapply(mean_stats_list, as_tibble), .id = "Sample")
  #sample_order <- c("LNET6T", "SINET8M", "SINET9M", "LNET10T", "LCNEC3T", "LCNEC4T", "PANEC1T")
  mean_stats_df$Sample <- factor(mean_stats_df$Sample, levels = sample_order)

  # Step 1: Reshape to long format
  mean_stats_long <- mean_stats_df %>%
    select(Sample, FST_mean, GST_mean, D_mean) %>%
    pivot_longer(cols = -Sample, names_to = "Statistic", values_to = "Value")

  mean_norm_stats_long <- mean_stats_df %>%
    select(Sample, FST_norm_mean, GST_norm_mean, D_norm_mean) %>%
    pivot_longer(cols = -Sample, names_to = "Statistic", values_to = "Value")

  # Define the order of metrics as you want them in the legend
  metric_order <- c("FST_mean", "GST_mean", "D_mean")
  metric_norm_order <- c("FST_norm_mean", "GST_norm_mean", "D_norm_mean")

  # Set factor levels to control legend order
  mean_stats_long$Statistic <- factor(mean_stats_long$Statistic, levels = metric_order)
  mean_norm_stats_long$Statistic <- factor(mean_norm_stats_long$Statistic, levels = metric_norm_order)

  # Step 2: Plot
  g1 <- ggplot(mean_stats_long, aes(x = Sample, y = Value, color = Statistic, group = Statistic)) +
    geom_point(size = 2) +
    geom_line(size = 1) +
    theme_bw() +
    labs(title = "",
         x = "", y = "Mean Value") +
    theme(
      plot.title = element_text(size = 18),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.title = element_text(face = "bold"),  # Make legend title bold
      legend.text = element_text(size = 11)
      ) +
    scale_color_manual(
      values = c(
        "FST_mean" = "#C93842",
        "GST_mean" = "#2678B3",
        "D_mean" = "#65A856"
      ),
      labels = c(
        expression(italic(F[ST])),
        expression(italic(G*"'"[ST])),
        expression(italic(D))
      )
    ) +
    ggtitle("(a)")

  g2 <- ggplot(mean_norm_stats_long, aes(x = Sample, y = Value, color = Statistic, group = Statistic)) +
    geom_point(size = 2) +
    geom_line(size = 1) +
    theme_bw() +
    labs(title = "",
         x = "", y = "Mean Value") +
    theme(
      plot.title = element_text(size = 18),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.title = element_text(face = "bold"),  # Make legend title bold
      legend.text = element_text(size = 11)
    ) +
    scale_color_manual(
      values = c(
        "FST_norm_mean" = "#C93842",
        "GST_norm_mean" = "#2678B3",
        "D_norm_mean" = "#65A856"
      ),
      labels = c(
        expression(italic(bar(F)[ST])),
        expression(italic(bar(G)*"'"[ST])),
        expression(italic(bar(D)))
      )
    ) +
  ggtitle("(b)")


  combined_plot <- (g1 + g2)
    #plot_annotation(
    #  tag_levels = 'a',           # Use lowercase letters
    #  tag_prefix = '(',           # Add opening bracket
    #  tag_suffix = ')',           # Add closing bracket
    #  theme = theme(
    #    plot.tag = element_text(size = 55),  # Increase font size
    #    plot.tag.position = c(0, 1)  # x=0 (left), y=1 (top), closer to plot
    #  )
    #)
  return(combined_plot)
}


#' Plot mean values of original and normalized differentiation statistics in provided samples.
#'
#' This function creates a single plot showing the mean values of \eqn{F_{ST}},
#' \eqn{G'_{ST}}, and Jost's \eqn{D}, along with their normalized counterparts,
#' for a given list of samples.
#'
#' @param mean_stats_list A list of named lists, each corresponding to a data sample,
#'   containing six numeric values:
#'   \describe{
#'     \item{FST_mean}{Mean raw \eqn{F_{ST}} value across loci}
#'     \item{GST_mean}{Mean raw \eqn{G'_{ST}} value across loci}
#'     \item{D_mean}{Mean raw Jost's \eqn{D} value across loci}
#'     \item{FST_norm_mean}{Mean normalized \eqn{F_{ST}} value across loci}
#'     \item{GST_norm_mean}{Mean normalized \eqn{G'_{ST}} value across loci}
#'     \item{D_norm_mean}{Mean normalized Jost's \eqn{D} value across loci}
#'   }
#' @param sample_order A vector specifying the order in which samples should be plotted.
#'
#' @return A \code{ggplot} object representing the comparison of
#' mean values of the differentiation statistics.
#' @importFrom dplyr mutate case_when
#' @export
plot_mean_stats <- function(mean_stats_list, sample_order){
  mean_stats_df <- bind_rows(lapply(mean_stats_list, as_tibble), .id = "Sample")
  #sample_order <- c("LNET6T", "SINET8M", "SINET9M", "LNET10T", "LCNEC3T", "LCNEC4T", "PANEC1T")
  mean_stats_df$Sample <- factor(mean_stats_df$Sample, levels = sample_order)

  # Step 1: Reshape to long format
  mean_stats_long_combined <- mean_stats_df %>%
    select(Sample, FST_mean, GST_mean, D_mean, FST_norm_mean, GST_norm_mean, D_norm_mean) %>%
    pivot_longer(cols = -Sample, names_to = "Statistic", values_to = "Value") %>%
    mutate(
      Metric = case_when(
        grepl("^FST", Statistic) ~ "FST",
        grepl("^GST", Statistic) ~ "GST",
        grepl("^D", Statistic)   ~ "D"
      ),
      Metric = factor(Metric, levels = c("FST", "GST", "D")),
      Normalized = ifelse(grepl("norm", Statistic), "YES", "NO")
    )
  print(head(mean_stats_long_combined))
  # Define the order of metrics as you want them in the legend
  #metric_order <- c("FST_mean", "GST_mean", "D_mean")
  #metric_norm_order <- c("FST_norm_mean", "GST_norm_mean", "D_norm_mean")

  # Set factor levels to control legend order
  #mean_stats_long$Statistic <- factor(mean_stats_long$Statistic, levels = metric_order)
  #mean_norm_stats_long$Statistic <- factor(mean_norm_stats_long$Statistic, levels = metric_norm_order)

  # Step 2: Plot
  g1 <- ggplot(mean_stats_long_combined, aes(x = Sample,
                                             y = Value,
                                             color = Metric,
                                             linetype = Normalized,
                                             group = interaction(Metric, Normalized))) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 3) +
    theme_bw() +
    labs(title = "",
         x = "",
         y = "Mean Value",
         linetype = "Normalized",
         color = "Statistic") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size=12, color="black"),
      axis.text.y = element_text(size = 11),
      legend.title = element_text(face = "bold"),  # Make legend title bold
      legend.text = element_text(size = 11)
    ) +
    scale_color_manual(
      values = c(
        "FST" = "#C93842",
        "GST" = "#2678B3",
        "D" = "#65A856"
      ),
      labels = c(
        expression(italic(F[ST])),
        expression(italic(G*"'"[ST])),
        expression(italic(D))
      )
    ) +
    scale_linetype_manual(values = c('YES' = "solid", 'NO' = "dotted"))


  return(g1)
}


