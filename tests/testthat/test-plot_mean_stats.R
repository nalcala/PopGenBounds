test_that("plot_mean_stats gives raw and normalized lines different, non-missing linetypes", {
  s <- function(x) list(FST_mean = x, GST_mean = x + .1, D_mean = x + .2,
                        FST_norm_mean = x + .3, GST_norm_mean = x + .4, D_norm_mean = x + .5)
  g <- plot_mean_stats(list(A = s(.1), B = s(.2)), c("A", "B"))
  lt <- ggplot2::ggplot_build(g)$data[[1]]$linetype

  expect_false(anyNA(lt))
  expect_length(unique(lt), 2)
})
