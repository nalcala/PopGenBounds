test_that("ggfreqtable draws one tile per population and allele", {
  f <- rbind(P1 = c(a = 0.4, b = 0.6, c = 0), P2 = c(0, 0.5, 0.5))
  g <- ggplot2::ggplot_build(ggfreqtable(f))
  expect_equal(nrow(g$data[[1]]), length(f))
})
