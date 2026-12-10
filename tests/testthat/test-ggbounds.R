test_that("ggbounds(normalize = TRUE) plots statistic / bound and uses the *_norm CI rows", {
  M <- c(.6, .7, .9); FST <- c(.1, .2, .05)
  raw  <- ggbounds(M, FST, K = 2, density_colors = FALSE)[[1]]
  norm <- ggbounds(M, FST, K = 2, density_colors = FALSE, normalize = TRUE)[[1]]
  expect_equal(norm$data$y, FST / Fup(2, M))
  # normalised: no bound curve, but a mean label (default mean_label = normalize)
  expect_equal(length(norm$layers), length(raw$layers))
  expect_true(any(vapply(norm$layers, function(l) inherits(l$geom, "GeomLabel"), logical(1))))
  expect_false(any(vapply(raw$layers, function(l) inherits(l$geom, "GeomLabel"), logical(1))))

  ci <- data.frame(statistic   = c("M", "FST", "FST_norm"), value = c(.7, .12, .3),
                   value_lower = c(.65, .10, .25),          value_upper = c(.75, .14, .35))
  p <- ggbounds(M, FST, K = 2, density_colors = FALSE, normalize = TRUE, ci = ci,
                    mean_label = FALSE)[[1]]
  mean_pt <- Filter(function(d) nrow(d) == 1 && "y" %in% names(d) && !"yend" %in% names(d),
                    ggplot2::ggplot_build(p)$data)
  expect_equal(mean_pt[[1]]$y, .3)                            # mean point taken from the FST_norm row
})
