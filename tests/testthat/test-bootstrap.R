geno <- droplevels(toad_genotypes[toad_genotypes$pop %in% levels(toad_genotypes$pop)[1:3], ])
freq <- microsat_freq(geno)

test_that("boot_indices resamples within populations and keeps their sizes", {
  set.seed(1)
  expect_equal(table(geno$pop[boot_indices(geno$pop)]), table(geno$pop))
})

test_that("pairwise_stats gives the values worked out by hand", {
  f <- rbind(P1 = c(0, 1, 0), P2 = c(0.2, 0.5, 0.3), P3 = c(1, 0, 0))
  v <- pairwise_stats(list(L = f))$estimate$L
  expect_equal(round(v$value[v$statistic == "FST"], 4), c(0.2346, 1, 0.4414))
  expect_equal(round(v$value[v$statistic == "G'ST"], 4), c(0.4453, 1, 0.8381))
  expect_equal(round(v$value[v$statistic == "D"], 4), c(0.2754, 1, 0.7101))
})

test_that("boot_stat reports the values of the original data and is reproducible with a seed", {
  set.seed(2); a <- boot_stat(geno, Diff, B = 10)
  set.seed(2); b <- boot_stat(geno, Diff, B = 10)
  expect_equal(a$estimate[[1]]$value, Diff(freq[[1]])$value)
  expect_identical(a$mean, b$mean)
})

test_that("boot_pairwise reports the values of pairwise_stats, with ordered intervals", {
  pw <- pairwise_stats(freq)
  set.seed(3); r <- boot_pairwise(geno, B = 10)
  expect_equal(r$mean$value, pw$mean$value)
  expect_equal(r$overall$value, pw$overall$value)
  expect_equal(r$estimate[[1]]$value, pw$estimate[[1]]$value)
  expect_true(all(r$mean$value_lower <= r$mean$value_upper))
  set.seed(3); r0 <- boot_pairwise(geno, B = 10, locus_ci = FALSE)
  expect_equal(r0$mean, r$mean)
  expect_false("value_lower" %in% names(r0$estimate[[1]]))
})

test_that("basic intervals mirror the percentile intervals around the estimate", {
  for (f in list(function(...) boot_stat(geno, Diff, ...), function(...) boot_pairwise(geno, ...))) {
    set.seed(4); p <- f(B = 10, type = "percentile")$mean
    set.seed(4); b <- f(B = 10, type = "basic")$mean
    expect_equal(b$value_lower, 2 * b$value - p$value_upper)
    expect_equal(b$value_bias, p$value_bias)
  }
})
