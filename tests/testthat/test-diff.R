fixed <- matrix(c(1, 1, 0, 0), 2)   # both populations fixed for the same allele (M = 1)

test_that("Diff returns NA for a fixed locus", {
  expect_true(all(is.na(Diff(fixed)$value)))
})

test_that("populations fixed for different alleles stay valid (FST = 1)", {
  d <- Diff(matrix(c(1, 0, 0, 1), 2))
  expect_equal(d$value[d$statistic == "FST"], 1)
})

test_that("Diff, diff_biallelic and pairwise_stats agree, including fixed loci", {
  set.seed(1)
  p   <- rbind(matrix(runif(20), 10), c(1, 1), c(0, 0))   # 10 random + 2 fixed loci, K = 2
  ref <- t(sapply(seq_len(nrow(p)), function(i) Diff(cbind(p[i, ], 1 - p[i, ]))$value))
  pw  <- sapply(seq_len(nrow(p)), function(i) {
    f <- cbind(p[i, ], 1 - p[i, ]); rownames(f) <- c("a", "b")
    pairwise_stats(list(f))$estimate[[1]]$value
  })
  expect_equal(unname(ref), unname(diff_biallelic(p, normalize = FALSE)))
  expect_equal(unname(ref), unname(t(pw)))
})

test_that("turn_diff_in_tibble drops fixed loci and compute_mean_stats still works", {
  l <- list(Diff(fixed), Diff(matrix(c(.8, .6, .2, .4), 2)))
  expect_equal(nrow(turn_diff_in_tibble(l)), 1)
  expect_false(is.na(compute_mean_stats(l, K = 2)$FST_mean))
})

test_that("boot_ccf rejects zero depth and CCF above 1", {
  d <- data.frame(a = c(.2, .5), b = c(.3, .4), da = c(20, 30), db = c(20, 30))
  bad_dp  <- transform(d, da = c(0, 30))
  bad_ccf <- transform(d, a = c(1.05, .5))
  expect_error(boot_ccf(bad_dp,  1:2, 3:4, B = 2), "DP must be > 0")
  expect_error(boot_ccf(bad_ccf, 1:2, 3:4, B = 2), "DP must be > 0")
  expect_no_error(boot_ccf(d, 1:2, 3:4, B = 2))
})

test_that("boot_ccf works with a single locus", {
  d <- data.frame(a = .2, b = .5, da = 20, db = 30)
  res <- boot_ccf(d, 1:2, 3:4, B = 5)
  expect_equal(res$mean$value, res$estimate$value)
})

test_that("boot_stat mean matches pairwise_stats mean for one toad pair", {
  g  <- toad_genotypes[toad_genotypes$pop %in% c("WUN", "LIE"), ]
  bs <- suppressMessages(boot_stat(g, Diff, B = 5))$mean
  pw <- pairwise_stats(microsat_freq(toad_genotypes))$mean
  pw <- pw[pw$pop1 == "WUN" & pw$pop2 == "LIE", ]
  expect_equal(bs$value, pw$value)
})
