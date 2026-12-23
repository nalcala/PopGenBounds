# allele frequencies that reach the three bounds: floor(K * M) populations fixed for allele 1,
# one with the rest of its frequency, and private alleles elsewhere (M >= 1/K)
freq_at_bound <- function(K, M) {
  s <- K * M
  p1 <- c(rep(1, floor(s)), if (s %% 1 > 0) s %% 1)
  p1 <- c(p1, rep(0, K - length(p1)))
  cbind(p1, diag(1 - p1))
}

test_that("the bounds are reached by the maximising allele frequencies", {
  for (K in c(2, 3, 6)) for (M in c(1.25, 1.5, K - 0.25) / K) {
    d <- Diff(freq_at_bound(K, M))
    expect_equal(d$value, c(M, Fup(K, M), Gpup(K, M), Dup(K, M)))
  }
})

test_that("random allele frequencies never exceed the bounds", {
  set.seed(1)
  for (K in c(2, 5)) for (i in 1:100) {
    f <- matrix(rexp(K * 4)^3, K)
    v <- Diff(f / rowSums(f))$value
    expect_true(all(v[2:4] <= c(Fup(K, v[1]), Gpup(K, v[1]), Dup(K, v[1])) + 1e-9))
  }
})

test_that("known values: (1 - M) / M for FST with K = 2, and 1 when K * M is an integer", {
  M <- c(0.5, 0.6, 0.8, 0.95)
  expect_equal(Fup(2, M), (1 - M) / M)
  expect_equal(Fup(6, 1:5 / 6), rep(1, 5))
  expect_equal(Gpup(6, 1 / 6), 1)
  expect_equal(Dup(6, 1 / 6), 1)
})
