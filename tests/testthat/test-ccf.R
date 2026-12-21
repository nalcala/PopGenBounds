test_that("ccf_prepare keeps only subclonal loci that are non-zero somewhere", {
  for (s in names(organoids_ccf_data)) {
    p <- ccf_prepare(organoids_ccf_data[[s]])
    P <- as.matrix(p$data[p$ccf_cols])
    expect_equal(p$K, ncol(organoids_ccf_data[[s]]$subclonal.fractions))
    expect_true(all(p$data$Clonal == "FALSE"))
    expect_true(all(rowSums(P) > 0))
    expect_true(all(p$dp_cols %in% names(p$data)))
  }
})

test_that("ccf_prepare works for any number of sub-populations", {
  raw <- data.frame(chr = 1:3, pos = 1:3, Clonal = c("FALSE", "FALSE", "TRUE"))
  raw$subclonal.fractions <- matrix(c(0, .2, .5,  0, 0, .5,  0, .1, .5,  0, 0, .5), 3,
                                    dimnames = list(NULL, paste0("s", 1:4)))
  raw$DP <- matrix(50, 3, 4, dimnames = list(NULL, paste0("s", 1:4)))
  p <- ccf_prepare(raw)
  expect_equal(p$K, 4)
  expect_equal(p$data$pos, 2)   # locus 1 all zero, locus 3 clonal
})
