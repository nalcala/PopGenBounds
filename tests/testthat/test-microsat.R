raw <- data.frame(ID = 1:4, Pop = c("B", "B", "A", "A"), Year = 2020,
                  L1 = c(100, 100, 104, -9), L1b = c(100, 102, 104, -9),
                  L2 = c(200, 202, 200, 200), L2b = c(202, 202, 200, 200))

test_that("microsat_genotypes keeps the population order and turns the missing code into NA", {
  g <- microsat_genotypes(raw)
  expect_named(g, c("id", "pop", "L1", "L1b", "L2", "L2b"))
  expect_equal(levels(g$pop), c("B", "A"))
  expect_equal(g$L1, c(100, 100, 104, NA))
})

test_that("microsat_freq counts both gene copies and ignores missing alleles", {
  f <- microsat_freq(microsat_genotypes(raw))
  expect_named(f, c("L1", "L2"))
  expect_equal(unname(f$L1), rbind(c(0.75, 0.25, 0), c(0, 0, 1)))
  expect_equal(unname(f$L2), rbind(c(0.25, 0.75), c(1, 0)))
})

test_that("Toad_microsat_freq holds the frequencies of toad_genotypes", {
  f <- microsat_freq(toad_genotypes)
  for (i in seq_along(f)) {
    saved <- Toad_microsat_freq[[i]]
    expect_equal(unname(f[[i]][rownames(saved), colnames(saved)]), unname(saved))
  }
})
