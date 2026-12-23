test_that("sem is sd / sqrt(n) and ignores NAs", {
  expect_equal(sem(c(1, 2, 3, NA)), 1 / sqrt(3))
})

test_that("se_cluster equals sem with one value per locus", {
  x <- c(0.1, 0.5, 0.2, NA, 0.9)
  expect_equal(se_cluster(x, letters[1:5]), sem(x))
})

test_that("se_cluster weights loci by their number of values", {
  # locus a: 3 values, mean 0.2; locus b: 1 value, 0.6. Weights 3/4 and 1/4, overall mean 0.3:
  # sqrt(2/1 * (0.75^2 * 0.1^2 + 0.25^2 * 0.3^2)) = 0.15
  expect_equal(se_cluster(c(0.1, 0.2, 0.3, 0.6), c("a", "a", "a", "b")), 0.15)
})

test_that("se_cluster ignores loci without any value, also when unit is a factor", {
  value <- c(0.1, 0.2, 0.3, 0.6, NA)
  unit  <- factor(c("a", "a", "a", "b", "c"))
  expect_equal(se_cluster(value, unit), 0.15)
})

test_that("se_cluster stops if value and unit have different lengths", {
  expect_error(se_cluster(1:3, c("a", "b")))
})
