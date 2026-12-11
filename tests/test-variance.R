# =============================================================================
# Variance Estimation Tests
# =============================================================================

library(testthat)
source("R/validation.R")
source("R/variance.R")

x <- c(1, 1, 2, 2)
y <- c(1, 2, 1, 2)
id <- c("A", "B", "B", "A")

data <- validateInput(x, y, id)

test_that("NW variance matches theoretical variance", {
  expect_equal(variancePearson(data, 1), 1)
})

test_that("Equal weights reproduce NW variance", {
  W <- rep(1, length(x))

  expect_equal(
    variancePearson(data, W),
    variancePearson(data, 1)
  )
})

test_that("Weighted variance matches theoretical variance", {
  W <- c(2, 1, 1, 2)

  expect_equal(variancePearson(data, W), 64/81)
})

test_that("OPW variance accounts for covariance between cuts", {
  W <- cbind(
    c(1, 1, 1, 1),
    c(2, 1, 1, 2)
  )

  expect_equal(variancePearson(data, W), 289/324)
})

test_that("Variance is invariant to weight scaling", {
  W <- c(2, 1, 1, 2)

  expect_equal(
    variancePearson(data, W),
    variancePearson(data, W * 10)
  )
})