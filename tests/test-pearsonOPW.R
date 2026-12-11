# =============================================================================
# OPW Pearson Correlation Tests
# =============================================================================

library(testthat)
source("R/validation.R")
source("R/pearsonOPW.R")

# Baseline data
x <- c(1, 1, 2, 2)
y <- c(1, 2, 1, 2)
id <- c("A", "A", "B", "B")

data <- validateInput(x, y, id)

test_that("Equal weights reproduce ordinary Pearson correlation", {
  W <- matrix(1, nrow = 4, ncol = 1)

  expect_equal(pearsonOPW(data, W), cor(x, y))
})

test_that("Unequal weights produce the correct weighted correlation", {
  W <- matrix(c(2, 1, 1, 2), ncol = 1)

  expect_equal(pearsonOPW(data, W), 1/3)
})

test_that("Multiple weight columns are averaged correctly", {
  W <- cbind(
    c(1, 1, 1, 1),
    c(2, 1, 1, 2)
  )

  expect_equal(pearsonOPW(data, W), 1/6)
})

test_that("Correlation is invariant to weight scaling", {
  W <- matrix(c(2, 1, 1, 2), ncol = 1)

  expect_equal(pearsonOPW(data, W),
    pearsonOPW(data, W * 10))
})