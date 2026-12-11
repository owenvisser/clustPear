# =============================================================================
# Weight Tests
# =============================================================================

library(testthat)
source("R/validation.R")
source("R/weights.R")

# Baseline data
x <- c(1, 1, 2, 1, 2)
y <- c(1, 1, 2, 2, 1)
id <- c("A", "A", "A", "B", "B")

data <- validateInput(x, y, id)

options <- list(
  method = "ER",
  D_X = 2,
  D_Y = 2,
  K_X = 1,
  K_Y = 1
)

# =============================================================================
# Cluster Weights
# =============================================================================

test_that("CW weights match theoretical values", {
  expected <- c(1 / 3, 1 / 3, 1 / 3, 1 / 2, 1 / 2)

  expect_equal(weightsCW(data$id), expected)
})

test_that("CW weights sum to one within each cluster", {
  W <- weightsCW(data$id)

  expect_equal(
    unname(tapply(W, data$id, sum)),
    array(c(1, 1))
  )
})

# =============================================================================
# Observed Pair Weights
# =============================================================================

test_that("OPW weights match theoretical values", {
  expected <- matrix(c(1 / 4, 1 / 4, 1 / 2, 1 / 2, 1 / 2), ncol = 1)

  expect_equal(weightsOPW(data, options), expected)
})

test_that("OPW weights have correct dimensions", {
  W <- weightsOPW(data, options)

  expect_equal(dim(W), c(5L, 1L))
})

test_that("OPW weights sum to one within each cluster", {
  W <- weightsOPW(data, options)

  expect_equal(
    unname(rowsum(W, data$id)),
    matrix(c(1, 1), ncol = 1)
  )
})
