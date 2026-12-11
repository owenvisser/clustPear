# =============================================================================
# Core Function Tests
# =============================================================================

library(testthat)
source("R/validation.R")
source("R/weights.R")
source("R/pearsonOPW.R")
source("R/core.R")

# Baseline data
x <- c(1, 1, 2, 1, 2)
y <- c(1, 1, 2, 2, 1)
id <- c("A", "A", "A", "B", "B")

# Test all weighting methods
test_that("clustPear returns correct correlation estimates", {
  result <- clustPear(x, y, id)

  expect_equal(result$correlation["NW"], c(NW = 1/6))
  expect_equal(result$correlation["CW"], c(CW = -1/35))
  expect_equal(result$correlation["OPW"], c(OPW = 0))
})

# Test individual weight selections
test_that("clustPear calculates only requested methods", {
  result <- clustPear(x, y, id, weights = "CW")

  expect_equal(names(result$weights), "CW")
  expect_equal(names(result$correlation), "CW")
})

# Test returned weights
test_that("clustPear returns correct weights", {
  result <- clustPear(x, y, id)

  expect_equal(result$weights$NW, 1)
  expect_equal(result$weights$CW, c(1/3, 1/3, 1/3, 1/2, 1/2))
  expect_equal(result$weights$OPW,
    matrix(c(1/4, 1/4, 1/2, 1/2, 1/2), ncol = 1))
})

# Test ER and EQ equivalence at maximum grid size
test_that("EQ reproduces ER when all cuts are selected", {
  er <- clustPear(x, y, id, method = "ER")
  eq <- clustPear(x, y, id, method = "EQ", K_X = 2, K_Y = 2)

  expect_equal(er$correlation, eq$correlation)
  expect_equal(er$weights, eq$weights)
})

# Test automatic ER fallback
test_that("ER switches to EQ when max_ER is exceeded", {
  x2 <- c(1, 2, 3, 4, 5)
  y2 <- c(5, 3, 4, 1, 2)

  expect_warning(
    result <- clustPear(x2, y2, id, max_ER = 2),
    "ER exceeds max_ER. Switching to EQ."
  )

  expect_equal(result$options$method, "EQ")
})


test_that("EQ reproduces ER with multiple distinct cuts", {
  x <- c(1, 2, 3, 4, 2, 3, 5)
  y <- c(2, 4, 1, 3, 2, 4, 1)
  id <- c("A", "A", "A", "A", "B", "B", "B")

  er <- clustPear(x, y, id, weights = "OPW", method = "ER")

  eq <- clustPear(x, y, id, weights = "OPW", method = "EQ",
    K_X = 5, K_Y = 4)

  # Check number of selected cuts
  expect_equal(eq$options$K_X, 4)
  expect_equal(eq$options$K_Y, 3)

  # Check weight matrix dimensions
  expect_equal(dim(eq$weights$OPW), c(7L, 12L))

  # Check identical weights and correlations
  expect_equal(er$weights$OPW, eq$weights$OPW)
  expect_equal(er$correlation, eq$correlation)
})