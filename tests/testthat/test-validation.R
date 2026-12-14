# =============================================================================
# Input Validation Tests
# =============================================================================

library(testthat)

# Valid baseline data
x <- c(1, 2, 3, 4, 5, 6)
y <- c(3, 5, 2, 6, 4, 8)
id <- c("A", "A", "B", "B", "C", "C")

# =============================================================================
# validateInput
# =============================================================================

test_that("Valid inputs are accepted", {
  result <- validateInput(x, y, id)

  expect_equal(result$x, x)
  expect_equal(result$y, y)
  expect_equal(result$id, factor(id))
})

test_that("Non-numeric variables are rejected", {
  expect_error(
    validateInput(as.character(x), y, id),
    "x must be a numeric vector."
  )

  expect_error(
    validateInput(x, as.character(y), id),
    "y must be a numeric vector."
  )
})

test_that("Non-vector inputs are rejected", {
  expect_error(
    validateInput(as.matrix(x), y, id),
    "x must be a numeric vector."
  )

  expect_error(
    validateInput(x, as.matrix(y), id),
    "y must be a numeric vector."
  )

  expect_error(
    validateInput(x, y, as.matrix(id)),
    "id must be a vector."
  )
})

test_that("Empty inputs are rejected", {
  expect_error(
    validateInput(numeric(0), numeric(0), character(0)),
    "inputs cannot be empty."
  )
})

test_that("Unequal input lengths are rejected", {
  expect_error(
    validateInput(x[-1], y, id),
    "must have equal lengths."
  )

  expect_error(
    validateInput(x, y[-1], id),
    "must have equal lengths."
  )

  expect_error(
    validateInput(x, y, id[-1]),
    "must have equal lengths."
  )
})

test_that("Missing values are rejected", {
  expect_error(
    validateInput(replace(x, 2, NA), y, id),
    "x contains missing values."
  )

  expect_error(
    validateInput(x, replace(y, 2, NA), id),
    "y contains missing values."
  )

  expect_error(
    validateInput(x, y, replace(id, 2, NA)),
    "id contains missing values."
  )
})

test_that("Infinite values are rejected", {
  expect_error(
    validateInput(replace(x, 2, Inf), y, id),
    "x contains infinite values."
  )

  expect_error(
    validateInput(x, replace(y, 2, -Inf), id),
    "y contains infinite values."
  )
})

test_that("Constant variables are rejected", {
  expect_error(
    validateInput(rep(1, length(x)), y, id),
    "x must contain at least two distinct values."
  )

  expect_error(
    validateInput(x, rep(1, length(y)), id),
    "y must contain at least two distinct values."
  )
})

test_that("Clusters with fewer than two observations are rejected", {
  id_bad <- c("A", "A", "B", "C", "C", "C")

  expect_error(
    validateInput(x, y, id_bad),
    "Each cluster must contain at least two observations."
  )
})

test_that("Cluster identifiers are standardized correctly", {
  expect_equal(
    validateInput(x, y, c(1, 1, 2, 2, 3, 3))$id,
    factor(c(1, 1, 2, 2, 3, 3))
  )

  id_unused <- factor(id, levels = c("A", "B", "C", "D"))

  expect_equal(validateInput(x, y, id_unused)$id, factor(id))
})

# =============================================================================
# validateOptions
# =============================================================================

test_that("Valid computational options are accepted", {
  result <- validateOptions(c("NW", "CW", "OPW"), "ER", 10, 10, 10000)

  expect_equal(result, list(
    weights = c("NW", "CW", "OPW"),
    method = "ER",
    K_X = 10,
    K_Y = 10,
    max_ER = 10000
  ))

  expect_no_error(validateOptions("OPW", "EQ", 2, 2, 10000))
})

test_that("Invalid weighting methods are rejected", {
  expect_error(
    validateOptions("invalid", "ER", 10, 10, 10000),
    "weights must contain"
  )

  expect_error(
    validateOptions(character(0), "ER", 10, 10, 10000),
    "weights must contain"
  )

  expect_error(
    validateOptions(c("CW", "invalid"), "ER", 10, 10, 10000),
    "weights must contain"
  )
})

test_that("Invalid OPW methods are rejected", {
  expect_error(
    validateOptions("OPW", "invalid", 10, 10, 10000),
    "method must be ER or EQ, or both."
  )

  expect_error(
    validateOptions("OPW", c("ER", "invalid"), 10, 10, 10000),
    "method must be ER or EQ, or both."
  )

  expect_error(validateOptions("OPW", character(0), 10, 10, 10000),
    "method must be ER or EQ, or both.")
  expect_error(validateOptions("OPW", c("ER", NA_character_), 10, 10, 10000),
    "method must be ER or EQ, or both.")
  expect_error(validateOptions("OPW", matrix("ER"), 10, 10, 10000),
    "method must be ER or EQ, or both.")
})

test_that("Invalid K_X values are rejected", {
  expect_error(
    validateOptions("OPW", "EQ", 1, 10, 10000),
    "K_X must be an integer of at least 2."
  )

  expect_error(
    validateOptions("OPW", "EQ", 2.5, 10, 10000),
    "K_X must be an integer of at least 2."
  )

  expect_error(
    validateOptions("OPW", "EQ", NA_real_, 10, 10000),
    "K_X must be an integer of at least 2."
  )
})

test_that("Invalid K_Y values are rejected", {
  expect_error(
    validateOptions("OPW", "EQ", 10, 1, 10000),
    "K_Y must be an integer of at least 2."
  )

  expect_error(
    validateOptions("OPW", "EQ", 10, 2.5, 10000),
    "K_Y must be an integer of at least 2."
  )

  expect_error(
    validateOptions("OPW", "EQ", 10, NA_real_, 10000),
    "K_Y must be an integer of at least 2."
  )
})

test_that("Invalid max_ER values are rejected", {
  expect_error(
    validateOptions("OPW", "ER", 10, 10, 0),
    "max_ER must be a positive integer."
  )

  expect_error(
    validateOptions("OPW", "ER", 10, 10, 2.5),
    "max_ER must be a positive integer."
  )

  expect_error(
    validateOptions("OPW", "ER", 10, 10, Inf),
    "max_ER must be a positive integer."
  )
})


# =============================================================================
# validateWeights
# =============================================================================

data <- validateInput(x, y, id)
sw <- c(1, 1, 2, 2, 3, 3)

test_that("Valid survey weights are accepted", {
  expect_equal(validateWeights(sw, data), sw)
  expect_null(validateWeights(NULL, data))
})

test_that("Non-numeric survey weights are rejected", {
  expect_error(validateWeights(as.character(sw), data),
    "survey_weights must be a numeric vector.")
})

test_that("Non-vector survey weights are rejected", {
  expect_error(validateWeights(as.matrix(sw), data),
    "survey_weights must be a numeric vector.")
})

test_that("Incorrect survey weight lengths are rejected", {
  expect_error(validateWeights(sw[-1], data),
    "survey_weights must have one weight per observation.")

  expect_error(validateWeights(numeric(0), data),
    "survey_weights must have one weight per observation.")
})

test_that("Non-finite survey weights are rejected", {
  expect_error(validateWeights(replace(sw, 2, NA), data),
    "survey_weights must contain only finite values.")

  expect_error(validateWeights(replace(sw, 2, NaN), data),
    "survey_weights must contain only finite values.")

  expect_error(validateWeights(replace(sw, 2, Inf), data),
    "survey_weights must contain only finite values.")
})

test_that("Non-positive survey weights are rejected", {
  expect_error(validateWeights(replace(sw, 2, 0), data),
    "survey_weights must be strictly positive.")

  expect_error(validateWeights(replace(sw, 2, -1), data),
    "survey_weights must be strictly positive.")
})


test_that("Both OPW methods are accepted and duplicates are removed", {
  result <- validateOptions("OPW", c("ER", "EQ"), 10, 10, 10000)
  expect_equal(result$method, c("ER", "EQ"))
  result <- validateOptions("OPW", c("ER", "ER", "EQ"), 10, 10, 10000)
  expect_equal(result$method, c("ER", "EQ"))
})
