# =============================================================================
# Input Validation Tests
# =============================================================================

x <- c(1, 2, 3, 4, 5, 6)
y <- c(3, 5, 2, 6, 4, 8)
id <- c("A", "A", "B", "B", "C", "C")

library(testthat)
source("R/validation.R")

test_that("validateInput works for valid inputs", {
    result <- validateInput(x, y, id)
    expect_equal(result$x, x)
    expect_equal(result$y, y)
    expect_equal(result$id, droplevels(as.factor(id)))
})

test_that("validateInput stops for missing values in y", {
    y_bad <- y
    y_bad[2] <- NA
    expect_error(validateInput(x, y_bad, id),
                 "Input error: y contains missing values.")
})

test_that("validateInput stops for missing values in x", {
    x_bad <- x
    x_bad[2] <- NA
    expect_error(validateInput(x_bad, y, id),
                 "Input error: x contains missing values.")
})

test_that("validateInput stops for clusters with less than two observations", {
    expect_error(validateInput(x, y, c("A", "A", "B", "C", "C", "C")), "Each cluster must contain at least two observations.")
})