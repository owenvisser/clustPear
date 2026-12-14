# =============================================================================
# Core Function Tests
# =============================================================================

library(testthat)

# Baseline data
x <- c(1, 1, 2, 1, 2)
y <- c(1, 1, 2, 2, 1)
id <- c("A", "A", "A", "B", "B")


# =============================================================================
# Correlation Estimation
# =============================================================================

test_that("clustPear returns correct correlation estimates", {
  result <- clustPear(x, y, id)

  expect_equal(result$correlation["NW"], c(NW = 1/6))
  expect_equal(result$correlation["CW"], c(CW = -1/35))
  expect_equal(result$correlation["OPW"], c(OPW = 0))
})

test_that("clustPear calculates only requested methods", {
  result <- clustPear(x, y, id, weights = "CW")

  expect_equal(names(result$weights), "CW")
  expect_equal(names(result$correlation), "CW")
  expect_equal(names(result$variance), "CW")
  expect_equal(names(result$se), "CW")
})

test_that("clustPear returns correct weights", {
  result <- clustPear(x, y, id)

  expect_equal(result$weights$NW, 1)
  expect_equal(result$weights$CW, c(1/3, 1/3, 1/3, 1/2, 1/2))
  expect_equal(result$weights$OPW,
    matrix(c(1/4, 1/4, 1/2, 1/2, 1/2), ncol = 1))
})


# =============================================================================
# Variance Estimation
# =============================================================================

test_that("clustPear returns correct delta-method variances", {
  result <- clustPear(x, y, id)

  expect_equal(result$variance["NW"], c(NW = 289/324))
  expect_equal(result$variance["CW"], c(CW = (1188/1225)^2))
  expect_equal(result$variance["OPW"], c(OPW = 1))
})

test_that("Standard errors are the square root of variances", {
  result <- clustPear(x, y, id)

  expect_equal(result$se, sqrt(result$variance))
})

test_that("Variance estimates are finite and nonnegative", {
  result <- clustPear(x, y, id)

  expect_true(all(is.finite(result$variance)))
  expect_true(all(result$variance >= 0))
  expect_true(all(is.finite(result$se)))
})


# =============================================================================
# ER and EQ Equivalence
# =============================================================================

test_that("EQ reproduces ER for binary data", {
  er <- clustPear(x, y, id, method = "ER")
  eq <- clustPear(x, y, id, method = "EQ", K_X = 2, K_Y = 2)

  expect_equal(er$weights, eq$weights)
  expect_equal(er$correlation, eq$correlation)
  expect_equal(er$variance, eq$variance)
  expect_equal(er$se, eq$se)
})

test_that("EQ reproduces ER with multiple distinct cuts", {
  x2 <- c(1, 2, 3, 4, 2, 3, 5)
  y2 <- c(2, 4, 1, 3, 2, 4, 1)
  id2 <- c("A", "A", "A", "A", "B", "B", "B")

  er <- clustPear(x2, y2, id2, weights = "OPW", method = "ER")

  eq <- clustPear(x2, y2, id2, weights = "OPW",
    method = "EQ", K_X = 5, K_Y = 4)

  expect_equal(eq$options$K_X, 4)
  expect_equal(eq$options$K_Y, 3)
  expect_equal(dim(eq$weights$OPW), c(7L, 12L))

  expect_equal(er$weights, eq$weights)
  expect_equal(er$correlation, eq$correlation)
  expect_equal(er$variance, eq$variance)
  expect_equal(er$se, eq$se)
})


# =============================================================================
# Automatic ER Fallback
# =============================================================================

test_that("ER switches to EQ when max_ER is exceeded", {
  x2 <- c(1, 2, 3, 4, 5)
  y2 <- c(5, 3, 4, 1, 2)

  expect_warning(
    result <- clustPear(x2, y2, id,
      max_ER = 2, K_X = 3, K_Y = 3),
    "ER exceeds max_ER. Switching to EQ."
  )

  expect_equal(result$options$method, "EQ")
  expect_equal(dim(result$weights$OPW), c(5L, 4L))

  eq <- clustPear(x2, y2, id,
    method = "EQ", K_X = 3, K_Y = 3)

  expect_equal(result$correlation, eq$correlation)
  expect_equal(result$variance, eq$variance)
  expect_equal(result$se, eq$se)
})

# =============================================================================
# Survey Weights
# =============================================================================

sw <- c(1, 1, 1, 2, 2)

test_that("Survey weights are incorporated correctly", {
  result <- clustPear(x, y, id, survey_weights = sw)

  expect_equal(result$weights$NW, sw)

  expect_equal(result$weights$CW,
    c(1/3, 1/3, 1/3, 1, 1))

  expect_equal(result$weights$OPW,
    matrix(c(1/4, 1/4, 1/2, 1, 1), ncol = 1))
})

test_that("Survey-weighted correlations match theoretical values", {
  result <- clustPear(x, y, id, survey_weights = sw)

  expect_equal(result$correlation["NW"], c(NW = -1/6))
  expect_equal(result$correlation["CW"], c(CW = -7/20))
  expect_equal(result$correlation["OPW"], c(OPW = -1/3))
})

test_that("Survey-weighted variances match theoretical values", {
  result <- clustPear(x, y, id, survey_weights = sw)

  expect_equal(result$variance["NW"], c(NW = 289/324))
  expect_equal(result$variance["CW"], c(CW = (171/200)^2))
  expect_equal(result$variance["OPW"], c(OPW = 64/81))

  expect_equal(result$se, sqrt(result$variance))
})

test_that("Equal survey weights reproduce original estimates", {
  original <- clustPear(x, y, id)
  weighted <- clustPear(x, y, id,
    survey_weights = rep(1, length(x)))

  expect_equal(original$correlation, weighted$correlation)
  expect_equal(original$variance, weighted$variance)
  expect_equal(original$se, weighted$se)
})

test_that("Estimates are invariant to survey weight scaling", {
  a <- clustPear(x, y, id, survey_weights = sw)
  b <- clustPear(x, y, id, survey_weights = sw * 100)

  expect_equal(a$correlation, b$correlation)
  expect_equal(a$variance, b$variance)
  expect_equal(a$se, b$se)
})

test_that("Survey weights are applied to every OPW column", {
  x2 <- c(1, 2, 3, 4, 2, 3, 5)
  y2 <- c(2, 4, 1, 3, 2, 4, 1)
  id2 <- c("A", "A", "A", "A", "B", "B", "B")
  sw2 <- c(1, 1, 1, 1, 2, 2, 2)

  original <- clustPear(x2, y2, id2, weights = "OPW")
  weighted <- clustPear(x2, y2, id2, weights = "OPW",
    survey_weights = sw2)

  expect_equal(dim(weighted$weights$OPW), c(7L, 12L))
  expect_equal(weighted$weights$OPW,
    sweep(original$weights$OPW, 1, sw2, "*"))
})


# =============================================================================
# Combined ER and EQ Results
# =============================================================================

# Use distinct cut grids so ER and EQ exercise different weight matrices.
x2 <- c(1, 2, 3, 4, 2, 3, 5)
y2 <- c(2, 4, 1, 3, 2, 4, 1)
id2 <- c("A", "A", "A", "A", "B", "B", "B")

test_that("A single OPW fit has a method-specific results column", {
  er <- clustPear(x, y, id)
  eq <- clustPear(x, y, id, method = "EQ")

  expect_equal(colnames(er$results), c("NW", "CW", "OPW_ER"))
  expect_equal(colnames(eq$results), c("NW", "CW", "OPW_EQ"))
  expect_equal(rownames(er$results), c("Correlation", "Variance", "SE"))
  expect_equal(er$results["Correlation", "OPW_ER"], unname(er$correlation["OPW"]))
  expect_equal(er$results["Variance", "OPW_ER"], unname(er$variance["OPW"]))
  expect_equal(er$results["SE", "OPW_ER"], unname(er$se["OPW"]))
})

test_that("Both OPW methods reproduce separate fits", {
  er <- clustPear(x2, y2, id2, method = "ER")
  eq <- clustPear(x2, y2, id2, method = "EQ", K_X = 3, K_Y = 2)
  both <- clustPear(x2, y2, id2, method = c("ER", "EQ"), K_X = 3, K_Y = 2)

  expect_equal(colnames(both$results), c("NW", "CW", "OPW_ER", "OPW_EQ"))
  expect_equal(both$results[, colnames(er$results)], er$results)
  expect_equal(both$results[, colnames(eq$results)], eq$results)
  expect_equal(both$weights$OPW_ER, er$weights$OPW)
  expect_equal(both$weights$OPW_EQ, eq$weights$OPW)
  expect_equal(both$options$method, c("ER", "EQ"))
  expect_equal(both$options$K_X, c(ER = 4, EQ = 2))
  expect_equal(both$options$K_Y, c(ER = 3, EQ = 1))
  expect_equal(dim(both$weights$OPW_ER), c(7L, 12L))
  expect_equal(dim(both$weights$OPW_EQ), c(7L, 2L))
  expect_equal(names(both$weights), colnames(both$results))
  expect_equal(both$results["Correlation", ], both$correlation)
  expect_equal(both$results["Variance", ], both$variance)
  expect_equal(both$results["SE", ], both$se)
})

test_that("OPW-only fits and repeated requests do not add extra columns", {
  both <- clustPear(x2, y2, id2, weights = "OPW", method = c("EQ", "ER", "EQ"))
  expect_equal(colnames(both$results), c("OPW_ER", "OPW_EQ"))
  expect_equal(names(both$weights), c("OPW_ER", "OPW_EQ"))

  single <- clustPear(x2, y2, id2, weights = "OPW", method = "EQ")
  expect_equal(dim(single$results), c(3L, 1L))
  expect_equal(colnames(single$results), "OPW_EQ")
})

test_that("ER fallback returns only one correctly labelled EQ result", {
  eq <- clustPear(x2, y2, id2, method = "EQ", K_X = 3, K_Y = 2)

  expect_warning(
    single <- clustPear(x2, y2, id2, method = "ER", max_ER = 1,
      K_X = 3, K_Y = 2),
    "ER exceeds max_ER. Switching to EQ."
  )
  expect_warning(
    both <- clustPear(x2, y2, id2, method = c("ER", "EQ"), max_ER = 1,
      K_X = 3, K_Y = 2),
    "ER exceeds max_ER. Switching to EQ."
  )
  expect_equal(single$results, eq$results)
  expect_equal(both$results, eq$results)
  expect_equal(both$options$method, "EQ")
  expect_equal(names(both$weights), c("NW", "CW", "OPW"))
})

test_that("NW and CW do not construct OPW grids or trigger fallback", {
  expect_no_warning(
    fit <- clustPear(x2, y2, id2, weights = c("NW", "CW"),
      method = c("ER", "EQ"), max_ER = 1)
  )
  expect_equal(colnames(fit$results), c("NW", "CW"))
  expect_equal(names(fit$weights), c("NW", "CW"))
  expect_null(fit$options$D_X)
  expect_null(fit$options$D_Y)
})

test_that("Both OPW weight matrices incorporate sampling weights", {
  sw2 <- c(1, 1, 1, 1, 2, 2, 2)
  both <- clustPear(x2, y2, id2, method = c("ER", "EQ"), K_X = 3, K_Y = 2,
    survey_weights = sw2)
  er <- clustPear(x2, y2, id2, method = "ER", survey_weights = sw2)
  eq <- clustPear(x2, y2, id2, method = "EQ", K_X = 3, K_Y = 2,
    survey_weights = sw2)
  original <- clustPear(x2, y2, id2, method = c("ER", "EQ"), K_X = 3, K_Y = 2)

  expect_equal(both$results[, colnames(er$results)], er$results)
  expect_equal(both$results[, colnames(eq$results)], eq$results)
  expect_equal(both$weights$OPW_ER, sweep(original$weights$OPW_ER, 1, sw2, "*"))
  expect_equal(both$weights$OPW_EQ, sweep(original$weights$OPW_EQ, 1, sw2, "*"))
})
