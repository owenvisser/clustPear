# =============================================================================
# OPW Pearson Correlation
# =============================================================================
# Functions for calculating OPW Pearson correlation coefficients.


#' OPW Pearson correlation
#'
#' Calculates weighted Pearson correlations for all selected paired
#' dichotomizations and returns their arithmetic mean.
#'
#' @param data A list of validated input data containing x, y, and id.
#' @param W A numeric matrix of observation-pair weights, with observations
#'   in rows and paired dichotomizations in columns.
#'
#' @return A numeric scalar representing the ER or EQ correlation estimate.
#'
#' @keywords internal
#' @noRd
pearsonOPW <- function(data, W) {
  x <- data$x
  y <- data$y

  # Calculate total weights
  S <- colSums(W)

  # Calculate weighted means
  mu_X <- drop(crossprod(x, W)) / S
  mu_Y <- drop(crossprod(y, W)) / S

  # Calculate weighted variances
  var_X <- drop(crossprod(x^2, W)) / S - mu_X^2
  var_Y <- drop(crossprod(y^2, W)) / S - mu_Y^2

  # Calculate weighted covariance
  cov_XY <- drop(crossprod(x * y, W)) / S - mu_X * mu_Y

  # Calculate Pearson correlations
  rho <- cov_XY / sqrt(var_X * var_Y)

  # Average correlations across paired dichotomizations
  mean(rho)
}
