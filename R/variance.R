# =============================================================================
# Variance Estimation
# =============================================================================
# Cluster-based sandwich variance estimation using the delta method.

#' Delta-method variance of marginal Pearson correlation
#'
#' @param data A list of validated input data.
#' @param W A scalar, vector, or matrix of observation-pair weights.
#'
#' @return The estimated variance of the marginal Pearson correlation.
#'
#' @keywords internal
#' @noRd
variancePearson <- function(data, W) {
  x <- data$x
  y <- data$y
  id <- data$id
  n <- nlevels(id)

  # At least two independent clusters are required
  if (n < 2L) {
    stop("Variance estimation requires at least two clusters.",
      call. = FALSE)
  }

  # Standardize the weight structure
  if (length(W) == 1L) W <- rep(W, length(x))
  W <- as.matrix(W)

  # Accumulate cluster-level linearized contributions
  U <- numeric(n)

  for (k in seq_len(ncol(W))) {
    w <- W[, k]
    w <- w / sum(w)

    # Weighted means and centered observations
    xc <- x - sum(w * x)
    yc <- y - sum(w * y)

    # Standardize observations
    zx <- xc / sqrt(sum(w * xc^2))
    zy <- yc / sqrt(sum(w * yc^2))

    # Weighted Pearson correlation
    rho <- sum(w * zx * zy)

    # Delta-method linearized contributions
    psi <- w * (zx * zy - rho / 2 * (zx^2 + zy^2))

    # Sum contributions within clusters
    U <- U + drop(rowsum(psi, id))
  }

  # Average contributions across paired dichotomizations
  U <- U / ncol(W)

  # Cluster-robust variance with finite-sample correction
  n / (n - 1) * sum(U^2)
}