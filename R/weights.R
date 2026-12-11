# =============================================================================
# Weight Functions
# =============================================================================
# Functions for constructing weights for clustered data.

#' Cluster weights
#'
#' Assigns each observation a weight equal to the inverse of its
#' cluster size.
#'
#' @param id A validated factor of cluster identifiers with no unused levels.
#'
#' @return A numeric vector of weights in the original observation order.
#'   The weights within each cluster sum to one.
#'
#' @keywords internal
#' @noRd
weightsCW <- function(id) {
  ni <- tabulate(id)
  return(1 / ni[as.integer(id)])
}

#' Observed pair weights
#'
#' Constructs observation-pair weights across selected paired
#' dichotomizations, assigning equal representation to each observed
#' paired category within a cluster.
#'
#' @param data A list of validated input data containing x, y, and id.
#' @param options A list of computational options containing the number
#'   of distinct values and selected cuts for each variable.
#'
#' @return A numeric matrix with observations in rows and paired
#'   dichotomizations in columns. Within each column, the weights
#'   of each cluster sum to one.
#'
#' @keywords internal
#' @noRd
weightsOPW <- function(data, options) {
  # Obtain ordered distinct values
  ux <- sort(unique(data$x))
  uy <- sort(unique(data$y))

  # Determine selected cut indices
  idx_X <- ceiling(seq_len(options$K_X) *
    (options$D_X - 1) / (options$K_X + 1))

  idx_Y <- ceiling(seq_len(options$K_Y) *
    (options$D_Y - 1) / (options$K_Y + 1))

  # Construct selected thresholds
  cuts_X <- (ux[idx_X] + ux[idx_X + 1L]) / 2
  cuts_Y <- (uy[idx_Y] + uy[idx_Y + 1L]) / 2

  # Construct all combinations of selected cuts
  cuts <- expand.grid(x = cuts_X, y = cuts_Y)


  # Initialize weight matrix
  W <- matrix(
    0,
    nrow = length(data$x),
    ncol = nrow(cuts)
  )

  # Obtain integer cluster identifiers
  id <- as.integer(data$id)
  n <- nlevels(data$id)

  # Calculate OPW for each cut combination
  for (k in seq_len(nrow(cuts))) {
    # Assign paired categories (1, 2, 3, or 4)
    P <- 1L + (data$x > cuts$x[k]) + 2L * (data$y > cuts$y[k])

    # Assign unique cluster-category identifiers
    g <- 4L * (id - 1L) + P

    # Calculate subgroup sizes
    niP <- tabulate(g, nbins = 4L * n)

    # Calculate number of occupied categories per cluster
    N_iP <- colSums(matrix(niP > 0L, nrow = 4L))

    # Calculate observation-pair weights
    W[, k] <- 1 / (N_iP[id] * niP[g])
  }

  return(W)
}
