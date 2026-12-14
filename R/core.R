# =============================================================================
# Core Functions
# =============================================================================
# Main interface for marginal correlation estimation in clustered data.

#' Marginal Pearson correlation for clustered data
#'
#' Estimates marginal Pearson correlation using unweighted,
#' cluster-weighted, and observation-pair-weighted approaches.
#'
#' @param x A numeric vector of observations.
#' @param y A numeric vector of paired observations.
#' @param id A vector of cluster identifiers.
#' @param weights A character vector of weighting methods:
#'   "NW", "CW", or "OPW".
#' @param method A character vector specifying the OPW averaging method:
#'   "ER" (empirical rank-grid averaging), "EQ" (empirical quantile-grid
#'   averaging), or both. Used only when OPW is requested.
#' @param K_X Requested number of groups for x under EQ.
#' @param K_Y Requested number of groups for y under EQ.
#' @param max_ER Maximum number of paired dichotomizations before
#'   automatically switching from ER to EQ. If both methods are requested,
#'   EQ is computed only once.
#' @param survey_weights An optional numeric vector of positive sampling
#'   weights, one per observation. Sampling weights are multiplied by
#'   the methodological weights before estimation.
#' @details
#' NW assigns equal weight to observations. CW weights each observation
#' by the inverse of its cluster size. OPW additionally balances occupied
#' paired categories within clusters and averages the correlations across
#' paired dichotomizations. ER uses every distinct cut; EQ uses a subset
#' selected from the ordered distinct values. The requested EQ group counts
#' are capped at the number of distinct values in each variable.
#'
#' Variances use a cluster-sandwich delta method, assuming independent
#' clusters and treating the observed cutpoints as fixed. Sampling weights
#' do not account for complex survey strata or primary sampling units.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{results}{A numeric matrix with rows Correlation, Variance and SE,
#'     and columns NW, CW, OPW_ER and/or OPW_EQ, as calculated.}
#'   \item{options}{Computational options. When OPW is requested, method
#'     records the actual averaging method(s), and K_X and K_Y record the
#'     actual numbers of cuts, not groups. If both methods are calculated,
#'     K_X and K_Y are named vectors indexed by ER and EQ.}
#'   \item{weights}{A named list of calculated weights. NW is a scalar (or
#'     a vector with sampling weights), CW is a vector, and OPW is a matrix
#'     with one column per paired dichotomization.}
#'   \item{correlation, variance, se}{Named numeric vectors of estimates.}
#' }
#' For compatibility, when only one OPW method is calculated, the weights
#' list and the three numeric vectors use the name OPW. When both methods
#' are calculated, they use OPW_ER and OPW_EQ. The results matrix always
#' uses method-specific OPW names, including after an ER-to-EQ fallback.
#'
#' @examples
#' data(simulated_data)
#' fit <- clustPear(
#'   simulated_data$X, simulated_data$Y, simulated_data$cluster_id,
#'   method = "EQ"
#' )
#' fit$results
#'
#' # Compare both OPW averaging methods on a small dataset.
#' x <- c(1, 2, 3, 4, 2, 3, 5)
#' y <- c(2, 4, 1, 3, 2, 4, 1)
#' id <- c("A", "A", "A", "A", "B", "B", "B")
#' fit <- clustPear(x, y, id, method = c("ER", "EQ"), K_X = 3, K_Y = 3)
#' fit$results
#'
#' @export
clustPear <- function(
  x, y, id,
  weights = c("NW", "CW", "OPW"),
  method = "ER",
  K_X = 10L,
  K_Y = 10L,
  max_ER = 10000L,
  survey_weights = NULL
) {
  # Validate function inputs
  options <- validateOptions(weights, method, K_X, K_Y, max_ER)
  data <- validateInput(x, y, id)
  survey_weights <- validateWeights(survey_weights, data)

  weights <- options$weights
  # Calculate weights
  w <- list()

  if ("NW" %in% weights) w$NW <- 1

  if ("CW" %in% weights) w$CW <- weightsCW(data$id)

  if ("OPW" %in% options$weights) {
    # Determine number of distinct observed values
    options$D_X <- length(unique(data$x))
    options$D_Y <- length(unique(data$y))

    # Determine which OPW methods can actually be calculated.
    methods <- intersect(c("ER", "EQ"), options$method)
    if ("ER" %in% methods &&
        as.double(options$D_X - 1) * (options$D_Y - 1) > options$max_ER) {
      warning("ER exceeds max_ER. Switching to EQ.", call. = FALSE)
      methods <- "EQ"
    }
    options$method <- methods

    # Keep the requested EQ group counts until both grids are constructed.
    cuts_X <- cuts_Y <- numeric(0)
    for (m in methods) {
      grid <- options
      grid$method <- m
      if (m == "ER") {
        grid$K_X <- options$D_X - 1
        grid$K_Y <- options$D_Y - 1
      } else {
        grid$K_X <- min(options$K_X, options$D_X) - 1
        grid$K_Y <- min(options$K_Y, options$D_Y) - 1
      }

      cuts_X[m] <- grid$K_X
      cuts_Y[m] <- grid$K_Y
      w[[paste0("OPW_", m)]] <- weightsOPW(data, grid)
    }

    # Preserve the original options and weight names for a single OPW fit.
    if (length(methods) == 1L) {
      options$K_X <- unname(cuts_X)
      options$K_Y <- unname(cuts_Y)
      names(w)[names(w) == paste0("OPW_", methods)] <- "OPW"
    } else {
      options$K_X <- cuts_X
      options$K_Y <- cuts_Y
    }
  }

  # Ensure at least one weight is specified
  if (length(w) == 0) {
    stop("No valid weights specified.")
  }

  # Incorporate survey sampling weights into the methodological weights
  if (!is.null(survey_weights)) {
    if ("NW" %in% weights) w$NW <- survey_weights
    if ("CW" %in% weights) w$CW <- w$CW * survey_weights
    for (m in intersect(c("OPW", "OPW_ER", "OPW_EQ"), names(w))) {
      w[[m]] <- w[[m]] * survey_weights
    }
  }

  # Calculate Pearson correlations
  correlation <- numeric(0)

  if ("NW" %in% weights) {
    if (is.null(survey_weights)) {
      correlation["NW"] <- stats::cor(data$x, data$y)
    } else {
      correlation["NW"] <- stats::cov.wt(
        cbind(data$x, data$y),
        wt = w$NW,
        cor = TRUE
      )$cor[1, 2]
    }
  }

  if ("CW" %in% weights) {
    correlation["CW"] <- stats::cov.wt(
      cbind(data$x, data$y),
      wt = w$CW,
      cor = TRUE
    )$cor[1, 2]
  }

  for (m in intersect(c("OPW", "OPW_ER", "OPW_EQ"), names(w))) {
    correlation[m] <- pearsonOPW(data, w[[m]])
  }

  # Calculate delta-method variances
  variance <- numeric(0)

  for (m in names(w)) {
    variance[m] <- variancePearson(data, w[[m]])
  }

  # Calculate standard errors
  se <- sqrt(variance)

  # Present each estimator once, with explicit OPW method labels.
  results <- rbind(Correlation = correlation, Variance = variance, SE = se)
  if ("OPW" %in% colnames(results)) {
    colnames(results)[colnames(results) == "OPW"] <-
      paste0("OPW_", options$method)
  }

  # Return results
  list(
    options = options,
    weights = w,
    correlation = correlation,
    variance = variance,
    se = se,
    results = results
  )
}
