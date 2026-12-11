# =============================================================================
# Core Functions
# =============================================================================
# Main interface for marginal correlation estimation in clustered data.

#' Marginal Pearson correlation for clustered data
#'
#' Estimates marginal Pearson correlation using unweighted,
#' cluster-weighted, and observed pair-weighted approaches.
#'
#' @param x A numeric vector of observations.
#' @param y A numeric vector of paired observations.
#' @param id A vector of cluster identifiers.
#' @param weights A character vector of weighting methods:
#'   "NW", "CW", or "OPW".
#' @param method The OPW averaging method: "ER" or "EQ".
#' @param K_X Requested number of groups for x under EQ.
#' @param K_Y Requested number of groups for y under EQ.
#' @param max_ER Maximum number of paired dichotomizations before
#'   automatically switching from ER to EQ.
#' @param survey_weights An optional numeric vector of positive sampling
#'   weights, one per observation. Sampling weights are multiplied by
#'   the methodological weights before estimation.
#' @return A list containing the computational options, calculated
#'   weights, marginal Pearson correlation estimates, delta-method
#'   variance estimates, and standard errors.
#'
#' @examples
#' x <- c(1, 1, 2, 1, 2)
#' y <- c(1, 1, 2, 2, 1)
#' id <- c("A", "A", "A", "B", "B")
#' clustPear(x, y, id)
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

    # Check whether ER exceeds the computational limit
    if (options$method == "ER" && as.double(options$D_X - 1) * (options$D_Y - 1) > options$max_ER) {
      warning("ER exceeds max_ER. Switching to EQ.", call. = FALSE)
      options$method <- "EQ"
    }
    # Determine actual number of cuts
    if (options$method == "ER") {
      options$K_X <- options$D_X - 1
      options$K_Y <- options$D_Y - 1
    } else {
      options$K_X <- min(options$K_X, options$D_X) - 1
      options$K_Y <- min(options$K_Y, options$D_Y) - 1
    }

    # Calculate observation-pair weights
    w$OPW <- weightsOPW(data, options)
  }

  # Ensure at least one weight is specified
  if (length(w) == 0) {
    stop("No valid weights specified.")
  }

  # Incorporate survey sampling weights into the methodological weights
  if (!is.null(survey_weights)) {
    if ("NW" %in% weights) w$NW <- survey_weights
    if ("CW" %in% weights) w$CW <- w$CW * survey_weights
    if ("OPW" %in% weights) w$OPW <- w$OPW * survey_weights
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

  if ("OPW" %in% weights) {
    correlation["OPW"] <- pearsonOPW(data, w$OPW)
  }

  # Calculate delta-method variances
  variance <- numeric(0)

  if ("NW" %in% weights) {
    variance["NW"] <- variancePearson(data, w$NW)
  }

  if ("CW" %in% weights) {
    variance["CW"] <- variancePearson(data, w$CW)
  }

  if ("OPW" %in% weights) {
    variance["OPW"] <- variancePearson(data, w$OPW)
  }

  # Calculate standard errors
  se <- sqrt(variance)

  # Return results
  list(
  options = options,
  weights = w,
  correlation = correlation,
  variance = variance,
  se = se
)
}
