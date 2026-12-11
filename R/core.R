# =============================================================================
# Core Functions
# =============================================================================
# Main interface for marginal correlation estimation in clustered data.

#' Marginal Pearson correlation for clustered data
#'
#' @param x A numeric vector of observations.
#' @param y A numeric vector of paired observations.
#' @param id A vector of cluster identifiers.
#'
#' @export
clustPear <- function(
  x, y, id,
  weights = c("NW", "CW", "OPW"),
  method = "ER",
  K_X = 10L,
  K_Y = 10L,
  max_ER = 10000L
) {
  # Validate function inputs
  options <- validateOptions(weights, method, K_X, K_Y, max_ER)
  data <- validateInput(x, y, id)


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

  # Calculate correlation
  correlation <- computeCorrelation(data, w)

  # Perform statistical inference
  inference <- computeInference(data, w, correlation)

  # Return results
  return(list(
    method = method,
    weights = weights,
    correlation = correlation,
    inference = inference
  ))
}
