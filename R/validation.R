# =============================================================================
# Input Validation
# =============================================================================
# Functions for validating and standardizing user-supplied inputs.


#' Validate and standardize input data
#'
#' Checks user-supplied data and standardizes cluster identifiers
#' for downstream computations.
#'
#' @param x A numeric vector of observations.
#' @param y A numeric vector of paired observations.
#' @param id A vector of cluster identifiers.
#'
#' @return A named list containing x, y, and id, with cluster
#'   identifiers represented as a factor with no unused levels.
#'
#' @keywords internal
#' @noRd
validateInput <- function(x, y, id) {
  # Check variable types and dimensions
  if (!is.numeric(x) || !is.null(dim(x))) {
    stop("Input error: x must be a numeric vector.", call. = FALSE)
  }

  if (!is.numeric(y) || !is.null(dim(y))) {
    stop("Input error: y must be a numeric vector.", call. = FALSE)
  }

  if (!is.atomic(id) || !is.null(dim(id))) {
    stop("Input error: id must be a vector.", call. = FALSE)
  }

  # Check input lengths
  if (length(x) == 0L) {
    stop("Input error: inputs cannot be empty.", call. = FALSE)
  }

  if (length(x) != length(y) || length(x) != length(id)) {
    stop("Input error: x, y, and id must have equal lengths.", call. = FALSE)
  }

  # Check missing values
  if (anyNA(x)) {
    stop("Input error: x contains missing values.", call. = FALSE)
  }

  if (anyNA(y)) {
    stop("Input error: y contains missing values.", call. = FALSE)
  }

  if (anyNA(id)) {
    stop("Input error: id contains missing values.", call. = FALSE)
  }

  # Check infinite values
  if (any(is.infinite(x))) {
    stop("Input error: x contains infinite values.", call. = FALSE)
  }

  if (any(is.infinite(y))) {
    stop("Input error: y contains infinite values.", call. = FALSE)
  }

  # Check variability
  if (min(x) == max(x)) {
    stop("Input error: x must contain at least two distinct values.",
      call. = FALSE
    )
  }

  if (min(y) == max(y)) {
    stop("Input error: y must contain at least two distinct values.",
      call. = FALSE
    )
  }

  # Standardize cluster identifiers and check minimum cluster size
  id <- droplevels(as.factor(id))

  if (any(tabulate(id) < 2L)) {
    stop("Each cluster must contain at least two observations.",
      call. = FALSE
    )
  }

  list(x = x, y = y, id = id)
}


#' Validate computational options
#'
#' Checks whether the requested computational options are valid.
#'
#' @param weights A character vector specifying weighting methods:
#'   "NW", "CW", or "OPW".
#' @param method A character string specifying the OPW averaging
#'   method: "ER" or "EQ".
#' @param K_X Requested number of groups for x under EQ.
#' @param K_Y Requested number of groups for y under EQ.
#' @param max_ER Maximum number of paired dichotomizations permitted
#'   before switching from ER to EQ.
#'
#' @return A named list of validated computational options.
#'
#' @keywords internal
#' @noRd
validateOptions <- function(weights, method, K_X, K_Y, max_ER) {
  # Check weighting methods
  if (!is.character(weights) || length(weights) == 0L || !all(weights %in% c("NW", "CW", "OPW"))) {
    stop("weights must contain NW, CW, or OPW.", call. = FALSE)
  }

  # Check OPW estimation method
  if (!is.character(method) || length(method) != 1L || !method %in% c("ER", "EQ")) {
    stop("method must be ER or EQ.", call. = FALSE)
  }

  # Check K_X
  if (!is.numeric(K_X) || length(K_X) != 1L || !is.finite(K_X) || K_X < 2 || K_X != floor(K_X)) {
    stop("K_X must be an integer of at least 2.", call. = FALSE)
  }

  # Check K_Y
  if (!is.numeric(K_Y) || length(K_Y) != 1L || !is.finite(K_Y) || K_Y < 2 || K_Y != floor(K_Y)) {
    stop("K_Y must be an integer of at least 2.", call. = FALSE)
  }

  # Check maximum ER cutpoint combinations
  if (!is.numeric(max_ER) || length(max_ER) != 1L || !is.finite(max_ER) || max_ER < 1 || max_ER != floor(max_ER)) {
    stop("max_ER must be a positive integer.", call. = FALSE)
  }

  list(
    weights = weights,
    method = method,
    K_X = K_X,
    K_Y = K_Y,
    max_ER = max_ER
  )
}
