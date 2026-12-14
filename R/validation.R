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
#' @param method A character vector specifying the OPW averaging
#'   method: "ER", "EQ", or both.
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
  if (!is.character(method) || length(method) == 0L ||
      !is.null(dim(method)) || !all(method %in% c("ER", "EQ"))) {
    stop("method must be ER or EQ, or both.", call. = FALSE)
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
    method = unique(method),
    K_X = K_X,
    K_Y = K_Y,
    max_ER = max_ER
  )
}


#' Validate survey weights
#'
#' @param survey_weights A numeric vector of sampling weights or NULL.
#' @param data A list of validated input data.
#'
#' @return The validated survey weights, unchanged.
#' @keywords internal
#' @noRd
validateWeights <- function(survey_weights, data) {

  if (is.null(survey_weights)) {
    return(NULL)
  }

  # Check type and dimensions
  if (!is.numeric(survey_weights) || !is.null(dim(survey_weights))) {
    stop("survey_weights must be a numeric vector.", call. = FALSE)
  }

  # Check length
  if (length(survey_weights) != length(data$x)) {
    stop("survey_weights must have one weight per observation.", call. = FALSE)
  }

  # Check for missing and infinite values
  if (any(!is.finite(survey_weights))) {
    stop("survey_weights must contain only finite values.", call. = FALSE)
  }

  # Check positivity
  if (any(survey_weights <= 0)) {
    stop("survey_weights must be strictly positive.", call. = FALSE)
  }

  survey_weights
}