# =============================================================================
# Input Validation
# =============================================================================
# Functions for validating and standardizing user-supplied inputs.


#' Validate input data
#'
#' Checks user-supplied inputs for valid inputs for pearson functions
#' and standardizes the cluster identifiers for downstream computations.
#'
#' @param x A numeric vector of observations.
#' @param y A numeric vector of paired observations.
#' @param id A vector of cluster identifiers.
#'
#' @return A list containing the validated numeric vectors x and y,
#'   and cluster identifiers id as a factor.
#'
#' @keywords internal
#' @noRd
validateInput <- function(x, y, id) {
    
    if (anyNA(x)) {
        stop("Input error: x contains missing values.", call. = FALSE)
    }

    if (anyNA(y)) {
        stop("Input error: y contains missing values.", call. = FALSE)
    }

    # Standardize cluster identifiers and check minimum cluster size
    id <- droplevels(as.factor(id))
    if (any(tabulate(id) < 2L)) {
        stop("Each cluster must contain at least two observations.",
            call. = FALSE)
    }

    return(list(x = x, y = y, id = id))
}
