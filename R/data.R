#' Simulated Clustered Bivariate Data
#'
#' A simulated dataset containing paired observations nested within
#' clusters with potentially informative cluster and subgroup sizes.
#'
#' @format A data frame with 116 observations from 20 clusters
#' and 3 variables:
#' \describe{
#'   \item{cluster_id}{Cluster identifier.}
#'   \item{X}{First continuous outcome.}
#'   \item{Y}{Second continuous outcome.}
#' }
#'
#' @details
#' The data were generated from 20 clusters with 10 potential
#' observations per cluster. The between-cluster correlation was
#' 0.25, the retention parameter was 2, and both variance
#' parameters were 0.5.
#'
#' Observations were subject to informative retention.
#' Clusters with fewer than two retained observations were excluded.
#'
#' The theoretical complete-data marginal Pearson correlation
#' is 1/3.
#'
#' @examples
#' data(simulated_data)
#' head(simulated_data)
#' table(simulated_data$cluster_id)
"simulated_data"