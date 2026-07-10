#' Warner Estimator
#'
#' @param n Sample size
#' @param p Warner probability
#' @param X no. of "yes" response
#' @return Warner estimator of PIA
#' @export
warner_estimator <- function(n, p, X) {
  est <- ((X/n) - (1 - p)) / (2 * p - 1)
  return(est)
}
