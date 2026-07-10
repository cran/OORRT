#' Chaudhuri-Mukerjee Estimator
#'
#' @param n Sample size
#' @param p Warner probability
#' @param PIAOM1H  Observed proportion of "yes" responses among respondents
#'   who answered directly.
#' @param X2 Number of "yes" responses from the Warner group (group sensitive to question)
#' @param n1 Number of respondents answering directly.
#' @return CM estimator of PIA
#' @export
#' @examples
#' ## Example 5 from Pushadapu et al. (2025)
#' ## COVID-19 prevalence survey among students
#'
#' n <- 145
#' n1 <- 101
#' x1 <- 42
#' x2 <- 18
#' p <- 0.3
#'
#' PIAOM1H <- x1 / n1
#'
#' ## Chaudhuri and Mukerjee estimator
#' cm_estimator(
#' PIAOM1H = PIAOM1H,
#' p = p,
#' X2 = x2,
#' n = n,
#' n1 = n1
#' )
#'
cm_estimator <- function(PIAOM1H, p, X2, n, n1) {
  W1H<-n1/n
  n2<-n-n1
  W2H<-n2/n
  PIAOM2waner <- ((sum(X2)/n2) - (1-p))/(2*p-1)
  est <- W1H * PIAOM1H + W2H * PIAOM2waner
  return(est)
}
