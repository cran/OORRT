#' OORRT_Pushadapu Estimator
#'
#' @param PIAOM1H Observed proportion of "yes" responses among respondents
#'   who answered directly (group 1)
#' @param X2 Number of "yes" responses from the Warner group (group sensitive to question= group 2)
#' @param p Warner probability
#' @param n Sample size
#' @param n1 Number of respondents answering directly.
#' @return A list with proposed estimator, ALPHA1H, ALPHA2H, MSE, CI bounds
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
#' oorrt_pushadapu_estimator(
#'   PIAOM1H = PIAOM1H,
#'   X2 = x2,
#'   p = p,
#'   n = n,
#'   n1 = n1
#' )
#'
oorrt_pushadapu_estimator <- function(PIAOM1H, X2, p, n, n1) {
  W1H<-n1/n
  n2<-n-n1
  W2H<-n2/n
  PIAOM2waner <- ((sum(X2)/n2) - (1-p))/(2*p-1)
  picm <- W1H * PIAOM1H + W2H * PIAOM2waner
  V1H <- PIAOM1H*(1-PIAOM1H)/n + PIAOM1H^2*(1-W1H)/n + W1H*PIAOM1H^2
  V2H <- PIAOM2waner*(1-PIAOM2waner)/n + PIAOM2waner^2*(1-W2H)/n + (p*(1-p))/(n*(2*p-1)^2) + W2H*PIAOM2waner^2
  CH <- PIAOM1H*PIAOM2waner*(1/n - 1)

  deno1 <- W1H*(V1H + W2H*CH) + W2H*(W1H*CH + V2H)
  NUM1 <- (W1H*PIAOM1H - W2H*PIAOM2waner)*picm + 2*W2H*(W1H*CH + V2H)
  ALPHA1H <- NUM1 / deno1
  NUM2 <- 2*W1H*(V1H + W2H*CH) - (W1H*PIAOM1H - W2H*PIAOM2waner)*picm
  ALPHA2H <- NUM2 / deno1

  bias <- (ALPHA1H-1)*W1H*PIAOM1H + (ALPHA2H-1)*W2H*PIAOM2waner
  T1 <- PIAOM2waner*(1-PIAOM2waner) + (p*(1-p))/(2*p-1)^2 + PIAOM2waner^2*(1-W2H)
  T2 <- PIAOM1H*(1-PIAOM1H) + PIAOM1H^2*(1-W1H)
  T3 <- PIAOM1H*PIAOM2waner*W1H*W2H
  estmsek <- (ALPHA2H^2*W2H*T1 + ALPHA1H^2*W1H*T2 - 2*ALPHA1H*ALPHA2H*T3)/n + bias^2

  piknew <- ALPHA1H*W1H*PIAOM1H + ALPHA2H*W2H*PIAOM2waner
  llk <- piknew - 1.96*sqrt(estmsek)
  ulk <- piknew + 1.96*sqrt(estmsek)

  return(list(est = piknew,
              ALPHA1H = ALPHA1H,
              ALPHA2H = ALPHA2H,
              mse = estmsek,
              ci = c(llk, ulk)))
}
