#' OORRT Simulation Study
#'
#' @importFrom stats rbinom
#' @param nitr Number of Monte Carlo iterations
#' @param p Warner probability
#' @param PIA_seq Sequence of true proportions to test
#' @param PIAOM1_seq Sequence of group 1 proportions
#' @param n_seq Sequence of sample sizes
#' @param W1_seq Sequence of weights for group 1
#' @return Data frame with bias, MSE, RE, coverage, etc.
#' @export
#'
orrt_simulation <- function(nitr = 1000, p = 0.3,
                            PIA_seq = seq(0.05, 0.45, 0.05),
                            PIAOM1_seq = seq(0.2, 0.95, 0.05),
                            n_seq = seq(150, 500, 50),
                            W1_seq = seq(0.4, 0.7, 0.1)) {

  results <- data.frame()

  for (PIA in PIA_seq) {
    for (W1 in W1_seq) {
      W2 <- 1 - W1

      for (PIAOM1 in PIAOM1_seq) {
        # Compute group 2 proportion
        PIAOM2 <- (PIA - W1 * PIAOM1) / W2
        if (PIAOM2 <= 0.01 || PIAOM2 >= 0.99) next

        for (n in n_seq) {
          WarnerEststored <- numeric(nitr)
          picmstored <- numeric(nitr)
          piknewstored <- numeric(nitr)

          for (r in seq_len(nitr)) {
            # Group allocation
            yd <- rbinom(n, 1, W1)
            n1 <- sum(yd)
            n2 <- n - n1

            # Group 1 responses
            ydd <- rbinom(n1, 1, PIAOM1)
            PIAOM1H <- mean(ydd)

            # Group 2 responses
            pyes <- p * PIAOM2 + (1 - p) * (1 - PIAOM2)
            X2 <- rbinom(n2, 1, pyes)

            # OORRT group 2 Warner estimate
            PIAOM2warner <- (mean(X2) - (1 - p)) / (2 * p - 1)

            # Full sample responses for Warner estimator
            PYESW <- p * PIA + (1 - p) * (1 - PIA)
            a <- rbinom(n, 1, PYESW)
            X <- sum(a)

            # --- Estimators ---
            WarnerEststored[r] <- warner_estimator(n, p, X)
            picmstored[r] <- cm_estimator(PIAOM1H, p, X2, n, n1)
            piknewstored[r] <- oorrt_pushadapu_estimator(PIAOM1H, X2, p, n, n1)$est
          }

          # --- Metrics ---
          MSE_warner <- mean((WarnerEststored - PIA)^2)
          MSE_CM <- mean((picmstored - PIA)^2)
          MSE_OORRT <- mean((piknewstored - PIA)^2)

          ARB_warner <- 100 * mean(abs(WarnerEststored - PIA) / PIA)
          ARB_CM <- 100 * mean(abs(picmstored - PIA) / PIA)
          ARB_OORRT <- 100 * mean(abs(piknewstored - PIA) / PIA)

          RE_CM <- MSE_warner / MSE_CM
          RE_OORRT <- MSE_warner / MSE_OORRT

          RRMSE_warner <- 100 * sqrt(mean(((WarnerEststored - PIA)/PIA)^2))
          RRMSE_CM <- 100 * sqrt(mean(((picmstored - PIA)/PIA)^2))
          RRMSE_OORRT <- 100 * sqrt(mean(((piknewstored - PIA)/PIA)^2))

          # Store results
          results <- rbind(results, data.frame(
            n, PIA, PIAOM1, PIAOM2, W1, W2,
            ARB_warner, ARB_CM, ARB_OORRT,
            RRMSE_warner, RRMSE_CM, RRMSE_OORRT,
            RE_CM, RE_OORRT,
            MSE_warner, MSE_CM, MSE_OORRT
          ))
        }
      }
    }
  }
  return(results)
}
