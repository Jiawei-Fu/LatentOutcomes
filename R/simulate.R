#' Simulate measurements with known benchmark-scale treatment effects
#'
#' Generate the five-category design of Section 7.1 or the nonlinear continuous
#' design of Appendix D.2 in Fu and Green (2026). Neither generator supplies
#' latent variables to the estimator.
#'
#' @param n Number of independent observations, at least two.
#' @param effect Benchmark-scale average treatment effect. For the categorical
#'   design its absolute value must be less than 0.22 so every latent probability
#'   is positive.
#' @param design Either `"categorical"` or `"continuous"`.
#' @param seed Optional nonnegative integer seed. A supplied seed preserves the
#'   caller's random-number state; `NULL` uses and advances that state.
#' @return A data frame with binary treatment `Z`, pre-treatment covariate `X`,
#'   numeric benchmark `Y1`, and auxiliary measurements `Y2` and `Y3`.
#'   Attributes `target`, `assignment_prob`, and `measurement_types` describe
#'   the design. Numeric categories require an explicit type declaration when
#'   fitting; they are not automatically treated as categorical measurements.
#' @details The categorical latent distribution has support
#'   `c(.1, .3, .5, .7, .9)` and probabilities
#'   `1/5 + (.045*(2*X-1) + effect/2*(Z-.5))*c(-2,-1,0,1,2)`.
#'   The benchmark is a binomial proportion. Each auxiliary reports the latent
#'   category with probability .9 and each other category with probability .025.
#'   In the continuous design, the common bridges are
#'   `phi2(y) = .5 + asinh((y-1)/2-.5)` and
#'   `phi3(y) = .5 + asinh(2*(y+1)-.5)`.
#' @examples
#' dat <- simulate_nsi(800, effect = .06, seed = 42)
#' head(dat)
#' attr(dat, "target")
#' @export
simulate_nsi <- function(n = 800L, effect = .06,
                         design = c("categorical", "continuous"), seed = NULL) {
  design <- match.arg(design)
  .mb_scalar(n, "n", 2, .Machine$integer.max, integer = TRUE)
  .mb_scalar(effect, "effect")
  if (design == "categorical" && abs(effect) >= .22)
    stop("For the categorical design, abs(effect) must be less than 0.22.")
  seed <- .mb_seed(seed)
  .mbx_regression_with_seed(seed, {
    Z <- stats::rbinom(n, 1L, .5)
    if (design == "categorical") {
      X <- stats::rbinom(n, 1L, .5)
      draw <- function(p) {
        cumulative <- t(apply(p, 1L, cumsum))[, 1:4, drop = FALSE]
        as.integer(rowSums(stats::runif(n) > cumulative))
      }
      p <- matrix(.2, n, 5L) +
        outer(.045 * (2 * X - 1) + (effect / 2) * (Z - .5), -2:2)
      latent <- draw(p)
      eta <- c(.1, .3, .5, .7, .9)[latent + 1L]
      Y1 <- stats::rbinom(n, 4L, eta) / 4
      emission <- (.875 * diag(5L) + .025)[latent + 1L, , drop = FALSE]
      Y2 <- draw(emission)
      Y3 <- draw(emission)
    } else {
      X <- stats::rnorm(n)
      eta <- .5 + .09 * X + effect * (Z - .5) +
        stats::rnorm(n, sd = sqrt(.0719))
      proxy_sd <- sqrt(.08 * (1 / .875^2 - 1))
      Y1 <- eta + stats::rnorm(n, sd = sqrt(.0425))
      Y2 <- 1 + 2 * (.5 + sinh(eta + stats::rnorm(n, sd = proxy_sd) - .5))
      Y3 <- -1 + .5 * (.5 + sinh(eta + stats::rnorm(n, sd = proxy_sd) - .5))
    }
    out <- data.frame(Z = Z, X = X, Y1 = Y1, Y2 = Y2, Y3 = Y3)
    attr(out, "target") <- effect
    attr(out, "design") <- design
    attr(out, "assignment_prob") <- .5
    attr(out, "measurement_types") <- c(Y2 = design, Y3 = design)
    out
  })
}
