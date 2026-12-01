library(LatentOutcomes)

# A continuous, one-factor measurement system. True benchmark-scale ATE: .3.
set.seed(84)
n <- 800
Z <- rbinom(n, 1, .5)
eta <- .3 * Z + rnorm(n)
dat <- data.frame(Z = Z, Y1 = eta + rnorm(n),
                  Y2 = .5 + 2 * eta + rnorm(n),
                  Y3 = -1 - eta + rnorm(n))
W <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))

# Default GMM first stage: nonparametric bridges from IV moment equations.
np_fit <- estlatent_gmm(c("Y1", "Y2", "Y3"), "Z", .5,
  instruments = W, data = dat, seed = 2026)
summary(np_fit)
confint(np_fit)

# GMM can alternatively fit a continuous single-factor measurement model. The first
# outcome's loading is fixed to 1; bridges retain the benchmark's scale.
# Install the optional dependency separately with install.packages("lavaan").
if (requireNamespace("lavaan", quietly = TRUE)) {
  sem_fit <- estlatent_gmm(
    c("Y1", "Y2", "Y3"), "Z", .5, instruments = W, data = dat,
    measurement_models = "eta =~ 1*Y1 + Y2 + Y3",
    instrument_basis = list(type = "poly", degree = 2L), seed = 2026)
  summary(sem_fit)
  confint(sem_fit)
  sem_fit$measurement_fits[[1]]$loadings
}

# Conditional-mean bridge validity is required for both approaches. SEM
# covariance restrictions alone do not establish that validity.
