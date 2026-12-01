# Reproduce the worked example in the paper-linked PDF guide.
# True simulated ATE: 0.4 benchmark units. SEM requires optional lavaan.
library(LatentOutcomes)

# eta is known ONLY because we simulate the data. The estimators never receive it.
set.seed(42)
n <- 1200
Z <- rbinom(n, 1, .5)
eta <- .4 * Z + rnorm(n)
dat <- data.frame(
  Z = Z,
  Y1 = eta + rnorm(n),
  Y2 = 1 + 2 * eta + rnorm(n),
  Y3 = 4 - eta + rnorm(n)
)
W <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))
common <- list(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z", assignment_prob = .5,
  instruments = W, data = dat, n_folds = 3L, seed = 2026
)

# Paper-style NSI: the default nonparametric bridge first stage.
fit <- do.call(estlatent_nsi, common)
summary(fit)
coef(fit)
confint(fit)
fit$benchmark

# GMM also defaults to nonparametric bridges.
gmm_nonparametric <- do.call(estlatent_gmm, common)
summary(gmm_nonparametric)

# Optional GMM extension: a latent MEASUREMENT MODEL fitted by CFA first.
# 'eta' below is a latent outcome name in lavaan syntax, not a column in dat.
# The syntax fixes Y1's loading to one. It contains no treatment regression.
if (requireNamespace("lavaan", quietly = TRUE)) {
  gmm_sem <- do.call(estlatent_gmm,
    c(common, list(measurement_models = "eta =~ 1*Y1 + Y2 + Y3")))
  print(summary(gmm_sem))
  print(gmm_sem$measurement_fits[[1]]$loadings)
  print(gmm_sem$measurement_fits[[1]]$benchmark_intercepts)
} else {
  message("SEM example skipped: install the optional lavaan package to run it.")
}

# A separate, prespecified test of finite-dimensional observed bridge moments.
# It is not a test of the treatment effect and not a full test of the SEM model.
specification <- nsi_spec_test(
  c("Y1", "Y2", "Y3"), "Z", instruments = W, data = dat,
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L)
)
summary(specification)

# A separate second-stage regression example, with two pretreatment covariates.
# True coefficients: intercept 0, Z .4, X_1 .5, X_2 -.3.
set.seed(20261130)
X_1 <- rnorm(n); X_2 <- rnorm(n); Z <- rbinom(n, 1, .5)
eta <- .4 * Z + .5 * X_1 - .3 * X_2 + rnorm(n)
regdata <- data.frame(Z, X_1, X_2, Y1 = eta + rnorm(n),
  Y2 = 1 + 2 * eta + rnorm(n), Y3 = 4 - eta + rnorm(n))
regargs <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  mod = eta ~ Z + X_1 + X_2, covariates = c("X_1", "X_2"),
  instruments = list(Y2 = c("Z", "X_1", "X_2", "Y3"),
                     Y3 = c("Z", "X_1", "X_2", "Y2")),
  data = regdata, n_folds = 3L, seed = 2026)
# Omit assignment_prob in regression mode: the target is a projection.
reg_nonparametric <- do.call(estlatent_gmm, regargs)
summary(reg_nonparametric)
if (requireNamespace("lavaan", quietly = TRUE)) {
  reg_sem <- do.call(estlatent_gmm, c(regargs,
    list(measurement_models = "eta =~ 1*Y1 + Y2 + Y3")))
  print(summary(reg_sem))
  print(coef(reg_sem))
  print(vcov(reg_sem))
  print(confint(reg_sem))
}
