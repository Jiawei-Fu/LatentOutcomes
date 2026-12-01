library(LatentOutcomes)
set.seed(2026)
n <- 1200
Z <- rbinom(n, 1, .5)
eta <- runif(n, -.5, .5) + .4 * (Z - .5)
dat <- data.frame(Z = Z, Y1 = eta + rnorm(n, sd = .4),
  Y2 = factor(ifelse(runif(n) < (1 + eta) / 2, "yes", "no")),
  Y3 = eta + rnorm(n, sd = .4), W = eta + rnorm(n, sd = .4))
# Bridges: phi2(no)=-1, phi2(yes)=1, phi3(y)=y. True effect is .4.
# W supplies continuous identifying variation for Y3.
fit <- estlatent_nsi(c("Y1", "Y2", "Y3"), "Z", .5,
  instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "W")),
  data = dat, measurement_types = c(Y2 = "categorical", Y3 = "continuous"),
  bridge_basis = list(Y3 = list(type = "poly", degree = 1L)),
  instrument_basis = list(type = "poly", degree = 1L),
  cross_validate = FALSE,
  control = nsi_control(bridge_penalty = 0, correction_penalty = .01,
                        failure_action = "error"), seed = 100)
summary(fit)
