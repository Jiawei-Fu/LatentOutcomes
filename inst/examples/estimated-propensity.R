library(LatentOutcomes)
dat <- simulate_nsi(800, effect = .06, seed = 42)
estimated <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = "estimate", covariates = "X",
  covariate_types = c(X = "categorical"), data = dat,
  instruments = list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2")),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  seed = 2026
)
range(estimated$propensity_predictions)
