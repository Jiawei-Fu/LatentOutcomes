library(LatentOutcomes)
dat <- simulate_nsi(800, effect = .06, seed = 42)
cells <- nsi_regression_control(
  basis_grid = list(cells = list(type = "categorical")), penalty_grid = 0
)

adjusted <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = .5, data = dat,
  instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  covariates = "X", covariate_types = c(X = "categorical"),
  bridge_mode = "adjustment_only",
  regression_control = cells, projection_control = cells,
  cv_control = nsi_covariate_cv_control(
    bridge_grid = 0, correction_grid = c(0, .01, .1, 1),
    validation_instrument_basis = list(type = "bounded_ns", df = 8L)
  ),
  seed = 2026
)
summary(adjusted)
