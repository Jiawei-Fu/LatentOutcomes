library(LatentOutcomes)
continuous <- simulate_nsi(800, effect = .06, design = "continuous", seed = 43)
grid <- list(
  linear = list(bridge_basis = list(type = "poly", degree = 1L),
                instrument_basis = list(type = "poly", degree = 1L)),
  quadratic = list(bridge_basis = list(type = "poly", degree = 2L),
                   instrument_basis = list(type = "poly", degree = 2L)),
  natural4 = list(bridge_basis = list(type = "ns", df = 4L),
                  instrument_basis = list(type = "ns", df = 4L))
)
linear <- nsi_regression_control(
  basis_grid = list(linear = list(type = "poly", degree = 1L)), penalty_grid = 0
)
continuous_fit <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z", assignment_prob = .5,
  instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
  covariates = "X", bridge_mode = "adjustment_only", data = continuous,
  regression_control = linear, projection_control = linear,
  cv_control = nsi_covariate_cv_control(
    basis_grid = grid, correction_grid = c(0, .01, .1, 1),
    validation_instrument_basis = list(type = "bounded_ns", df = 8L)
  ), seed = 2026
)
summary(continuous_fit)
