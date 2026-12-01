library(LatentOutcomes)

# The paper's five-category design; true benchmark-scale effect = 0.06.
dat <- simulate_nsi(n = 800, effect = .06, seed = 42)

fit <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"),       # benchmark first
  treatment = "Z",
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  data = dat,
  seed = 2026
)

# Defaults estimate each training fold's treatment probability and use
# (Z, Y3) to calibrate Y2 and (Z, Y2) to calibrate Y3.
# Supply assignment_prob = .5 to use the known probability in this simulation.
summary(fit)
coef(fit)
confint(fit)
fit$benchmark                         # benchmark using the same outer folds
fit$diagnostics$folds                 # inspect every training fallback
nsi_tuning(fit)
