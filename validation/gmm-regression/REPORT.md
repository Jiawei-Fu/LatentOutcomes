# Independent regression GMM validation

This is a bounded check of the new `mod` interface, not a reproduction of all
paper simulations and not a general guarantee of finite-sample inference.

## Prespecified experiment

There are 120 paired datasets of 1,200 independent observations. Dataset seeds
are 2026113001 through 2026113120, with no discarded or replacement seeds.
Treatment is Bernoulli(0.5), the two covariates and all disturbances are
independent standard normal variables, and

```
eta = 0.4 Z + 0.5 X1 - 0.3 X2 + u
Y1 = eta + e1
Y2 = 1 + 2 eta + e2
Y3 = 4 - eta + e3
```

Each dataset is fitted twice using `mod = eta ~ Z + X1 + X2`: once with
nonparametric bridge machinery restricted to a prespecified degree-one
polynomial sieve and zero bridge penalty, and once with
`measurement_models = "eta =~ 1*Y1 + Y2 + Y3"`. The linear sieve is correctly
specified for this DGP; these results do not validate nonlinear approximation
or adaptive basis selection. Both methods use the same three outer folds,
fixed degree-one tensor instrument features, and `cross_validate = FALSE`.
Each auxiliary's instrument set contains treatment, both covariates, and the
other auxiliary. No assignment probabilities enter the regression estimand.

All **240 fits succeeded**. Every fit and coefficient is retained in the CSV
files, including failure fields. `run-validation.R` reproduces the experiment
from package source; `session-info.txt` records R and lavaan versions.

## Results

`SE/SD` is the mean reported standard error divided by the empirical standard
deviation of the 120 estimates. The last column is a 95% Wilson Monte Carlo
interval for the observed coverage probability, not an interval for a model
coefficient. Bias MCSE is empirical SD divided by the square root of 120.

| First stage | Coefficient | Bias (MCSE) | Empirical SD | Mean SE | SE/SD | 95% coverage | MC interval for coverage |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nonparametric sieve | Intercept | -0.00104 (0.00427) | 0.04680 | 0.05154 | 1.101 | 99.17% | 95.43–99.85% |
| SEM | Intercept | -0.00090 (0.00427) | 0.04678 | 0.05163 | 1.104 | 99.17% | 95.43–99.85% |
| Nonparametric sieve | Z | -0.00129 (0.00591) | 0.06470 | 0.06289 | 0.972 | 94.17% | 88.45–97.15% |
| SEM | Z | -0.00155 (0.00590) | 0.06459 | 0.06318 | 0.978 | 95.00% | 89.52–97.69% |
| Nonparametric sieve | X1 | 0.00333 (0.00309) | 0.03385 | 0.03383 | 1.000 | 96.67% | 91.74–98.70% |
| SEM | X1 | 0.00309 (0.00309) | 0.03386 | 0.03394 | 1.002 | 95.83% | 90.62–98.21% |
| Nonparametric sieve | X2 | 0.00031 (0.00304) | 0.03328 | 0.03205 | 0.963 | 92.50% | 86.36–96.00% |
| SEM | X2 | 0.00043 (0.00304) | 0.03326 | 0.03219 | 0.968 | 94.17% | 88.45–97.15% |

The treatment estimates have small bias in this experiment and reported SEs
within about 3% of their empirical SDs. The intercept intervals are
conservative in this run, with mean SE about 10% larger than empirical SD and
99.17% coverage. The nonparametric X2 interval covers in 92.5% of datasets.
Monte Carlo uncertainty is substantial with only 120 paired datasets; these
results should not be described as uniformly nominal coverage. No settings or
seeds were changed after inspecting these outcomes.

## Independent algebra checks

`audit-algebra.R` separately verifies:

- Saturated finite instruments, for which the representer equals the
  regressor, reduce to benchmark OLS and its HC0 covariance.
- The full stacked moment operator reproduces the reported covariance.
- Changing a regressor's units transforms estimates and covariance correctly.
- Unequal-size cluster covariance equals the directly calculated CR1
  covariance of cluster influence sums, with 156 reference degrees of freedom
  for 157 clusters.
- On an independently constructed matrix problem, the control-variate
  formula equals direct efficient stacked GMM for both coefficients and the
  sandwich covariance.

All discrepancies were below 1e-10; observed maxima were of order 1e-15 or
smaller. These deterministic checks complement the Monte Carlo experiment.
