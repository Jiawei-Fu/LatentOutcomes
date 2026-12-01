# Independent GMM estimator review

Review date: November 30, 2026. Package: `LatentOutcomes` 0.3.0.

A separate agent reviewed the equations and implementation of `estlatent_gmm()`
and wrote the independent reference calculations and tests. The reviewer did not
write the estimator implementation. No unresolved correctness finding remained
within this review's scope. This is an implementation review, not a proof of the
assumptions required for a particular application.

## Estimator reviewed

The first stage solves conditional-moment bridge equations for the benchmark
outcome. On every outer training fold, the representer minimizes the empirical
squared instrument function subject to the exact balance equation
`C' eta = E_train[P * a]`, where `C = E_train[B P']` and
`a = Z/e(X) - (1-Z)/(1-e(X))`. Held-out scores are the augmented benchmark
score and `benchmark + (q_j - a) * (Y1 - phi_j)` for each bridge.

The second stage pools these common-mean scores by inverse full covariance
weighting or explicitly requested equal weighting. Clustered weighting uses
covariance of cluster sums, and final covariance applies the requested CR0/CR1
adjustment. The correction makes the score orthogonal to first-stage bridge
perturbations within the fitted span. The estimator does not treat fitted bridge
outcomes as observed outcomes with no first-stage uncertainty.

This is a separate orthogonal-score GMM estimator inspired by the older research
functions, not an exact reimplementation of the legacy SEM/loading estimator or
an automatic consequence of the paper's NSI efficiency theorem. The scope is
known assignment probabilities and conditional bridge moments. Varying
probabilities must be functions of the included covariates. Inference requires
valid moments, overlap, identification, whole-score consistency and appropriate
bridge/representer product-bias rates. Cross-validation and empirical balance
alone do not establish these conditions.

## Findings resolved

1. **Partial linear CV specifications.** A partial candidate such as
   `list(type = "poly")` could pass the affine-model validator but later inherit
   a cubic default from the general CV resolver. Resolved candidate bridge bases
   now remain fixed at degree one throughout explicit linear mode. Tests include
   type-only, degree-only, and partial per-auxiliary specifications.
2. **Varying assignment probabilities outside the conditioning set.** Varying
   probabilities without any included covariates could make the treatment weight
   nonmeasurable with respect to the stated bridge instruments. The GMM interface
   now rejects varying probabilities without covariates and detects conflicting
   probabilities on identical covariate rows. Documentation states the required
   function-of-covariates assumption.

## Independent tests

`tests/gmm.R` passed against the installed package. Its raw matrix reference in
`tests/helpers/gmm_reference.R` uses elementary matrix algebra, raw indicator and
polynomial designs, and raw training data. It does not call the package's bridge,
representer, covariance or pooling solvers and does not reuse fitted nuisance
models to compute expected results.

The tests cover:

- An exact finite-population oracle in every fold: all three score means are
  `1/2`, covariance diagonals are `15/4`, off-diagonals `21/8`, pooling weights
  `1/3`, and pooled root-n variance is exactly `3`.
- Finite-sample categorical bridges, minimum-norm representers, full score
  matrices, efficient and equal GMM weights, point estimates and standard errors.
- Continuous quadratic bridge/cubic instrument spans and affine bridges, checked
  in raw coordinates independently of the package's standardized basis.
- Common and covariate-dependent calibration, raw arm-specific covariate
  regressions, and equivalent vector/function/column probability inputs.
- Unequal-cluster covariance, CR1 Student intervals and singleton-cluster CR0
  equivalence to IID inference.
- Training and nested-CV isolation when evaluation outcomes change.
- Explicit failure for singular efficient covariance; explicitly requested equal
  weights remain available without hidden ridge or dropped score columns.
- Benchmark-only mode, invalid settings, S3 summaries, coefficient and covariance
  extraction, intervals, serialization and summary RNG/object preservation.

The primary implementation agent additionally reported a successful default
continuous-spline nested-CV smoke check (`n=1200`, simulator seed 782004, fit seed
194): both bridges selected bounded natural splines, with estimate `0.05575`
and SE `0.01719`. It also reported exact old-version/new-version NSI replay in
four scenarios after renaming. These are separately performed integration
checks, not part of the independent raw-matrix calculations above.

## Modest new simulation check

Ran **50 paired null/alternative datasets per design**, with `n=800`: categorical
bridges and correctly specified affine bridges. The categorical design uses
`simulate_nsi()` with seeds **782101–782150**; the affine design uses seeds
**783101–783150**. All fits use three folds with fold seed 194 and fixed
first-stage settings. The categorical bridges are saturated; the affine bridges
use an intercept and numeric auxiliary with cubic instrument features. These
settings make independent matrix reconstruction straightforward. They do not
exercise adaptive continuous-sieve inference.

| Design | True effect | Rejections at 5% | 95% Wilson interval | 95% CI coverage |
| --- | ---: | ---: | ---: | ---: |
| Categorical | 0 | 2/50 (4%) | 1.1–13.5% | 96% |
| Categorical | 0.06 | 35/50 (70%) | 56.2–80.9% | 94% |
| Affine | 0 | 2/50 (4%) | 1.1–13.5% | 96% |
| Affine | 0.30 | 46/50 (92%) | 81.2–96.8% | 96% |

All **200 attempted fits succeeded with no warnings**. No attempts were removed,
replaced, or rerun using more favorable seeds. Every fit was compared with the
independent raw-matrix algorithm. Maximum absolute differences were `1.67e-15`
for estimates, `3.47e-16` for standard errors, `1.34e-12` for individual score
values, and `9.11e-15` for weights. Runtime was about 4.4 seconds on this host.

The sample sizes are intentionally modest. These results check implementation
and provide limited calibration evidence for these two designs; they are not
universal size/power guarantees or a replay of the published NSI tables.

## Reproduce

From the package's parent directory with `LatentOutcomes` 0.3.0 installed:

```sh
Rscript LatentOutcomes/tests/gmm.R
Rscript LatentOutcomes/validation/gmm-estimator/run.R
```

- [Raw attempts, seeds and independent differences](replications.csv)
- [Monte Carlo summary](summary.csv)
- [Execution report](run_report.txt)
- [Test execution log](tests.log)
- [R session details](session.txt)
