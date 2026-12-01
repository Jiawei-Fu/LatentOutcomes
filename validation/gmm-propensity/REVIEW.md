# Independent review: GMM with estimated assignment probabilities

Review date: November 30, 2026. Package: `LatentOutcomes` 0.4.0.

A separate agent reviewed the extension and wrote the reference calculations,
tests, and simulations. The reviewer did not write the production extension.
No unresolved implementation finding remained within this review's scope.

## Score and inference review

Each outer training sample fits its own propensity model. Predictions from that
model on its training rows enter the representer target `E_train[P * a_hat]`;
predictions on its held-out rows enter both the benchmark score and every bridge
score. The implementation does not substitute the globally assembled OOF
probability vector into an individual training-fold target. Propensity tuning
uses only inner splits of that outer training sample and preserves clusters.

The score remains `s_j = s_0 + (q_j - a) * (Y1 - phi_j)`, with the augmented
benchmark score `s_0`. At the true nuisances, conditional bridge moments imply
`E[Y1 - phi_j | Z, X] = 0`, because every conditioning set includes `Z` and `X`.
Together with the true benchmark arm regressions, this makes the first-order
propensity derivative vanish. The representer balance equation removes the
bridge derivative in the fitted span, and conditional bridge moments remove
the representer derivative. The full centered score therefore supplies the
first-order variance under the relevant consistency and rate conditions.

This reasoning requires valid conditional bridge and treatment-assignment
assumptions, overlap, identification, whole-score consistency, and sufficiently
small nuisance-error products. In addition to bridge times representer error,
estimated propensities introduce propensity times outcome-regression and
propensity times bridge error products. Cross-fitting, CV, or empirical balance
do not by themselves establish these conditions. The review is not a proof of
these assumptions for a user's data. Probabilities are not clipped.

## Independent estimate and standard-error checks

`tests/gmm_propensity.R` passed against the installed package. The helper
`tests/helpers/gmm_propensity_reference.R` independently:

- Fits the penalized logistic likelihood with `optim(method = "BFGS")` in raw
  covariate coordinates, rather than calling the production Newton solver.
- Builds raw indicator or polynomial bridge and instrument matrices and solves
  their IV normal equations and representer constraints directly.
- Reconstructs every held-out score, full score covariance, efficient/equal
  pooling weight, point estimate, IID variance and cluster-summed CR0/CR1 variance.

The reference does not reuse the package's nuisance predictions, fitted bridge
or representer coefficients, basis builders, or covariance/pooling solvers.
Tests cover common and covariate-dependent categorical bridges, continuous
polynomial spans, affine bridges, unequal clusters, Student intervals, oracle
known probabilities, benchmark-only AIPW, and intercept-only estimated
probabilities. A separate target check confirms that each fold uses its own
training-model probability predictions.

Changing the held-out fold's treatment, covariates, and outcomes leaves that
fold's complete trained models, propensity tuning, and bridge tuning unchanged.
Nested propensity folds preserve clusters. Summary methods report estimated
probabilities, retain the fitted object's values and RNG state, and return the
same estimates, SEs and p-values as direct calculations.

## Modest simulation check

The scope was fixed at **100 paired null/alternative datasets**, each with
`n = 800` and seeds **294101 through 294200**. Each dataset was fitted with both
estimated and oracle-known probabilities: **400 total attempted fits**. The
three outer folds use seed 194. There were no failed fits, warnings, exclusions,
replacement seeds, or retries with altered settings.

The data-generating process has `X ~ Uniform(-1,1)` and
`e(X) = plogis(0.2 + 0.7 X)`. The latent outcome has a covariate component,
independent normal noise, and treatment effect `target + 0.25 X`. Its population
ATE is therefore `target`. Three measurements add independent errors and have
valid affine bridges. Benchmark arm regressions are correctly specified as
linear functions of `X`; the propensity model is correctly specified as logistic
linear in `X`. Fits use fixed bridge/instrument settings and a fixed propensity
ridge multiplier `0.01`, scaled by the training sample size to power `1/2`.
Nested-CV behavior is checked separately in the test suite.

| Probabilities | True ATE | Mean estimate | Empirical SD | Mean SE | Reject zero | 95% CI coverage |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Estimated | 0 | 0.00066 | 0.09069 | 0.08110 | 6/100 | 94/100 |
| Oracle known | 0 | 0.00106 | 0.09061 | 0.08071 | 5/100 | 95/100 |
| Estimated | 0.30 | 0.30172 | 0.09111 | 0.08190 | 92/100 | 95/100 |
| Oracle known | 0.30 | 0.30207 | 0.09112 | 0.08148 | 93/100 | 95/100 |

Every fit was also compared with the independent matrix implementation.
Maximum absolute differences were **2.23e-10 for estimates**, **2.63e-11 for
standard errors**, **5.50e-8 for individual scores**, and **1.58e-9 for propensity
predictions**. The small numerical differences arise from the independent
logistic optimizers. Runtime was about 13 seconds on this host.

These 100 replications per cell provide limited calibration evidence, not a
universal guarantee of coverage. Mean SEs were about 10% below the empirical
SDs in both estimated and oracle-known runs; the full summaries retain that
comparison. The estimated-probability null rejection rate has a 95% Wilson Monte
Carlo interval of about 2.8% to 12.5%. No inference is drawn that estimated and
known probabilities must have identical finite-sample behavior. This exercise
does not validate misspecified propensities, weak overlap, or high-dimensional
nuisance learning, and is not a replay of the published NSI tables.

## Reproduce

From the package's parent directory, with `LatentOutcomes` 0.4.0 installed:

```sh
Rscript LatentOutcomes/tests/gmm_propensity.R
Rscript LatentOutcomes/validation/gmm-propensity/run.R
```

- [All attempts and seeds](replications.csv)
- [Monte Carlo summary](summary.csv)
- [Execution report](run_report.txt)
- [Independent test log](tests.log)
- [R session details](session.txt)
