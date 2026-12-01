# Independent measurement-model review

Reviewed package version 0.5.0. This review covers the two new
`estlatent_gmm(measurement_models=...)` interfaces: per-auxiliary bridge formulas
and a continuous single-factor lavaan CFA. The independent reviewer wrote the
reference calculations and tests and did not edit production R code.

## Method review

A one-factor model with benchmark loading one has
`Yj = nu_j + lambda_j * eta + epsilon_j`. Its affine bridge is
`phi_j(y) = nu_1 + (y - nu_j) / lambda_j`. A nonzero latent mean does not change
this relation. These are calibrated measurement functions, not predicted factor
scores. Estimating loadings and intercepts on each outer training fold gives
derivatives in the span `(1, Yj)`. The existing representer equations against
that span orthogonalize their first-order contribution to the effect score.

This justification requires the conditional bridge moment restrictions. A CFA
covariance model alone does not establish conditional mean independence. The
implementation retains this assumption and rejects declared residual
covariances between an instrument measurement and either the benchmark or the
auxiliary for that bridge. Safe correlations can remain when the conditioning
sets exclude the affected measurements. Scientific instrument validity and
completeness are not certified by these checks.

Formula models use a finite, prespecified span fitted by the existing IV bridge
equations. Training polynomial coefficients, spline knots, categorical levels,
contrasts, and design columns must be reused on held-out observations. The tests
exercise this requirement and reject nested stateful transforms that R cannot
automatically freeze.

## Deterministic checks

The complete `tests/measurement_models.R` script passes. This base-R test script
does not use a framework with an assertion counter, so no assertion count is
claimed. Its coverage includes:

- Independent raw-coordinate IV bridge, representer, GMM weight, full score
  covariance, estimate, and standard-error calculations.
- Exact agreement between custom affine formulas and the existing linear
  first stage; transformed `asinh` bridges; frozen orthogonal polynomials and
  natural splines; covariate interactions; numeric categories treated as factors.
- Outer-fold isolation: changing held-out outcomes leaves that fold's trained
  bridge dictionary and coefficients unchanged. CFA comparisons omit only the
  opaque lavaan object with elapsed timing fields; all stored model metadata and
  fitted coefficients remain identical.
- Estimated assignment probabilities: independent ridge-logistic fitting,
  train-model probabilities in representer targets, held-out probabilities in
  effect scores, and independent complete estimates/SEs for both new branches.
- Unequal clusters: complete covariance reconstruction, CR1 correction, and
  Student-t confidence intervals for both branches.
- Formula CV cannot replace the user's dictionary; permitted bridge-penalty CV
  preserves the dictionary. Invalid variables, callbacks, nested stateful
  transforms, missing formulas, and conflicting settings are rejected.
- For three independent-error indicators, an analytic covariance oracle uses
  `lambda_2 = S23 / S13`, `lambda_3 = S23 / S12`, and training sample means for
  intercepts. It independently reproduces all CFA bridge and representer
  predictions, effect scores, estimates, covariances, and SEs.
- Direct training-sample lavaan comparisons for fixed loadings; equality loading
  constraints; safe correlated residuals with four measurements; rejection of
  unsafe conditioning sets, multiple factors, structural regressions, invalid
  anchoring, categorical SEM outcomes, and unsupported calibration.
- `summary()` exposes the same estimate and SE as the fitted object.

The review found one production issue during development: the continuous-X
default penalty override unintentionally applied to custom covariate-dependent
formulas. The implementation agent corrected that override, and independent
unpenalized IV equivalence now passes. No unresolved implementation blocker was
found within the supported interface.

## Initial bounded Monte Carlo

`run.R` uses 50 replications for each of two targets (0 and 0.3), with both
interfaces fitted to every generated data set: 200 attempts in total. All 200
completed without warnings. The data-generating process is `mm_generate()` in
the independent helper: randomized `Z ~ Bernoulli(0.5)`, independent
`X ~ Uniform(-1,1)`, latent outcome `target * Z + 0.4 * X + N(0,1)`, and three
independent unit-variance measurement errors. Loadings are `(1,0.8,1.3)` and
intercepts `(0,0.5,-1)`. The effect target is on the benchmark scale.

Each sample has n=800. Seeds are 395101 through 395150, reused across targets
and branches to make comparisons paired. Assignment probability is known 0.5.
Fits use three outer folds with fold seed 395, degree-one polynomial instrument
features, no nuisance tuning, no covariate regression, and efficient GMM pooling.
The formulas are `list(Y2=~Y2,Y3=~Y3)`; CFA syntax is
`eta =~ 1*Y1 + Y2 + Y3`.

| Branch | Target | Rejection rate | 95% rejection-rate Wilson interval | Empirical SD | Mean SE | 95% coverage |
|---|---:|---:|---:|---:|---:|---:|
| Formula | 0 | 16.0% | 8.3%–28.5% | 0.10046 | 0.08300 | 84.0% |
| CFA | 0 | 16.0% | 8.3%–28.5% | 0.09965 | 0.08334 | 84.0% |
| Formula | 0.3 | 88.0% | 76.2%–94.4% | 0.10254 | 0.08384 | 84.0% |
| CFA | 0.3 | 88.0% | 76.2%–94.4% | 0.10187 | 0.08410 | 84.0% |

This initial null rejection rate was materially above 5%; it was not accepted
as evidence of calibrated inference. An independent known-mean
Horvitz–Thompson benchmark on the same 50 null samples also rejected 14% of the
time, with empirical SD 0.12409 versus mean SE 0.10173. This suggested that the
seed block itself merited investigation. The original results remain unchanged
in `replications.csv`, `summary.csv`, and `run_report.txt`.

For every initial fit, a separate raw-coordinate or analytic-CFA reconstruction
agrees with production code. Maximum absolute differences are 1.24e-8 for the
estimate, 2.69e-9 for the SE, 1.63e-6 for individual scores, and 5.34e-8 for GMM
weights. This verifies the implementation, independently of Monte Carlo
calibration.

## Prespecified calibration follow-up

`followup-plan.txt` was saved before running `followup.R`. It specifies 250 new
null samples at n=800 (seeds 396001–396250), and 250 at n=3200 (seeds
397001–397250), using exactly the same data-generating process, nuisance
settings, and two APIs. All 1,000 attempted fits completed without warnings.
Every attempt and the two baseline comparisons are retained in
`followup-replications.csv`.

| Branch | n | Null rejections | Rate | 95% Wilson interval | Empirical SD | Mean SE | 95% coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Formula | 800 | 12/250 | 4.8% | 2.8%–8.2% | 0.08311 | 0.08221 | 95.2% |
| CFA | 800 | 12/250 | 4.8% | 2.8%–8.2% | 0.08284 | 0.08253 | 95.2% |
| Formula | 3200 | 10/250 | 4.0% | 2.2%–7.2% | 0.03948 | 0.04113 | 96.0% |
| CFA | 3200 | 9/250 | 3.6% | 1.9%–6.7% | 0.03941 | 0.04118 | 96.4% |

Benchmark AIPW rejection was 5.6% at n=800 and 1.6% at n=3200; the independent
known-mean Horvitz–Thompson benchmark gave 5.6% and 2.0%. Thus the extreme initial
null result did not persist in either new block. The follow-up supports SE
calibration in this tested design, with Monte Carlo uncertainty; it does not
establish calibration for arbitrary measurement models or data distributions.
Maximum absolute follow-up oracle differences are 9.43e-9 for estimates,
3.06e-9 for SEs, 1.53e-6 for individual scores, and 6.78e-8 for weights.

## Scope and reproducibility

The 1,200 Monte Carlo fits all use known assignment probability 0.5, independent
rows, and affine measurement models. Estimated-propensity and clustered cases
are verified by the deterministic independent calculations above, not by this
new Monte Carlo. Nonlinear formula predictions are verified algebraically; this
run does not claim their general inferential calibration. These are package
extension checks, not additional reproductions of the paper's tables.

Artifacts include the scripts, independent test helper, raw attempts, summaries,
logs, original run session information, and saved follow-up plan. Lavaan 0.6.21
was installed. On this host its unconditional CPU detection fails inside the
sandbox, so the CFA commands ran with the authorized external R process. No
namespace or dependency code was patched.

From the repository parent with the package and optional lavaan installed:

```r
source('LatentOutcomes/tests/measurement_models.R')
source('LatentOutcomes/validation/measurement-models/run.R')
source('LatentOutcomes/validation/measurement-models/followup.R')
```
