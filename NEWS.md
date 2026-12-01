# LatentOutcomes 0.6.7

* Replaced the bundled PDF tutorial with the supplied 14-page tutorial and
  linked it directly from the README.
* `measurement_types = "auto"` now classifies numeric auxiliaries with at most
  seven distinct observed values as categorical, regardless of the number of
  rows. Factor, text and logical auxiliaries remain categorical under `"auto"`.

# LatentOutcomes 0.6.6

* Rewrote the PDF as a tutorial that develops the paper's latent-outcome
  target, benchmark normalization, and measurement-bridge idea through a
  worked example before introducing the NSI and GMM package workflows.

# LatentOutcomes 0.6.5

* Added opt-in `measurement_types = "auto"` for all auxiliaries or selected
  entries in a named vector. Factors, text and logical values use categorical
  bases. Numeric columns use categorical bases when they have at most ten
  observed values and at least twice as many observations as distinct values.
  Otherwise they use continuous bases. Fitted objects report the resolved
  types in `settings$measurement_types`.

# LatentOutcomes 0.6.4

* Auxiliary measurements default to `"continuous"`. Select `"categorical"`
  explicitly for all auxiliaries or use a named vector for selected measurements.
  Factor, text and logical auxiliaries are numerically coded for continuous
  bridges unless explicitly declared categorical. Auxiliary conversions are
  recorded in `settings$measurement_coding`.
* The first outcome accepts numeric, logical, factor and text inputs. Numeric
  labels retain their values. Logical values use 0/1. Other factors use their
  level order and text uses sorted labels, coded from one. Fitted objects
  record the conversion in `settings$benchmark_coding`.
* Simplified the README introduction and documented the measurement default.
* Spline dimensions adapt to the number of distinct training values, avoiding
  redundant columns for numerically scored binary measurements. Saturated or
  repeated-knot bases use distinct training values to place knots. Basis
  metadata records requested and realized dimensions.
* Missing factor values represented as an explicit NA level are rejected before
  numeric scoring.
* Finite-valued numeric measurements can use categorical instruments when the
  observed support dimensions permit identification. The continuous basis
  option no longer automatically asserts a continuously distributed outcome;
  population identification and fitted-matrix rank remain required.

# LatentOutcomes 0.6.3

* Printed estimates and specification tests omit the general inference and
  assumptions paragraphs. Their fitted objects still expose these fields.

# LatentOutcomes 0.6.2

* Both ATE estimators now default to `assignment_prob = "estimate"`. Supply a
  known design probability to use it. GMM regression with `mod` continues to
  fit the projection without an assignment model.
* Omit `instruments` in `estlatent_nsi()`, `estlatent_gmm()` or `nsi_spec_test()`
  to use treatment and the remaining auxiliary measurements for each bridge.
  Conditional bridges also include the supplied covariates. NSI's
  adjustment-only mode keeps them out of the default sets and requires a known
  assignment probability. Explicit lists select the user's own restrictions.

# LatentOutcomes 0.6.1

* GMM regression assigns unique labels to coefficient columns that share a
  printed name. Confidence intervals can also select coefficients by position on
  older saved fits. Rescaling a covariate's units preserves the regression fit
  and covariance under the corresponding change of units.
* SEM validation recognizes loading and residual covariance parameters fixed by
  equality constraints, including chains of equalities. GMM regression bridge
  tuning records can be inspected with `nsi_tuning()`. Fixed NSI fits that
  fall back to the benchmark correctly report an empty tuning table.
* Specification tests and cross-validation validate instrument dictionary names
  before resolving defaults. Support controls check for unnamed or repeated
  fields. Logical indicators, instruments and covariates default to categorical.
* The revised PDF includes linked paper references, verified examples and
  reproducible build instructions. New validation reports cover clustered
  inference, comparisons with saved simulation results and a two-factor stress test.

# LatentOutcomes 0.6.0

* NSI now uses nonparametric bridges only. Removed custom bridge-formula lists
  and the separate linear first-stage option from both estimators.
* GMM retains nonparametric bridges by default and accepts continuous single-factor
  SEM measurement syntax as its only first-stage alternative. Examples use eta.
* Added `mod = eta ~ Z + X_1 + X_2` for second-stage GMM regression. The target is
  the benchmark-scale linear projection, with full coefficient covariance and
  `summary()`, `coef()`, `vcov()`, `confint()` and `nobs()` support. Without `mod`,
  the known/estimated-probability ATE workflow is unchanged.
* Regression inference uses orthogonal bridge corrections, the regression
  Jacobian and cluster sums when requested. Exact redundant correction directions
  are handled transparently; no covariance ridge is inserted.
* Added benchmark-normalized SEM intercepts and latent means to measurement fits.
* Rewrote the paper-linked PDF, examples and README to distinguish measurement
  syntax (`=~`) from regression formulas (`~`). Added independent algebra and
  simulation checks for regression estimates and standard errors.

# LatentOutcomes 0.5.1

* Added custom bridge-formula lists to `estlatent_nsi(measurement_models=...)`.
  The existing `first_stage="linear"` option remains available. SEM syntax is
  supported only by `estlatent_gmm()`.
* NSI fits and balances its joint correction against the supplied formula
  span, preserving training-only basis state, covariate and cluster handling,
  estimated assignment probabilities, and known-probability adjustment-only
  calibration. CV can tune instrument bases and penalties without replacing
  the formula dictionary.
* Added independent joint-correction estimate/SE tests and updated help,
  README, examples, vignette and the PDF guide.

# LatentOutcomes 0.5.0

* Added `measurement_models` to `estlatent_gmm()`: named bridge-formula lists
  and optional lavaan syntax for continuous single-factor measurement models.
* Custom formulas preserve training-only polynomial/spline prediction state
  and support covariate-dependent calibration. SEM loading/intercept estimates
  define common affine bridges and are retained with fold diagnostics.
* Both options retain debiased GMM scores, estimated-probability support and
  cluster inference. Added independent formula, SEM, estimate and SE checks.
* Expanded the README, help, vignette and PDF guide with both interfaces.

# LatentOutcomes 0.4.1

* Specification tests now report only unadjusted p-values. Removed the
  `p_adjust` argument and `p_adjusted` output column.
* Updated summaries, help, README, and the PDF guide. Summaries of older saved
  test objects retain their original unadjusted p-values.

# LatentOutcomes 0.4.0

* Added `assignment_prob = "estimate"` to `estlatent_gmm()`, using training-only
  ridge logistic propensity fitting and optional nested selection through
  `nsi_propensity_control()`.
* GMM retains held-out propensity predictions and fold-specific models, and
  supports both nonparametric and affine bridges with estimated probabilities.
* Added independent checks of estimates, standard errors, cluster inference,
  and fold isolation for the estimated-propensity GMM estimator.
* Updated the README installation instructions, examples, vignette, and PDF guide.

# LatentOutcomes 0.3.0

* Renamed the package to `LatentOutcomes` and its main NSI entry point to
  `estlatent_nsi()`.
* Added `estlatent_gmm()` for GMM aggregation of cross-fitted, debiased bridge
  treatment-effect scores, with nonparametric bridges by default.
* Added an explicit `first_stage = "linear"` bridge-model option.
* Updated the README, vignette, and practical PDF guide for the new interface.

# nsi 0.2.0

* Added `nsi_spec_test()`: separate unpenalized two-step GMM tests of
  prespecified bridge moments, including joint covariance, per-bridge Holm
  adjustment, clustered moment covariance, and explicit non-testable cases.
* Improved `summary(fit)` with printed confidence intervals, reference
  distributions, and benchmark estimates and standard errors.
* Added a practical PDF guide and independent specification/summary tests.

# nsi 0.1.0

* First standalone release implementing the final Fu and Green NSI estimator.
* Joint bridge corrections, categorical and continuous bases, nested tuning,
  covariate adjustment, and reproducible simulation examples.
* Known and estimated propensities, cluster-preserving folds, and cluster
  influence-function inference through `nsi()`.
* Installed-package algebra, isolation, validation, and serialization tests.
