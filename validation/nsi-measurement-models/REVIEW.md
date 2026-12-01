# Independent review of custom NSI bridges

Reviewed November 30, 2026, for the 0.5.1 extension. The independent reviewer
wrote `tests/nsi_measurement_models.R` and
`tests/helpers/nsi_measurement_models_reference.R` without editing production
estimation code. The expanded test script passes against an isolated installed
package. Its output is retained in `tests.log`; the final release's complete
package-check result is recorded separately in the top-level `REVIEW.md`.

## Method and inference

For an auxiliary measurement, a custom formula defines the finite bridge span
`phi_j = P_j theta_j`. NSI retains its joint correction program: write the
correction weight as `v_j = B_j beta_j` and impose
`E_train[P_j B_j'] beta_j = 0`. This balance equation removes the first-order
effect of estimating the bridge coefficients in the specified span. The
correction coefficients minimize the joint completed-score second moment plus
the squared-weight penalty, preserving covariance across auxiliary corrections.
They are not the scalar pooling weights from `estlatent_gmm()`.

The independent reference fits bridges in raw coordinates using IV normal
equations, constructs null spaces with base R QR decomposition, solves the
joint penalized normal system, predicts held-out corrections and reconstructs
the full score covariance. No production bridge, correction, prediction or
variance helper is called. An existing independent ridge-logistic reference
supplies estimated probabilities for that test case.

In conditional mode the correction-fitting target remains the weighted
benchmark residual. In adjustment-only mode the reference independently fits
each arm's regressions of the residual instrument features on the covariates,
projects those features and uses the full centered benchmark contribution as
the fitting target. The held-out full score always includes the conditional
treatment contrast. Cluster inference uses cluster sums of that full centered
score, with the requested CR0/CR1 multiplier and Student-t reference.

These calculations require valid bridge restrictions, appropriate assignment
and overlap assumptions, identification, whole-score consistency and the
relevant nuisance-bias rates. Finite matrix rank does not establish population
validity. Estimated probabilities remain restricted to conditional mode;
NSI's correction objective is row weighted and does not claim general cluster
efficiency.

## Independent checks

The single base-R script has no assertion counter. It checks:

- Custom affine formulas against both raw-coordinate IV/NSI calculations and
  the existing linear first stage on identical outer folds.
- Inverse-hyperbolic-sine bridge transforms, with independently reconstructed
  bridge predictions, correction weights, full scores, estimates and SEs.
- Frozen orthogonal-polynomial and natural-spline prediction state, and a
  second spline case with explicitly fixed knots and boundary knots.
- Outer-fold isolation: changing held-out outcomes leaves the corresponding
  training fit unchanged.
- Covariate-dependent formula interactions, with the exact supplied bridge
  span used in both coefficient fitting and correction balance.
- Adjustment-only projections and the full centered optimization target.
- Independently fitted ridge-logistic assignment probabilities and complete
  NSI score/variance reconstruction.
- Unequal cluster sizes, intact cluster folds, CR0/CR1 standard errors and
  Student-t intervals.
- Preserved formula dictionaries during nested tuning, including independent
  final-fit calculations at the selected correction penalties.
- Numeric measurement categories represented by factor contrasts.
- Continuous finite-dimensional bridges identified by finite instruments.
- `summary()` coefficient and SE extraction; rejection of SEM syntax for NSI,
  conflicting first-stage/basis settings, invalid formula variables, and
  estimated probabilities with adjustment-only mode.

Numerical comparisons use `all.equal()` tolerances of `2e-8`, or `2e-7` for
expanded bases and nuisance calculations. They compare complete score vectors
and corrections as well as the final estimates and variances. All checks pass.

The review identified a custom-formula diagnostic prediction issue during
development: the old enriched-balance code attempted to predict a formula
basis with the univariate-basis helper. The implementation agent corrected it
to use the frozen formula design already constructed for evaluation. The
polynomial/spline and categorical tests exercise the corrected path. No
unresolved implementation blocker was found in the supported interface.

## Spline scope and limits

Frozen prediction state prevents evaluation-fold leakage, but is not a
general proof of inference validity. Null-space balance covers coefficient
perturbations in the fitted span. Polynomial centering or orthogonalization
does not change a fixed-degree polynomial span; data-selected natural-spline
knots or boundaries generally do change the spline span. Their estimation
derivatives need not be balanced by the fitted coefficient directions.

For a fixed finite-dimensional spline model, prespecify both `knots` and
`Boundary.knots`. Using `ns(df=...)` instead requires additional
approximation/knot-stability conditions sufficient to make the remaining
bridge bias negligible at the root-n scale. Cross-fitting alone does not
establish those conditions. The spline tests here verify algebra and frozen
prediction, not confidence-interval calibration for arbitrary spline models.

No new Monte Carlo or paper-table reproduction is claimed for this extension.
The evidence here is an independent reconstruction of estimates and standard
errors plus regression, isolation and interface tests. Earlier simulations
remain documented in their own validation directories.

Run from the repository parent after installing the package:

```r
source('LatentOutcomes/tests/nsi_measurement_models.R')
```
