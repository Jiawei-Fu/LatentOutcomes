# Independent review and validation

## Supplied tutorial replacement (December 2026)

The supplied 14-page PDF replaced the previous generated guide at
[`inst/guides/LatentOutcomes-package-guide.pdf`](inst/guides/LatentOutcomes-package-guide.pdf)
and the standalone output copy. Both copies and the PDF embedded in the source
archive have the supplied file's SHA-256 digest
`29abf2de4959434b83378ee8ee105707ed50b30d8bb536e5d7630ab90ddb5107`.
The README now links directly to this tutorial. Every page was rendered and
visually inspected. An independent audit ran all six estimator examples against
local 0.6.7 source; printed estimates, standard errors, confidence intervals,
weights, and loadings matched the tutorial. The PDF's Git commit reference
could not be checked against this workspace because it has no Git history.
The final archive passed `R CMD check --as-cran` with zero errors, zero warnings,
and the same three local NOTEs recorded below. Its SHA-256 digest is
`3b0c104d08354f5abbaee585253fa40180d3f747e6b53f448b2d255f7df36b33`.
The earlier 15-page tutorial checks below describe the previous guide.

## LatentOutcomes 0.6.7

Automatic numeric measurement typing now uses a seven-distinct-value cutoff
without a row-count requirement. The [input tests](tests/defaults.R) cover seven
values observed in nine rows, the seven/eight-value boundary, noninteger numeric
labels, and factor, text, and logical inputs. They compare inferred types with
explicit declarations in NSI, GMM, and specification testing. All tests passed.

The revised 15-page tutorial was rendered and visually checked on the changed
page. Both PDF copies agree, and all nine copyable tutorial code blocks passed
against 0.6.7. The release archive passed `R CMD check --as-cran` on macOS with
R 4.4.1. All 12 test scripts, the vignette, four README analyses, and eight
installed example scripts passed. The check reported zero errors, zero warnings,
and three NOTEs concerning submission metadata, clock verification, and the
host's HTML checker. Archive SHA-256:
`a77bdf4b5d4d87dc7bea8428f1fdefe1533ec95d2c42dd3939a44073b5b046a7`.

## LatentOutcomes 0.6.6

The 15-page [tutorial](inst/guides/LatentOutcomes-package-guide.pdf) now develops
the paper's target, benchmark normalization, measurement bridges, observable
identification conditions, joint NSI correction, and cross-fitting before
showing NSI, GMM, SEM, regression, and specification-test calls. A paper reviewer
checked the equations, source locations, categorical bridge values, and which
features are package extensions. All 15 pages were rendered and visually
inspected. The tutorial's nine copyable R code blocks ran without errors or
warnings using the 0.6.6 source.

The final archive passed `R CMD check --as-cran` on macOS with R 4.4.1. All
12 test scripts and the vignette passed, with zero errors and zero warnings.
Three NOTEs concern submission metadata, clock verification, and the host's
HTML checker. The archive installed successfully, and its 71 source, test,
manual, example, and documentation files matched the source tree byte-for-byte.
The embedded PDF matches the standalone tutorial. Archive SHA-256:
`16d987236943d9d077a1cf8009f40d1341f2aaf7638a5de58f8dca40b3f92c51`.

## LatentOutcomes 0.6.5

The [input tests](tests/defaults.R) compare automatic and explicit measurement
types for NSI and GMM ATE estimates, covariance matrices, and specification test
results. They also exercise mixed named declarations, factor, text and logical
columns, and the numeric rule at ten and eleven distinct values. The first
outcome's scoring and the existing continuous default retain their prior
behavior. The README simulation gives the same estimates and standard errors
with automatic and explicit categorical types. A GMM SEM fit with continuous
inputs agrees with the explicitly continuous fit, and an automatically
classified categorical input produces the expected SEM error.

The 0.6.5 archive passed `R CMD check --as-cran` on macOS with R 4.4.1. All
12 test scripts, four README analyses, eight installed examples, and the
vignette passed. The check reported zero errors and zero warnings. Three NOTEs
concerned submission metadata, clock verification, and the host's old HTML
checker. The 13-page guide was rendered and visually inspected, and all its
worked examples reproduced the 0.6.4 numerical outputs. Archive SHA-256:
`e0df953909f227875d1c1c4ad7b7cb28ecc12432aa991a3dcc81a4c053c10678`.

## LatentOutcomes 0.6.4

The [input tests](tests/defaults.R) compare omitted, `NULL`, scalar and named
measurement types. Nonnumeric auxiliaries receive continuous bridges after
numeric coding by default and categorical bridges only after an explicit
declaration. Automatic instruments, raw explicit instrument frames and
correctly scored instrument frames produce identical estimates and covariance
matrices; mismatched scores are rejected. The tests also compare nonnumeric first
outcomes with manually scored numeric data for NSI, GMM ATE, GMM regression
and specification testing. Coefficients and covariance matrices agree, and
serialized fits retain the coding metadata. The existing factor-based test
fixtures now declare their auxiliary types explicitly.

An independent reviewer checked scoring, instrument consistency and finite
support handling. The review found and fixed an explicit-NA factor-level case
and redundant default spline columns for binary measurements. Tests cover
full-rank splines on small and skewed supports, frozen prediction maps, and
binary measurement fits with known or estimated assignment probabilities.
Finite numeric measurements retain continuous bases; instrument support checks
and matrix-rank checks still apply. The 13-page guide was rendered and visually
reviewed, and its executed examples reproduce the previous numerical results.

The 0.6.4 source archive passed `R CMD check --as-cran` with all 12 test scripts,
zero errors and zero warnings. The three NOTEs concern new-submission metadata,
clock verification and the host's old HTML Tidy parser. An installation of that
archive also passed all four README analyses and eight installed example scripts.
The archive's 71 source, test, documentation and example files were compared
byte-for-byte with the reviewed source; three vignette files were generated
during the build. Archive SHA-256:
`fd4ee6b6ca8e66570a8491495821a8bd72adeb2c1db4585a0675b93c4246fc34`.

## LatentOutcomes 0.6.3

The [print-method regression tests](tests/summary.R) cover NSI, GMM ATE,
GMM regression, the low-level measurement-bridge estimators and the
specification test. For NSI, GMM ATE, GMM regression and the specification
test, saved summaries from 0.6.2 printed the same results with only the final
methodological paragraph removed. The updated guide's five model fits and
specification test reproduced the 0.6.2 numerical results.

## LatentOutcomes 0.6.2

The [default-argument tests](tests/defaults.R) compare abbreviated calls with
their explicit equivalents for estimated and known assignment probabilities,
conditional and adjustment-only NSI, benchmark-only analyses, custom instrument
sets and specification tests. The [GMM regression tests](tests/gmm_regression.R)
cover the formula mode. Without pretreatment covariates, each held-out row's
estimated assignment probability matched the treated fraction in its training
fold. On the README dataset, default NSI estimated 0.05990 (SE 0.02253)
and default GMM estimated 0.06012 (SE 0.02280).

The [clustered simulation](validation/release-audit/REPORT.md) was rerun on
the original 128 datasets with automatic instruments throughout. The two
estimated-probability estimators also omitted `assignment_prob`. All 768 fits
succeeded. The 1,536 coefficient records (including SEs and interval endpoints)
and all 256 specification-test records were byte-identical to the saved
explicit-argument run. With the package installed, run
`Rscript validation/release-audit/run.R --defaults` from the source root to
write the replication records to `validation/release-audit/defaults-results/`.

The 16-draw paper replay used the archived randomization probabilities and
conditioning sets. All 16 fits completed and agreed with archived estimates,
SEs and interval endpoints within 4.45e-16. Independent compatibility checks
also matched 0.6.1 for explicit arguments, including known propensity functions
and treatment columns with nonstandard names. The updated PDF guide's seven
executable blocks reproduced its example values.

The 0.6.2 release archive passed `R CMD check --as-cran` on macOS with R 4.4.1.
All 12 test scripts passed, along with the vignette, four README analyses and
eight installed example scripts. The check reported zero errors, zero warnings,
and three NOTEs concerning new submission metadata, clock verification and the
host's HTML Tidy parser. Archive SHA-256:
`1bd32dfdb6e723b51972cd2c0bdbbd5fac3f777c9b0a17fb6303524be64f7979`.

## LatentOutcomes 0.6.1

### Estimators and inference

Independent reviewers checked the package's NSI and GMM paths, including
held-out fold isolation, known and estimated assignment probabilities,
cluster covariance reconstruction and GMM regression with both first stages.
The audit reproduced a GMM confidence interval bug when two design columns
had the same printed name. Regression coefficients now have unique labels,
and positional interval requests also work on older saved fits. Rescaling a
regressor now preserves the fit, covariance and reported numerical rank after
accounting for the change in units. SEM validation also recognizes loadings
and residual covariances fixed by equality constraints.

Specification tests and bridge tuning now reject misspelled instrument
dictionary names. Support controls reject duplicate and unnamed fields.
Logical measurements, instruments and covariates receive categorical
dictionaries by default. GMM regression exposes its bridge tuning results, and
fixed NSI fits correctly return an empty tuning table even when a fold falls
back to the benchmark. Each fix has a regression test.

### Simulation and paper replay

The [clustered simulation and paper replay](validation/release-audit/REPORT.md)
records 768 estimates on 128 independent datasets, 256 raw specification tests
and 16 recomputed paper draws. Across the four ATE methods the true effect was
0.3 and absolute bias ranged from 0.0018 to 0.0098. Empirical 95% coverage
ranged from 97.7% to 99.2% for the ATE, and from 91.4% to 92.2% for the
regression interaction. Both regression methods had 96.1% coverage for the
treatment coefficient at X = 0. The report includes all attempts and Monte
Carlo uncertainty. Paper replay differences were at most 4.44e-16.

The separate [two-factor stress test](validation/extra-factor/REPORT.md) shows
what happens when an extra latent factor shifts the auxiliaries. Adding X to
the regression left first-stage predictions unchanged. With a true treatment
coefficient of 2, the adjusted benchmark-only estimate averaged 1.996 and
the GMM estimate using a degree-one bridge sieve averaged 1.144. Only 16 of 80
single-factor SEM fits were admissible, averaging 1.131 for those returned.

### PDF guide

The [guide](inst/guides/LatentOutcomes-package-guide.pdf) distinguishes the
paper's NSI ATE from the package's GMM regression extension, explains the
benchmark normalization in each treatment arm, and separates SEM measurement
syntax from second-stage regression syntax. An independent reviewer inspected
all 13 rendered pages, verified 20 paper-page links and ran the printed worked
examples. The [build instructions](validation/package-guide/README.md) include
the code used to populate the guide's tables.

### Installable archive

The final 0.6.1 tarball passed `R CMD check --as-cran` on macOS with R 4.4.1
and lavaan 0.6.21. All 11 test scripts, the help examples, the vignette rebuild
and the PDF manual check passed. The result was 0 errors, 0 warnings and
3 NOTEs covering new-submission metadata, unavailable clock verification and
the host's 2006 HTML Tidy parser flagging HTML5 markup in the R-generated help.
The [public-example check](validation/release-audit/check-examples.R) covers
all four analysis blocks in the GitHub README and all eight installed example
scripts. Installation and removal commands are skipped. The archive used for
the simulation audit reproduced all simulated estimates, standard errors,
interval endpoints and specification-test results from the preceding run
exactly. The two-factor simulation CSVs also matched byte for byte. The
GitHub README rebuild changes only the README and the packaging timestamp.

Archive SHA-256: `691a326d8513da165426a2cad557371037fc1d2094bf55903a7904d7fef47681`.

## LatentOutcomes 0.6.0

NSI now uses nonparametric bridges only. GMM keeps nonparametric bridges as its
default and permits SEM measurement syntax as its only alternative. The latent
outcome is called eta in examples. Removed public options fail explicitly.

The new `mod = eta ~ Z + X1 + X2` branch estimates all coefficients of a
benchmark-scale linear projection, with a full orthogonal GMM sandwich.
Independent agents reviewed the statistical design, implementation, interfaces,
and paper-linked PDF. The [regression review](validation/gmm-regression/REVIEW.md)
and [simulation report](validation/gmm-regression/REPORT.md) provide reproducible
checks. Direct raw IV, vector-GMM, random-design sandwich, cluster CR0/CR1,
regressor-unit invariance, SEM, and training-fold isolation checks passed.
A redundant-instrument edge case exposed potential amplification of numerical
roundoff; the implementation now screens numerical zero contrasts before rank
normalization and reduces exactly to OLS/HC0 in that case.

All 240 prespecified simulation fits succeeded (120 paired datasets, n=1200).
For the treatment coefficient, NP/SEM biases were -0.00129/-0.00155, empirical
SDs 0.06470/0.06459 and mean SEs 0.06289/0.06318; 95% interval coverage was
94.17%/95.00%. Across coefficients coverage was 92.5%-99.17%; intercept SEs were
about 10% above empirical SD and coverage was 99.17% in both modes. This limited
single-factor simulation does not establish generally nominal coverage.

The thirteen-page guide uses eta consistently, distinguishes `=~` measurement
syntax from `~` regression syntax, maps the package to the paper, and explains
benchmark normalization, uncertainty and the different estimands. Its NSI,
nonparametric GMM, SEM-GMM and two regression examples ran without failures or
fallbacks. Existing installation instructions and raw specification p-values
are preserved. Earlier validation below is retained as release history.

`R CMD build` and `R CMD check --as-cran` completed successfully: all eleven test
scripts, examples and vignette checks passed; 0 errors and 0 warnings. Three
NOTEs concern new-submission maintainer metadata, an unavailable current-time
verification service, and the host's obsolete HTML Tidy checker rejecting
R-generated HTML5. All thirteen final PDF pages were visually inspected; the
footer version was corrected to 0.6.0. The checked archive matches the final
R code, tests, generated help, README, examples, vignette source and PDF.



## Historical PDF revision for 0.5.1, November 30, 2026

The 0.5.1 guide was rewritten as a twelve-page explanation linked to the final
paper (arXiv:2604.08681v4). It separates the latent measurement model, the
observed bridge functions, and the final NSI/GMM estimator; explains the
overloaded `measurement_models` argument; and traces CFA loadings/intercepts
through benchmark-scale bridges into the GMM effect estimator. The paper's
assumptions, equations and printed page numbers are identified throughout.
It also distinguishes the centered CFA factor from the paper's benchmark-scale
latent outcome, and distinguishes estimating contributions from factor scores.

Two independent agents checked conceptual clarity and the paper crosswalk.
All twelve rendered pages were inspected. A new continuous worked example
(n=1200, true effect 0.4) was run for the six NSI/GMM first-stage combinations
shown in the supporting script, without warnings or fallbacks. The default
NSI estimate was 0.44591 (SE 0.06422); SEM-GMM gave 0.43400 (SE 0.06563).
The separate prespecified bridge test gave J=4.64891, df=4, p=0.32525.
The example is included as `inst/examples/paper-guide.R`. These are executed
illustrations, not new simulation-calibration claims or paper-table replays.

This revision changes documentation and examples only. The estimator R code,
generated help and test scripts are unchanged from the checked 0.5.1 release
below. The packaged PDF and archive were refreshed to include the new guide.

## Historical release: LatentOutcomes 0.5.1

Reviewed November 30, 2026. `estlatent_nsi()` now accepts named lists of custom
bridge formulas through `measurement_models`, in addition to its existing
`first_stage="linear"` option. NSI retains its joint null-space correction;
SEM measurement-model strings remain exclusive to GMM. Existing nonparametric
and linear routes are unchanged. Custom models use the design engine and its
covariate CV defaults; comparisons across modes should explicitly align folds,
instrument features and tuning controls or fixed penalties.

The [independent custom NSI review](validation/nsi-measurement-models/REVIEW.md)
reconstructs raw-coordinate IV fits, joint constrained corrections, the complete
held-out score and its variance without production fitting or variance helpers.
Checks pass for affine equivalence, nonlinear transformations, polynomial and
spline bases, frozen prediction and fold isolation, categorical formulas,
finite instruments, covariate-dependent formulas, adjustment-only projections,
estimated assignment probabilities, unequal clusters with CR0/CR1 covariance
and Student intervals, dictionary-preserving CV and API validation. Both the
implementation and independent agents identified the formula diagnostic path;
it now reuses the frozen formula predictions. A second independent review of
the wrapper and help found no unresolved API blocker.

Documentation distinguishes coefficient orthogonality from the additional
conditions needed when learned spline knots change the bridge span. Explicit
fixed knots and boundary knots are tested; prediction/algebra checks for learned
knots are not presented as a general inference guarantee. No new Monte Carlo
or paper-simulation replay is claimed for this extension.

All thirteen executable README R blocks, all PDF guide examples and the installed
measurement-model example ran successfully. Installation/removal/restart commands
were inspected, not run. The fourteen-page guide explains both formula
interfaces, NSI's joint correction, the shared grammar, and SEM's GMM-only scope;
all pages were visually inspected. The previous GMM Monte Carlo results are
retained and identified separately from the new NSI checks.

The final `LatentOutcomes_0.5.1.tar.gz` passed `R CMD check --as-cran` with
**0 errors, 0 warnings, 1 NOTE**. All ten test scripts, examples, vignette
checks/rebuild and PDF manual passed. The remaining NOTE is the same obsolete
local HTML Tidy validator's HTML5 incompatibility documented below. Remote
CRAN incoming and clock checks were disabled; the existing lavaan examples
ran outside the sandbox to allow CPU detection. The final archive installed
successfully, and its R/help/test files and PDF match the source deliverables.
No GitHub upload or remote CI run is represented as completed.

## Release: LatentOutcomes 0.5.0

Reviewed November 30, 2026. GMM now accepts both named lists of custom bridge
formulas and lavaan syntax for an identified continuous single-factor measurement
model. Formula dictionaries preserve training-only polynomial/spline state and
categorical contrasts; covariate-dependent formulas can include declared X.
SEM fits use only outer training observations, convert loadings and intercepts
to benchmark-scale affine bridges, and check identification and instrument
compatibility. Both retain the orthogonal representer correction, estimated
assignment probabilities, cluster inference and standard R summary methods.

The [independent measurement-model review](validation/measurement-models/REVIEW.md)
derives the first-stage orthogonality argument and independently reconstructs
IV, analytic three-indicator CFA, representer, effect-score and covariance
calculations. Tests cover custom transformations and interactions, frozen
prediction state, categorical formulas, fixed/equal SEM loadings, compatible
residual correlations, estimated probabilities, cluster CR1/t inference,
training-fold isolation and invalid input. A second agent independently reviewed
the GMM integration and SEM helper; no unresolved implementation finding remains.
The review caught and corrected a custom-formula default penalty override.

All 1,200 new Monte Carlo fits completed without warnings or failures. An
initial 200-fit run had 84% coverage in both null and alternative cells; an
independent benchmark also showed excess null rejection in those seeds. The
retained, prespecified follow-up used 250 new null datasets at n=800 and 250 at
n=3200, fitting both branches to each. Coverage was 95.2% for both at n=800 and
96.0%/96.4% at n=3200. At n=800, mean SEs (0.08221/0.08253) were close to empirical
SDs (0.08311/0.08284). Across all fits, independent estimates agree within
1.3e-8 and SEs within 3.1e-9. Every seed, attempt and original result is retained.
This checks a correctly specified affine, continuous single-factor design with
known probabilities and independent observations. Estimated probabilities and
clustered inference are checked by independent algebra, not this Monte Carlo.

The README retains the requested GitHub install/reinstall instructions and
adds both measurement-model interfaces. All 12 executable README R blocks ran
successfully; installation/removal/restart commands were inspected, not run.
The expanded fourteen-page PDF includes custom formulas, SEM, first-stage
uncertainty, supported assumptions and the full simulation caveat. Every guide
example ran against installed 0.5.0 and all rendered pages were visually checked.

The final `LatentOutcomes_0.5.0.tar.gz` passed `R CMD check --as-cran` with
**0 errors, 0 warnings, 1 NOTE**. All nine test scripts, help examples, vignette
checks/rebuild and PDF manual passed. The initial check found a missing help
cross-reference, which was corrected before rebuilding and repeating the check.
The remaining NOTE is the obsolete local HTML Tidy validator's inability to
parse HTML5, as in earlier releases. Remote CRAN incoming and clock checks were
disabled. Lavaan 0.6.21 needs CPU metadata blocked by this host's sandbox, so
the SEM examples/checks ran in an authorized external R process without
patching the dependency. The final archive was installed successfully; no
remote GitHub upload or CI run is represented as completed.

## Release: LatentOutcomes 0.4.1

Reviewed November 30, 2026. Specification tests now report only unadjusted
`p_value` columns; the `p_adjust` argument and `p_adjusted` output were removed.
An independent review compared actual saved 0.4.0 results with installed 0.4.1:
joint tables, raw per-bridge tables, and all GMM calculation details were exactly
identical. Raw p-values agree with the upper chi-square tails. New and older
saved test objects and summaries print only unadjusted p-values, without
mutating saved results. The existing specification test suite passed.

The final `LatentOutcomes_0.4.1.tar.gz` passed the full `R CMD check --as-cran`:
**0 errors, 0 warnings, 1 NOTE**, with all eight test scripts, examples,
vignette rebuild and PDF manual passing. The NOTE remains the obsolete local
HTML validator; remote CRAN incoming and clock checks were disabled as before.
No new Monte Carlo experiment was needed for this output-only change.

The README, generated help and twelve-page PDF guide now describe unadjusted
p-values only. All guide examples ran against installed 0.4.1 and all twelve
rendered pages were visually inspected. Earlier review sections below document
the behavior of their historical versions.

## Release: LatentOutcomes 0.4.0

Reviewed November 30, 2026. `estlatent_gmm()` now accepts
`assignment_prob = "estimate"` and `propensity_control`. It fits ridge logistic
models and selects their settings entirely within outer training samples.
The same fold's fitted model supplies training probabilities for representer
balance and held-out probabilities for every completed score. All built-in
resampling preserves clusters. Returned models and predictions expose this
process for inspection; probabilities are never clipped.

The [independent estimated-probability GMM review](validation/gmm-propensity/REVIEW.md)
derives the orthogonality conditions and reconstructs the penalized logistic,
IV bridge, representer, score and covariance calculations without calling the
production solvers. Tests cover estimates, IID and cluster CR0/CR1 standard
errors, Student intervals, categorical, polynomial and affine bridges,
covariate-dependent calibration, nested tuning, held-out treatment/covariate/
outcome isolation, benchmark-only fits, and public summary methods.

In 100 paired null/alternative datasets with genuinely covariate-dependent
assignment and heterogeneous treatment effects, all 200 estimated-probability
and 200 oracle-known fits succeeded without warnings or exclusions. Estimated
mean effects were `0.00066` and `0.30172` for targets `0` and `0.30`; 95% interval
coverage was 94% and 95%. Mean SEs were `0.08110` and `0.08190`, versus empirical
SDs `0.09069` and `0.09111`. The roughly 10% difference also appeared with oracle
probabilities; the report records the finite-sample comparison and Monte Carlo
uncertainty without claiming universal calibration. Maximum differences from
the independent implementation were `2.23e-10` for estimates and `2.63e-11` for
SEs. All attempts and seeds are retained in the validation folder.

The primary agent separately ran a default continuous bounded-spline GMM fit
with estimated probabilities and nested tuning on a nonlinear measurement
system with valid inverse-hyperbolic-sine bridges. It completed successfully;
this is an execution check, not an additional coverage experiment.

The final `LatentOutcomes_0.4.0.tar.gz` passed `R CMD check --as-cran`: **0 errors,
0 warnings, 1 NOTE**. All eight test scripts, help examples, vignette checks and
rebuild, and PDF manual passed. The NOTE is the obsolete local HTML Tidy
validator documented below. Remote CRAN incoming and clock verification were
disabled on this restricted-network host. No remote GitHub CI or upload is
represented as completed.

The README includes the requested devtools install/reinstall instructions;
those installation/removal/restart commands were inspected, not executed. All
nine README estimation blocks and all guide examples ran against installed
0.4.0. The twelve-page PDF guide includes estimated-probability GMM usage,
observed example output, and the additional nuisance-rate conditions. Every
rendered page was visually inspected.

## Release: LatentOutcomes 0.3.0

Reviewed November 30, 2026. The package and main entry point are now
`LatentOutcomes` and `estlatent_nsi()`. `nsi()` remains a compatibility alias.
Both NSI and the new `estlatent_gmm()` accept `first_stage = "linear"` for an
explicit common affine IV bridge; the default remains nonparametric.

An independent reviewer checked the GMM estimator and wrote separate raw-matrix
reference calculations. The [GMM review](validation/gmm-estimator/REVIEW.md)
records the equations, tests, two resolved findings, and all simulation seeds.
All 200 new GMM simulation fits succeeded without warnings or exclusions. In
50 null datasets per design, both categorical and affine designs rejected in
2/50 cases (4%); this is a modest calibration check, not a universal coverage
guarantee. Every estimate and standard error matched the independent calculation
within `1.7e-15`. An exact population oracle also recovered common score mean
`1/2`, equal pooling weights, and pooled root-n variance `3`.

The main implementation agent additionally verified that the renamed NSI
estimator exactly reproduces version 0.2.0 scores, estimates, standard errors,
folds and complete CV records for categorical and continuous data, each with
and without covariate adjustment. A default continuous-spline GMM fit with
nested tuning also passed. The existing paper replay below remains historical
NSI validation, not evidence that GMM reproduces the paper's estimator.

The final `LatentOutcomes_0.3.0.tar.gz` passed `R CMD check --as-cran`: **0 errors,
0 warnings, 1 NOTE**. All seven test scripts, executable help examples, vignette
rebuild, and PDF manual passed. The NOTE is the same obsolete host HTML Tidy
validator described below. Remote CRAN incoming and external clock verification
were disabled on this restricted-network host. GitHub Actions has not been run
remotely and the new release has not been uploaded to GitHub.

The README estimation examples and the eleven-page guide's examples ran against
the installed package. Every rendered guide page was visually inspected. The
guide is bundled in `inst/guides/LatentOutcomes-package-guide.pdf`.

## Earlier release reviews

Review date: November 30, 2026. Package: `nsi` 0.1.0.

A separate review agent inspected the paper, the research implementation, and
the package implementation independently of the agents that wrote the package.
The reviewer did not edit estimation code. Findings were returned to the
implementation agents and the resulting fixes were checked. This is a technical
review and a set of reproducible implementation checks, not formal certification.

## Method and source review

The review used [Fu and Green (2026), arXiv:2604.08681v4](https://arxiv.org/pdf/2604.08681),
particularly Section 6 and Appendices B-E. The seven original
`measurement_bridge*.R` modules were confirmed to match the frozen source used
by the final nonlinear simulation. The older coefficient-pooling implementation
was not used as the package's estimator.

The reviewed computation fits conditional-moment bridges, imposes empirical
null-space constraints, retains covariance across auxiliary corrections in a
joint optimization, and evaluates scores on held-out observations. Covariate
inference retains the full conditional treatment contrast. Conditional bridge
mode uses the residual-only optimization target; adjustment-only mode uses the
projected correction features and full centered benchmark target.

## Findings resolved before delivery

1. **Estimated propensity with adjustment-only bridges.** This combination is
   now rejected. Substituting an estimated probability in the projection adds
   a term proportional to propensity error times the projected feature contrast;
   that contrast need not vanish in adjustment-only mode. The ordinary AIPW
   product-rate argument therefore does not justify this combination. Estimated
   propensities require conditional bridge mode. Known-probability
   adjustment-only fits remain supported.
2. **Replaying generated folds.** Supplied numeric `1:K` fold labels now retain
   their identity. Relabeling them by first appearance previously changed the
   fold-specific tuning seeds. Replaying generated folds was checked to preserve
   complete scores and tuning results exactly.
3. **Scope of efficiency claims.** Documentation distinguishes the default
   cross-validation penalties from the sufficient deterministic rate in
   Appendix B.6. It explains that cluster-summed inference does not make the
   row-level correction objective cluster-efficient, and that the package's
   tensor dictionaries differ from the Hajj application's additive dictionaries.

## Checks run by the independent reviewer

Tests ran against the installed package on macOS/Apple Silicon with R 4.4.1:

```sh
Rscript nsi/tests/regression.R
Rscript nsi/tests/design.R
Rscript nsi/tests/simulator.R
```

All three passed. The regression suite includes the exact unadjusted population
oracle (benchmark variance `15/4`, joint variance `3`), the adjusted population
oracle (benchmark variance `59/16`, joint variance `3889/1392`), the final
five-category design, categorical saturation, nonlinear and mixed bases, nested
tuning isolation, explicit failures, saved-fit replay, and 61 covariate checks.

Additional calculations were performed independently of the estimation routines:

- Ridge-logistic coefficients agreed with `optim(method="BFGS")` applied to an
  explicitly reconstructed penalized likelihood; the largest coefficient
  difference was below `1e-7` in the tested design.
- Cross-cluster U-statistic loss with unequal cluster sizes agreed with explicit
  enumeration of all observation pairs from different clusters to `1e-12`.
- A heterogeneous-effect score was reconstructed from its arm predictions and
  known assignment probability. Its unequal-cluster CR1 covariance and 90%
  Student interval matched direct calculations to `1e-12`. Singleton-cluster
  CR0 covariance reduced to the ordinary empirical score covariance.
- Changing an outer evaluation fold's treatment, covariates, and all outcomes
  left that fold's complete trained regression, propensity model, and nested
  tuning records unchanged.
- Reusing generated outer folds reproduced unadjusted cross-validation results
  and completed scores exactly.
- Every estimation code block in the README executed successfully against the
  installed package. Installation/publishing instructions were inspected rather
  than executed as remote actions.

No unresolved implementation correctness finding remained within this review's
scope. The review did not rerun the full published Monte Carlo experiment or
the Hajj analysis, and it does not establish identification, valid bridge
assumptions, nuisance rates, or interval coverage for a user's data. The GitHub
Actions workflow is supplied but was not executed remotely.

## Package build and check

The primary implementation agent built `nsi_0.1.0.tar.gz` and ran the full
`R CMD check --as-cran`, including the PDF manual, all tests, executable help
examples, and vignette rebuild. Result: **0 errors, 0 warnings, 1 NOTE**.

The NOTE comes from the host's Apple HTML Tidy released on October 31, 2006:
it does not recognize the HTML5 `<main>` element emitted by R 4.4.1's standard
help-page generator. The PDF manual and Rd checks passed. This is a local HTML
validator limitation, not a failed estimator test. Remote CRAN incoming checks
and external clock verification were disabled for the restricted-network host;
those checks are not represented as completed.

Exact command (from the repository's parent folder):

```sh
_R_CHECK_CRAN_INCOMING_REMOTE_=false _R_CHECK_SYSTEM_CLOCK_=false \
  R CMD check --as-cran nsi_0.1.0.tar.gz
```

The built archive was also installed into a fresh temporary library. Its HTML
vignette is present, and matrix/data-frame clustered input agrees exactly.
The final design test suite passed against that archive installation.

A separate development replay compared five core fitting scenarios with the
original research scripts at zero numerical tolerance, including all completed
scores, estimates, standard errors, fold membership, original diagnostics,
and CV choices/losses. Both simulation generators reproduced all observed data
columns exactly. New package-specific diagnostic fields were excluded from the
comparison. Hashes of the nine original estimator/generator source files were
unchanged. This is software replay, not a new Monte Carlo coverage study.

## Selected published simulations rerun

Following the user's request, the installed package reran 400 published datasets:
the first 100 replications in each of four `n=800` cells (categorical/continuous,
effect 0/0.06), preserving all paper tuning settings. All 400 matched the frozen
estimates, SEs, confidence limits, benchmark values, and fallback counts to
`1e-12`; the maximum absolute difference was `5e-16`. There were no fit failures,
fallbacks, or warnings. The four first-replication full objects also reproduced
all scores exactly and matched the examined cross-validation records.

See the [subset verification report](validation/paper-subset/REPORT.md) for
comparisons with the complete paper tables and Monte Carlo uncertainty. The
400 datasets are a replay of published replications, not a new independent
Monte Carlo experiment or a rerun of the full paper.

## Version 0.2.0: specification tests, summaries, and guide

Reviewed on November 30, 2026. The new `nsi_spec_test()` implements a separate
fixed-basis, unpenalized two-step GMM overidentification test, with a joint test,
per-bridge tests, and Holm-adjusted per-bridge p-values. It does not apply a
chi-square reference distribution to the estimator's regularized or
cross-validated residuals. Unidentified, just-identified, or singular designs
return an explicit non-testable result. Its assumptions and scope are described
in the help page and guide; it does not establish all assumptions of the paper.

An independent agent checked the matrix calculations, covariance construction,
categorical and fixed-polynomial bases, identification failures, invariance, and
S3 methods against separately implemented calculations. Two implementation
issues found during review were resolved before the release: partial basis
specifications now inherit fixed-polynomial defaults, and the finite-basis
test does not incorrectly impose the estimator's unrestricted full-L2 support
requirement. The original estimator retains that requirement.

In 200 paired new simulations with `n=800`, the valid model rejected at 5% in
11/200 cases (5.5%; 95% Wilson interval 3.10–9.58%). Adding `0.2 * Z` to the
benchmark while holding proxies fixed rejected in 200/200 cases (100%; interval
98.12–100%). All 400 tests agreed with independent matrix calculations; maximum
absolute differences were `8.25e-13` for J statistics and `2.89e-15` for p-values.
There were no failed or discarded attempts. These checks concern this simulated
design, not universal finite-sample size or power. Seeds, individual results,
code, and the independent review are in
[the specification-test validation folder](validation/specification-test/REVIEW.md).

`summary()` output now displays confidence intervals, the inference reference,
benchmark estimates and standard errors, and fold and cluster information.
Installed-package tests verify these displays, coefficient access, serialization,
and the absence of estimator or RNG mutation. Estimation formulas are unchanged.

The nine-page guide in `inst/guides/nsi-package-guide.pdf` explains estimation,
assumptions, tuning, inference, summaries, specification tests, and the previous
paper replay. Its examples were executed against installed version 0.2.0, and
all nine rendered pages were visually inspected.

The final `nsi_0.2.0.tar.gz` passed `R CMD check --as-cran`, including all five
test scripts, help examples, vignette rebuild, and the PDF manual: **0 errors,
0 warnings, 1 NOTE**. The NOTE remains the host's obsolete Apple HTML Tidy
validator described above. Remote CRAN incoming and external clock checks were
disabled as above. No unresolved review finding remained.
