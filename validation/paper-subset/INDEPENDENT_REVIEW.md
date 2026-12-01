# Independent audit of the paper subset replay

November 30, 2026. Result: **passed; no unresolved finding**.

A separate reviewer recomputed results directly from the saved package outputs
and the original research archive, without rerunning fits or using the reporting
script's calculations. No estimator code was edited.

## Provenance and execution

- The final references are the `simulation2_reseeded_20261018` results underlying
  Table 3 and Appendix Table A.2 of arXiv:2604.08681v4. All 13 frozen production
  source hashes, the protocol hash, and the relevant paper-placement hashes
  matched their manifests. The four full-paper NSI summaries were independently
  reconstructed from their original 1,000 null or 500 alternative records.
- The new run contains exactly replications **1 through 100** for each of the
  four `n=800` design/effect cells, with the original data and fold seeds. All
  400 checkpoint jobs and signatures match the manifest and combined output.
  There are no duplicate, omitted, substituted, or additional pilot records.
- `run.R` uses exported installed-package functions for generation and fitting.
  Its five outer folds, three inner folds, common calibration, adjustment-only
  mode, categorical support, continuous basis candidates, penalty grids, and
  validation settings match the frozen research specifications. Installed-file,
  runner, and reference hashes match the run manifest.

## Numerical checks

- All **400 fits succeeded**, with **zero warnings, fallback folds, or
  zero-correction folds**.
- All 400 estimates, standard errors, confidence limits, and same-fold benchmark
  estimates/standard errors match the original archived **RDS values exactly**:
  maximum absolute difference **0**. The report's maximum difference of
  `5e-16` against its portable CSV references is consistent with CSV rounding.
- All eight NSI/benchmark summary rows were independently reconstructed,
  including bias, empirical SD, RMS SE, variance ratio, coverage, and rejection.
  Wilson intervals were checked by solving the binomial score-test quadratic,
  independently of the report's interval formula. Agreement was within `1e-12`.
- For each of the four first-replication full objects, 14 numerical/basis fields
  and 40 cross-validation components matched the frozen object. This includes
  completed scores, nuisance predictions, corrections, weights, basis metadata,
  candidate losses, selected penalties, and training/validation indices. The
  full-score difference was exactly zero in every case.
- The displayed table and rounded Monte Carlo intervals in `REPORT.md` agree
  with these recalculations and the complete paper reference summaries.

This is a reproducibility check of a fixed published subset, **not an independent
Monte Carlo experiment**. The 100-replication and full-paper summaries share
observations. Their differing aggregates are expected and do not indicate a
package discrepancy. These checks do not establish coverage or efficiency for
other data-generating processes.
