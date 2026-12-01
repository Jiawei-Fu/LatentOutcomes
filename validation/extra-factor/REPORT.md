# Stress test with a second latent component

The older package illustrates how a latent component related to X can affect two auxiliaries while leaving the benchmark alone. This check uses that example to answer two questions. Can the regression formula change the first-stage fit? Do the coefficient estimates recover the scientific target when the common measurement model fails? [Original design](https://github.com/Jiawei-Fu/LatentOutcomes#readme)

The script fixes 80 consecutive seeds, 1,400 observations per draw and balanced random treatment. It sets `eta = X + 2*Z + u` and `extra = X + v`. The three indicators measure `eta`, `0.5*eta + extra` and `2*eta + 2*extra`, respectively, plus independent noise. Every comparison uses the same observations, three folds, declared covariates and instrument sets. The nonparametric estimator uses a fixed degree-one bridge sieve. Both regression formulas and every failed fit are retained. The comparator is a regression using Y1 alone.

| Regression with `Z + X` | Fits returned | Mean treatment coefficient (true 2) | Mean SE | Empirical SD | 95% intervals covering 2 |
|---|---:|---:|---:|---:|---:|
| Benchmark only | 80/80 | 1.996 | 0.0755 | 0.0728 | 75/80 |
| GMM, degree-one bridge sieve | 80/80 | 1.144 | 0.0445 | 0.0618 | 0/80 |
| GMM, single-factor SEM | 16/80 | 1.131 | 0.0441 | 0.0665 | 0/16 |

In all 80 paired bridge-sieve fits and all 16 successful SEM pairs, changing `mod` from `eta ~ Z` to `eta ~ Z + X` changed the bridge predictions by exactly zero. The maximum change in SEM loadings was also zero. SEM failed its admissibility check in the same 64 draws under each formula. Its coefficient summaries are conditional on successful fitting.

The first-stage separation works in this design. The extra component still distorts calibration. For example, `E[Y2 | Z,X] = Z + 1.5*X` while `E[Y1 | Z,X] = 2*Z + X`. No common affine rescaling of Y2 matches both coefficients. The empirical coverage and bias here describe this deliberately violated model. They do not measure coverage under the estimator's bridge assumptions.

Run `Rscript validation/extra-factor/run.R` from the package repository with LatentOutcomes and lavaan installed. `draws.csv` includes estimates, SEs, errors and warnings, `first-stage.csv` contains the paired comparisons, and `summary.csv` includes both regression formulas and the covariate slope.
