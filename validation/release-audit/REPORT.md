# Release simulation and paper replay

Tested installed LatentOutcomes 0.6.1 on 128 independently generated clustered datasets of 1,200 observations each. 768 of 768 estimation fits completed. The fits produced 0 warning records and 0 fallback folds. 256 of 256 specification tests were evaluable.

[Prespecified design, seeds, and parameter values](DESIGN.md)

## Estimation

| Estimator | Term | Truth | Bias (MC SE) | Sample SD | Mean reported SE | SE / SD | 95% CI coverage (Wilson MC interval) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NSI-known | ATE | 0.3 | 0.0044 (0.0102) | 0.1149 | 0.1282 | 1.116 | 98.4% (94.5%–99.6%) |
| NSI-estimated | ATE | 0.3 | 0.0018 (0.0109) | 0.1236 | 0.1339 | 1.083 | 99.2% (95.7%–99.9%) |
| GMM-known | ATE | 0.3 | 0.0098 (0.0102) | 0.1160 | 0.1270 | 1.096 | 98.4% (94.5%–99.6%) |
| GMM-estimated | ATE | 0.3 | 0.0074 (0.0110) | 0.1243 | 0.1323 | 1.064 | 97.7% (93.3%–99.2%) |
| regression-NP | (Intercept) | 0.2 | -0.0073 (0.0092) | 0.1038 | 0.0917 | 0.883 | 93.8% (88.2%–96.8%) |
| regression-NP | Z | 0.3 | 0.0130 (0.0103) | 0.1170 | 0.1228 | 1.049 | 96.1% (91.2%–98.3%) |
| regression-NP | X | -0.5 | -0.0143 (0.0142) | 0.1602 | 0.1460 | 0.911 | 91.4% (85.3%–95.1%) |
| regression-NP | Z:X | 0.4 | 0.0124 (0.0203) | 0.2293 | 0.2110 | 0.920 | 91.4% (85.3%–95.1%) |
| regression-SEM | (Intercept) | 0.2 | -0.0071 (0.0091) | 0.1027 | 0.0920 | 0.896 | 93.8% (88.2%–96.8%) |
| regression-SEM | Z | 0.3 | 0.0131 (0.0102) | 0.1155 | 0.1239 | 1.073 | 96.1% (91.2%–98.3%) |
| regression-SEM | X | -0.5 | -0.0121 (0.0141) | 0.1599 | 0.1472 | 0.920 | 93.0% (87.2%–96.3%) |
| regression-SEM | Z:X | 0.4 | 0.0117 (0.0201) | 0.2278 | 0.2129 | 0.934 | 92.2% (86.2%–95.7%) |

Each method uses the same 128 draws. The intervals in the last column quantify Monte Carlo uncertainty in empirical pointwise coverage. They make no adjustment across the correlated rows. All methods use cluster sums and 149 degrees of freedom. The conditional treatment effect is 0.3 + 0.4X. The marginal ATE is 0.3 because E[X] = 0. The regression Z coefficient is the effect at X = 0.

The clustered ATE intervals were conservative in this run. The interaction and X slope intervals had lower coverage, with empirical sampling SDs above the mean reported SEs. A run of 128 independent draws gives limited precision for coverage comparisons. This design measures repeated-sample performance for a correctly specified continuous single-factor system and a fixed degree-one bridge sieve. Adaptive bridge tuning is exercised in the separate paper replay below.

## Specification test

| Restrictions | Tested | Rejected | Rejection at 5% | Wilson MC interval |
| --- | ---: | ---: | ---: | ---: |
| valid | 128 | 10 | 7.8% | 4.3%–13.8% |
| violated | 128 | 128 | 100.0% | 97.1%–100.0% |

The valid-design rejection frequency is compatible with 5% at this simulation size. Adding a direct treatment shift of 1.2 to Y2 generated a detectable violation in every draw. This result depends on the magnitude of the violation, sample size and tested dictionaries.

## Paper replay

Recomputed 16 NSI fits covering the first four published replications at n=800 in each of four cells (categorical and continuous measurements, treatment effect 0 or 0.06). All fits completed. The largest absolute difference in the six archived numerical quantities was 4.44e-16 against a tolerance of 1e-12. These quantities are the NSI estimate, SE, lower and upper confidence limits and the same-fold benchmark estimate and SE. All fallback and zero-correction counts agreed. The replay used fresh checkpoints and the original data/fold seeds.

[Paper subset comparison rows](paper-replay.csv) · [Recomputed values and fold diagnostics](paper-replay-fits.csv) · [Historical paper references](../paper-subset/reference.csv)

## Comparison with the initial 0.6.0 run

The same seeds and settings were run on 0.6.0 and 0.6.1. Maximum absolute differences across coefficient estimates, standard errors and CI endpoints were 2.5e-14, 7.01e-15 and 4e-14 respectively. [Per-method comparisons](release-comparison.csv)

## Reproduction

Install the source archive and run these commands from the package source root. The optional argument to the first two scripts is the R library directory containing the installed package. The folder includes all simulation attempts, including each coefficient, warning, error and test status.

```sh
Rscript validation/release-audit/run.R
Rscript validation/release-audit/replay.R
Rscript validation/release-audit/report.R
```

[All simulated estimates and SEs](draws.csv) · [All specification tests](specification-draws.csv) · [Session information](environment.txt)
