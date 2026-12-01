# Independent specification-test review

Reviewed November 30, 2026, using installed `nsi` 0.2.0 on R 4.4.1 (macOS,
Apple Silicon). The reviewer did not write the package's GMM implementation.

## Result

No unresolved implementation finding remained after review. The installed
`nsi/tests/specification.R` suite passed. Its independent reference uses
explicit matrix construction and ordinary `solve()`, not the package's bridge,
covariance, or test solvers.

The suite checks joint and per-bridge two-step GMM statistics, coefficients,
covariance matrices and moments; an exact finite-population null; a deliberately
false bridge; IID, singleton-cluster and unequal-cluster covariance; zero degrees
of freedom; structural singularity without hidden regularization; permutation
and scale invariance; categorical covariate-dependent calibration; fixed
polynomial span equivalence; input validation; summary and serialization.

Two scope problems found during review were fixed before validation:

1. Partial instrument/calibration specifications could otherwise inherit an
   adaptive spline default from the estimation engine. They now inherit the
   test's documented fixed polynomial defaults. Dedicated regression checks
   cover missing type and per-variable/per-bridge overrides.
2. The estimation engine's unrestricted-L2 identification safeguard was too
   restrictive for a finite-polynomial test with categorical instruments. Only
   the finite-model test bypasses this safeguard; ordinary NSI estimation still
   rejects that unrestricted configuration. Both behaviors are tested.

## Small calibration and power exercise

The scope was fixed at 200 generated datasets with `n = 800`, categorical
measurements, true latent effect zero, and seeds **960001 through 960200**.
The paired invalid model adds `0.2 * Z` to the benchmark only, leaving both
auxiliaries unchanged. The joint test uses 20 moment conditions, 10 bridge
coefficients and a chi-square reference with 10 degrees of freedom.

| Design | Rejections at 5% | Rate | 95% Wilson Monte Carlo interval |
| --- | ---: | ---: | ---: |
| Valid bridge model | 11 / 200 | 5.5% | 3.1% to 9.6% |
| Direct benchmark treatment effect | 200 / 200 | 100% | 98.1% to 100% |

Every one of the 400 package calculations was also compared with the independent
matrix derivation. Maximum absolute J-statistic difference: **8.25e-13**;
maximum absolute p-value difference: **2.89e-15**. All fits were usable. No
failed or unfavorable replication was removed, replaced, or rerun with another
seed. The raw file retains the seed and both calculations for every case.

This is a modest implementation/calibration sanity check, not a universal
size or power guarantee. The two designs use paired data. A non-rejection does
not establish completeness, strong identification, the latent measurement
model, or conditional moments outside the tested dictionary. Continuous
polynomial tests additionally test the chosen approximation. Standard
large-sample GMM inference requires fixed prespecified dimensions, strong
identification, finite moments and nonsingular moment covariance; clustered
inference requires many independent clusters.

## Reproduce

From the repository parent, with `nsi` 0.2.0 installed:

```sh
Rscript nsi/tests/specification.R
Rscript nsi/validation/specification-test/run.R
```

The second command intentionally reruns the small independent suite, then the
200 paired Monte Carlo cases. It requires no original research code or archived
simulation files.

- [Raw calculations and seeds](replications.csv)
- [Monte Carlo summary](summary.csv)
- [Execution report](run_report.txt)
- [Specification tests](../../tests/specification.R)

The statistical reference is Hansen (1982), *Large Sample Properties of
Generalized Method of Moments Estimators*, Econometrica 50(4), 1029-1054,
[doi:10.2307/1912775](https://doi.org/10.2307/1912775).
