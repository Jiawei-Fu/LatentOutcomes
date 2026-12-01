# Verification of selected published simulation results

Date: November 30, 2026. Package: nsi 0.1.0, installed from the delivered source archive.

## Scope fixed before the run

We reran the first 100 published replications in each of four cells: n=800,
effect 0 or 0.06, and five-category or nonlinear continuous measurements.
These correspond to Table 3 and Appendix Table A.2 of
[Fu and Green (2026), arXiv:2604.08681v4](https://arxiv.org/pdf/2604.08681).
The 400 datasets are 3.3% of the paper's 12,000 finite-sample simulation datasets.
An additional four-fit pilot checked execution; pilot outputs are not counted twice.

Only exported installed-package functions generated data and estimated effects.
No original research estimator or generator was sourced for fitting. Every fit
used the paper's five outer folds, three inner folds, adjustment-only covariate
mode, common bridges, basis grids, penalties, and original data/fold seeds.

## Exact reproduction

All **400 of 400 fits passed**. There were **0 fitting failures**, **0 benchmark-fallback folds**, and **0 warnings**.
The maximum absolute difference across estimates, SEs, confidence limits, and same-fold benchmark estimates/SEs was **5e-16** (comparison tolerance 1e-12).
Fallback and zero-correction counts also agree with the frozen results.
For 4 first-replication saved objects, all score/prediction/basis fields and all candidate CV losses, selections, penalties, and split indices matched. Maximum full-score difference: 0.

## Subset summaries alongside the complete paper tables

Every subset entry uses 100 replications. The paper entries use 1,000 null
replications or 500 alternative replications. Different aggregates are expected
because their sample sizes differ; the package matches the archived **same 100**
replications to numerical precision. This is an exact replay of a published
subset, not a fresh independent Monte Carlo experiment.

| Measurements | Effect | Bias: subset / paper | Empirical SD: subset / paper | RMS SE: subset / paper | Rejection: subset / paper |
| --- | ---: | ---: | ---: | ---: | ---: |
| Categorical | 0.00 | -0.00057 / -0.00049 | 0.0210 / 0.0204 | 0.0200 / 0.0201 | 5% / 5.5% |
| Categorical | 0.06 | 0.00018 / 0.00038 | 0.0212 / 0.0202 | 0.0201 / 0.0200 | 83% / 86.4% |
| Continuous | 0.00 | -0.00026 / -0.00066 | 0.0202 / 0.0209 | 0.0201 / 0.0202 | 6% / 6.1% |
| Continuous | 0.06 | 0.00342 / 0.00181 | 0.0220 / 0.0211 | 0.0203 / 0.0203 | 88% / 85.4% |

Rejection is test size at effect zero and power at effect 0.06. Pointwise Wilson
Monte Carlo intervals illustrate the limited precision of 100 replications:

- Categorical, effect 0.00: rejection 5%, 95% Monte Carlo interval [2.2%, 11.2%]; coverage 95% [88.8%, 97.8%].
- Categorical, effect 0.06: rejection 83%, 95% Monte Carlo interval [74.5%, 89.1%]; coverage 93% [86.3%, 96.6%].
- Continuous, effect 0.00: rejection 6%, 95% Monte Carlo interval [2.8%, 12.5%]; coverage 94% [87.5%, 97.2%].
- Continuous, effect 0.06: rejection 88%, 95% Monte Carlo interval [80.2%, 93.0%]; coverage 93% [86.3%, 96.6%].

These are intervals for simulation proportions, not the fitted ATE confidence
intervals. The full-paper and subset summaries overlap in observations and
must not be treated as independent estimates. This run verifies software
reproduction; it does not independently establish general coverage or efficiency.

## Reproduce and inspect

From the repository parent, with the nsi package installed:

```sh
Rscript nsi/validation/paper-subset/run.R --reps=100 --cores=4
Rscript nsi/validation/paper-subset/summarize.R
```

Use `--library=/path/to/library` with run.R for a nondefault installation.
On Windows the runner uses serial execution. Completed checkpoints are reused
only if package, script, reference, and job signatures match. All attempts and
warnings are retained. No failed or unfavorable replicate is replaced.

- [Per-replication differences](results/per_replication_comparison.csv)
- [All fitted outputs](results/replications.csv)
- [Subset summaries including benchmarks](results/subset_summary.csv)
- [Full-paper comparison](results/paper_comparison.csv)
- [Detailed four-object replay](results/full_object_replay.csv)
- [Fixed reference outputs](reference.csv) and [full-paper reference summaries](paper_summary.csv)

References were extracted from the final simulation2_reseeded_20261018 archive.
Cell indices 509/510 are continuous null/alternative; 511/512 are categorical.
Data seed = 20271016 + 100000 * cell_index + 2 * replication; fold seed adds one.
The CSV-only comparison is portable. The deeper four-object replay additionally
uses the local frozen research RDS files when available and reports its count.
