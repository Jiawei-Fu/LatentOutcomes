# Development and publication

This folder is a standalone repository root. It does not need any files from
the surrounding research workspace. Estimation requires R >= 4.1 and only
base/recommended packages for the core estimators, plus optional `lavaan` for
SEM measurement models. Building the vignette needs `knitr` and `rmarkdown`;
editing generated help additionally needs `roxygen2`.

From the parent of this folder:

```sh
Rscript -e 'roxygen2::roxygenise("LatentOutcomes")'   # only after editing roxygen comments
R CMD build LatentOutcomes
R CMD check --as-cran LatentOutcomes_0.6.7.tar.gz
R CMD INSTALL LatentOutcomes_0.6.7.tar.gz
Rscript LatentOutcomes/tests/regression.R
Rscript LatentOutcomes/tests/design.R
Rscript LatentOutcomes/tests/defaults.R
Rscript LatentOutcomes/tests/simulator.R
Rscript LatentOutcomes/tests/specification.R
Rscript LatentOutcomes/tests/summary.R
Rscript LatentOutcomes/tests/linear.R
Rscript LatentOutcomes/tests/gmm.R
Rscript LatentOutcomes/tests/gmm_propensity.R
Rscript LatentOutcomes/tests/gmm_regression.R
Rscript LatentOutcomes/tests/measurement_models.R
Rscript LatentOutcomes/tests/nsi_measurement_models.R
```

The installed package, rather than the neighboring research source, is tested.
Check runs also execute examples and the vignette. GitHub Actions runs the checks
on Linux, macOS, and Windows. Local validation is recorded in REVIEW.md; a supplied
workflow is not a claim that remote CI has already run.

## Update the GitHub repository

The package folder is named `LatentOutcomes`, and the existing repository is
<https://github.com/Jiawei-Fu/LatentOutcomes>. Publish the **contents of this
folder** at the repository root, including `.github/`, after reviewing the diff
against its older implementation. This task prepares the update locally; it
does not push or replace the remote repository.

1. Check the new `estlatent_nsi()` and `estlatent_gmm()` examples locally.
2. Copy this package into a checkout of the existing repository, preserving its
   Git history and reviewing the replacement of the earlier interface.
3. Commit and push the reviewed update.
4. Let the included R-CMD-check workflow finish before tagging `v0.6.7`.

Generated `.Rd` files and NAMESPACE are committed so users can install directly
from GitHub without roxygen2. Do not commit check directories, generated tarballs,
or user data. The paper's Hajj survey data are not bundled.

## Contribution checks

For a method change, add an independent mathematical or data-generating-process
check when possible. Preserve fold isolation, categorical saturation, the common
benchmark scale, and the full score used for covariance. Report any fallback or
candidate failure. Do not claim that numerical rank or small validation loss
verifies population identification or nuisance convergence rates.
