# LatentOutcomes

`LatentOutcomes` is an R package for estimating treatment effects when a randomized experiment measures one latent outcome through several indicators. It combines information from the observed measurements using nonparametric bridges or an optional SEM measurement model for GMM. [Fu and Green (2026)](https://arxiv.org/abs/2604.08681) · [Tutorial (PDF)](inst/guides/LatentOutcomes-package-guide.pdf)

| What do you want to estimate? | Function | How it uses the measurements |
| --- | --- | --- |
| Average treatment effect (ATE) using the paper's nonparametric scaled index | `estlatent_nsi()` | Fits nonparametric bridges and uses them to correct the benchmark estimate. |
| ATE using generalized method of moments (GMM) | `estlatent_gmm()` | Combines estimates from the benchmark and calibrated auxiliary measurements. |
| Regression coefficients for the latent outcome | `estlatent_gmm(mod = eta ~ Z + X)` | Estimates a benchmark-scale linear projection. GMM supports nonparametric bridges and an optional single-factor measurement model. |

## Installation

Requires R 4.1 or later. To install and use the latest version of the package, run:

```r
install.packages("devtools")
devtools::install_github("Jiawei-Fu/LatentOutcomes")
library(LatentOutcomes)
```

Some users may receive time-zone warnings; this does not affect installation. If you have installed an older version, run:

```r
remove.packages("LatentOutcomes")
devtools::install_github("Jiawei-Fu/LatentOutcomes")
.rs.restartR()
```

The last command restarts R in RStudio. In another environment, use its session restart command. After restarting, run `library(LatentOutcomes)` again. To use structural equation modeling (SEM) for the GMM measurement model, also run `install.packages("lavaan")`.

## Tutorial

[Read the LatentOutcomes tutorial (PDF)](inst/guides/LatentOutcomes-package-guide.pdf) for the measurement model, the paper's treatment-effect estimands, worked NSI and GMM examples, covariate adjustment, and guidance for applying the methods to your own data. The tutorial is included with the package; after installation, find it in R with `system.file("guides", "LatentOutcomes-package-guide.pdf", package = "LatentOutcomes")`.

## Estimate an average treatment effect

This example uses the paper's five-category simulation with a true ATE of 0.06. Treatment `Z` is randomly assigned with probability 0.5. The first outcome, `Y1`, is the benchmark. A **bridge** converts an auxiliary response to benchmark units. For example, to calibrate `Y2`, the estimator seeks to match the average converted `Y2` to the average `Y1` within groups defined by treatment and `Y3`. The `instruments` argument names the conditioning variables for each bridge.

```r
library(LatentOutcomes)
dat <- simulate_nsi(n = 800, effect = 0.06, seed = 42)
outcomes <- c("Y1", "Y2", "Y3")
types <- "auto"

fit <- estlatent_nsi(
  outcomes = outcomes, treatment = "Z", measurement_types = types,
  data = dat, seed = 2026
)
summary(fit)
confint(fit)
```

The estimated ATE is **0.060 benchmark units** (SE 0.023, 95% CI 0.016 to 0.104). On the same data and folds, the benchmark alone gives 0.064 (SE 0.026). Inspect the comparison with `fit$benchmark` and the fold statuses with `fit$diagnostics$folds`.

| Argument you can omit | Default for ATE estimation |
| --- | --- |
| `assignment_prob` | `"estimate"`. With no covariates, each training fold uses its treated fraction. With pretreatment covariates, it fits a ridge logistic model. Pass the design probability explicitly (here, `assignment_prob = 0.5`) to use known randomization probabilities. |
| `instruments` | For each auxiliary, use treatment and **all other auxiliaries**, excluding the benchmark and the auxiliary being calibrated. Under conditional bridges, also include every declared covariate. In this example the default is `list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))`. |
| `measurement_types` | `"continuous"` for every auxiliary, including factor, text and logical inputs after numeric coding. Use `"auto"` to infer the types from your data or `"categorical"` to use category indicators for all auxiliaries. A named vector assigns types to individual auxiliaries. |
| `covariate_types` | Numeric covariates default to continuous. Factors, text and logical covariates default to categorical. Use a named vector, such as `c(site = "categorical")`, to override an individual covariate. |

In this example `"auto"` selects categorical bases for `Y2` and `Y3`, which each have five values. It selects categorical bases for factors, text and logical columns. For a numeric column it selects categorical if the column has at most seven distinct observed values. Other numeric columns use continuous bases. Check the chosen types in `fit$settings$measurement_types`. For example, if rounding gives a continuous measure few distinct values, you can override its type with `c(Y2 = "auto", Y3 = "continuous")`. Unlisted auxiliaries stay continuous.

When a continuous basis is used, numeric measurements keep their values. Numeric labels also retain their numbers, logical values become 0/1, other factors use scores 1, 2, … in factor-level order, and text uses sorted-label order. You can supply your own numeric scores before fitting. The fitted object records auxiliary conversions in `fit$settings$measurement_coding`.

For numeric inputs with few distinct values, such as binary measurements, spline dimensions adapt to the number of distinct training values while keeping the continuous basis.

Choose the instruments to match the measurement assumptions of your study. Supply a named `instruments` list to use different sets for different auxiliaries. With just one continuously distributed auxiliary and binary treatment, a nonparametric bridge needs additional identifying variation, such as a suitable continuous instrument.

To estimate the same ATE with GMM, use the same inputs. Both estimators support `summary()`, `coef()`, `vcov()` and `confint()`.

```r
gmm_fit <- estlatent_gmm(
  outcomes = outcomes, treatment = "Z", measurement_types = types,
  data = dat, seed = 2026
)
summary(gmm_fit)
```

Adding pretreatment `covariates` to NSI still targets the marginal ATE. If you choose `bridge_mode = "adjustment_only"`, supply the known assignment probabilities. In that mode the default bridge instruments omit the adjustment covariates. For independent clusters, `cluster = "cluster_id"` keeps clusters together in the folds and requests cluster-robust inference. [Estimated-probability example](inst/examples/estimated-propensity.R) · [Covariate adjustment](inst/examples/covariates.R) · [Clustered example](inst/examples/clustered.R)

## Specify a GMM regression

GMM accepts two distinct model specifications. **`mod = eta ~ Z + X_1 + X_2`** specifies the regression coefficients to estimate. **`measurement_models = "eta =~ 1*Y1 + Y2 + Y3"`** optionally specifies how continuous indicators measure a single latent outcome. The `1*Y1` fixes the benchmark loading to one. SEM requires all auxiliaries to resolve to continuous. Omitting `measurement_models` uses the default nonparametric bridges. The name `eta` in either formula denotes the latent outcome, so your data only need its observed measurements and the design variables.

This example simulates a treatment coefficient of 0.4. The fit receives only the observed columns in `reg_data`. Install `lavaan` to run the example with the SEM first stage.

```r
set.seed(20261130)
n <- 1200
X_1 <- rnorm(n)
X_2 <- rnorm(n)
Z <- rbinom(n, 1, 0.5)
eta <- 0.4 * Z + 0.5 * X_1 - 0.3 * X_2 + rnorm(n)
reg_data <- data.frame(Z, X_1, X_2, Y1 = eta + rnorm(n),
                       Y2 = 1 + 2 * eta + rnorm(n), Y3 = 4 - eta + rnorm(n))

reg <- estlatent_gmm(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  mod = eta ~ Z + X_1 + X_2, covariates = c("X_1", "X_2"),
  measurement_models = "eta =~ 1*Y1 + Y2 + Y3",
  data = reg_data, n_folds = 3, seed = 2026
)
summary(reg)
confint(reg, parm = "Z")
```

Omit `assignment_prob` when using `mod`. The treatment coefficient describes the specified linear projection. Its causal interpretation depends on the assignment design and the regression specification. Changing `mod` alone leaves the first-stage measurement assumptions in place. [Worked example with both first stages](inst/examples/paper-guide.R)

## Test the observed bridge restrictions

`nsi_spec_test()` tests whether the specified bridge functions can satisfy the chosen observable moment restrictions. On the categorical data from the first example, run the following.

```r
check <- nsi_spec_test(
  outcomes = outcomes, treatment = "Z",
  measurement_types = "categorical", data = dat
)
check$joint
check$by_bridge
```

Here the joint test gives **J = 6.16**, with 10 degrees of freedom and **p = 0.801**. The data give little evidence against these particular restrictions. The joint and per-bridge p-values are unadjusted. For confirmatory tests, specify the measurement types and any continuous polynomial bridge bases in advance. The `?nsi_spec_test` help page explains how to interpret the test and a `not_testable` result.

## Examples, validation and citation

- **Examples.** Browse scripts for [continuous measurements](inst/examples/continuous.R), [mixed measurements](inst/examples/mixed.R), and [SEM measurement models](inst/examples/measurement-models.R).
- **Validation.** See bias, standard errors, interval coverage and comparisons with selected paper simulation draws in the [simulation report](validation/release-audit/REPORT.md). The [two-factor example](validation/extra-factor/REPORT.md) illustrates how an extra factor can invalidate a common linear bridge.
- **Citation.** Jiawei Fu and Donald P. Green (2026), *Nonparametric Identification and Estimation of Causal Effects on Latent Outcomes*. Run `citation("LatentOutcomes")` for the bibliographic entry. [Paper](https://arxiv.org/abs/2604.08681)
- **License.** [MIT](LICENSE.md)
