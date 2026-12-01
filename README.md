# LatentOutcomes

`LatentOutcomes` is an R package for estimating treatment effects when a randomized experiment measures one latent outcome through several indicators. Choose a numeric measurement as the **benchmark**. Its units determine the interpretation of the effect. The other measurements can improve precision when they can be calibrated to that benchmark. [Fu and Green (2026)](https://arxiv.org/abs/2604.08681) · [PDF guide with worked examples](inst/guides/LatentOutcomes-package-guide.pdf)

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

## Estimate an average treatment effect

This example uses the paper's five-category simulation with a true ATE of 0.06. Treatment `Z` is randomly assigned with probability 0.5. The first outcome, `Y1`, is the benchmark. A **bridge** converts an auxiliary response to benchmark units. For example, to calibrate `Y2`, the estimator seeks to match the average converted `Y2` to the average `Y1` within groups defined by treatment and `Y3`. The `instruments` argument names the conditioning variables for each bridge.

```r
library(LatentOutcomes)
dat <- simulate_nsi(n = 800, effect = 0.06, seed = 42)
outcomes <- c("Y1", "Y2", "Y3")
instruments <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))
types <- c(Y2 = "categorical", Y3 = "categorical")

fit <- estlatent_nsi(
  outcomes = outcomes, treatment = "Z", assignment_prob = 0.5,
  instruments = instruments, measurement_types = types,
  data = dat, seed = 2026
)
summary(fit)
confint(fit)
```

The estimated ATE is **0.059 benchmark units** (SE 0.022, 95% CI 0.015 to 0.103). On the same data and folds, the benchmark alone gives 0.064 (SE 0.025). You can inspect that comparison with `fit$benchmark` and each fold's fit status with `fit$diagnostics$folds`. Declare numeric category codes explicitly in `measurement_types`, as above. Numeric auxiliaries otherwise default to continuous.

To estimate the same ATE with GMM, use the same inputs. Both estimators support `summary()`, `coef()`, `vcov()` and `confint()`.

```r
gmm_fit <- estlatent_gmm(
  outcomes = outcomes, treatment = "Z", assignment_prob = 0.5,
  instruments = instruments, measurement_types = types,
  data = dat, seed = 2026
)
summary(gmm_fit)
```

For either ATE estimator, `assignment_prob = "estimate"` fits treatment probabilities on the training folds. Supply the pretreatment covariates in `covariates` and include them in each bridge's instrument set when using conditional bridges. Adding covariates to NSI still estimates the marginal ATE. For independent clusters, `cluster = "cluster_id"` keeps clusters together in the folds and requests cluster-robust inference. [Estimated-probability example](inst/examples/estimated-propensity.R) · [Covariate adjustment](inst/examples/covariates.R) · [Clustered example](inst/examples/clustered.R)

## Specify a GMM regression

GMM accepts two distinct model specifications. **`mod = eta ~ Z + X_1 + X_2`** specifies the regression coefficients to estimate. **`measurement_models = "eta =~ 1*Y1 + Y2 + Y3"`** optionally specifies how continuous indicators measure a single latent outcome. The `1*Y1` fixes the benchmark loading to one. Omitting `measurement_models` uses the default nonparametric bridges. The name `eta` in either formula denotes the latent outcome, so your data only need its observed measurements and the design variables.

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
  instruments = list(Y2 = c("Z", "X_1", "X_2", "Y3"),
                     Y3 = c("Z", "X_1", "X_2", "Y2")),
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
  outcomes = outcomes, treatment = "Z", instruments = instruments,
  measurement_types = types, data = dat
)
check$joint
check$by_bridge
```

Here the joint test gives **J = 6.16**, with 10 degrees of freedom and **p = 0.801**. The data give little evidence against these particular restrictions. The joint and per-bridge p-values are unadjusted. For continuous auxiliaries, prespecify the polynomial bridge basis to test. The [PDF guide](inst/guides/LatentOutcomes-package-guide.pdf) explains how to interpret the test and a `not_testable` result.

## Examples, validation and citation

- **Examples.** Browse scripts for [continuous measurements](inst/examples/continuous.R), [mixed measurements](inst/examples/mixed.R), and [SEM measurement models](inst/examples/measurement-models.R).
- **Validation.** See bias, standard errors, interval coverage and comparisons with selected paper simulation draws in the [simulation report](validation/release-audit/REPORT.md). The [two-factor example](validation/extra-factor/REPORT.md) illustrates how an extra factor can invalidate a common linear bridge.
- **Citation.** Jiawei Fu and Donald P. Green (2026), *Nonparametric Identification and Estimation of Causal Effects on Latent Outcomes*. Run `citation("LatentOutcomes")` for the bibliographic entry. [Paper](https://arxiv.org/abs/2604.08681)
- **License.** [MIT](LICENSE.md)
