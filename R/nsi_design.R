#' Estimate a Nonparametric Scaled Index treatment effect
#'
#' Estimate the population average treatment effect in the units of the first
#' (benchmark) outcome. Auxiliary measurements enter through jointly optimized
#' bridge-residual corrections. All nuisance fitting and tuning occur inside
#' training folds. See [measurement_bridge_ate()] and
#' [measurement_bridge_covariate_ate()] for the underlying estimators.
#'
#' @param outcomes Outcome column names in `data`, or an aligned matrix/data frame.
#'   The first outcome is used automatically as the reference measurement.
#'   Numeric labels are read as numbers and logical values use 0/1. Other factors
#'   use scores 1, 2, ... in factor-level order; other character outcomes use
#'   scores 1, 2, ... in sorted-label order. The conversion is recorded in
#'   `settings$benchmark_coding`.
#' @param treatment Numeric 0/1 treatment vector or its column name in `data`.
#' @param assignment_prob Defaults to `"estimate"`. Each training split estimates
#'   treatment probabilities using the supplied pretreatment covariates, or its
#'   treatment proportion if there are none. A known design probability can be
#'   supplied as a scalar, aligned numeric vector, column name or function of the
#'   covariate data frame. Adjustment-only bridges require a known probability.
#' @param instruments A named list of conditioning variables for each auxiliary
#'   bridge. By default (`NULL`), each set contains treatment and all the other
#'   auxiliaries. Conditional bridges also include all supplied covariates. The
#'   benchmark and the bridge's own auxiliary are excluded. A custom list of
#'   column names in `data` or aligned data frames overrides these sets. Choose
#'   sets for which the bridge assumptions are justified. For a benchmark-only
#'   fit, supply only the benchmark in `outcomes` and omit `instruments`.
#' @param covariates Pretreatment covariate column names or an aligned data frame.
#' @param data Optional data frame containing the named variables.
#' @param measurement_types `"continuous"` (default), `"categorical"`, or `"auto"`
#'   for all auxiliaries, or a named vector assigning types to individual auxiliaries.
#'   Unspecified auxiliaries are continuous, including when this argument is
#'   `NULL`. The automatic rule uses the original columns before cross-fitting.
#'   It chooses categorical for factor, character, and logical columns, and for
#'   numeric columns with at most seven distinct observed values. Other numeric
#'   columns are continuous.
#'   This heuristic applies only to auxiliaries. Review its choices in
#'   `settings$measurement_types`. Categorical auxiliaries use category indicators.
#'   Continuous auxiliaries use numeric scores, with the same conversion rules as
#'   the first outcome. The conversion is recorded in `settings$measurement_coding`.
#' @param covariate_types Named overrides using `"continuous"` or `"categorical"`.
#'   By default,
#'   numeric covariates are continuous and factors, character columns and logical
#'   columns are categorical. Declare numeric category codes explicitly.
#' @param bridge_mode `"conditional"` asserts valid bridge moments conditional on
#'   all supplied covariates. `"adjustment_only"` retains the original conditioning
#'   sets and projects their corrections.
#' @param calibration `"common"` uses bridges of the auxiliary alone;
#'   `"covariate_dependent"` allows the bridge also to depend on covariates.
#' @param bridge_basis,instrument_basis Basis specifications; see
#'   [measurement_bridge_ate()].
#' @param calibration_basis Covariate basis for covariate-dependent bridges.
#' @param n_folds Number of outer cross-fitting folds.
#' @param fold_id Optional supplied outer fold labels, one per observation.
#'   A cluster must belong entirely to one fold.
#' @param cross_validate Whether to tune nuisances within training samples.
#' @param cv_control Bridge/correction tuning controls.
#' @param regression_control Outcome-regression controls.
#' @param projection_control Controls for projection regressions in
#'   adjustment-only mode.
#' @param conf_level Confidence level strictly between zero and one.
#' @param seed Optional nonnegative integer seed. Explicit seeds preserve the
#'   caller's random-number state for built-in learners.
#' @param control Numerical and support settings from
#'   [measurement_bridge_control()].
#' @param cluster Optional column name or aligned vector of cluster IDs. All
#'   built-in outer and inner folds keep clusters intact. Standard errors sum centered
#'   influence contributions within clusters and intervals use `t(G - 1)`.
#' @param small_sample Whether to multiply the cluster covariance by `G/(G-1)`.
#'   It has no effect for independent-observation fits.
#' @param propensity_control Settings from [nsi_propensity_control()], applicable
#'   only with `assignment_prob = "estimate"`. In fixed mode its first basis and
#'   first penalty are used.
#' @details The covariate-adjusted contribution retains the conditional-mean
#'   contrast, including its variation across observations. Estimated propensities
#'   are available only in conditional bridge mode. They require overlap and
#'   the additional nuisance product-rate assumptions in
#'   Appendix C.5. No propensity clipping is applied. Cluster variance requires
#'   independent clusters and sufficiently many clusters. The correction objective
#'   remains the paper's row-level objective; cluster efficiency is not claimed.
#'   Cluster U-statistic bridge validation omits all within-cluster pairs.
#'   Missing analysis values are errors. Finite-sample precision gains and
#'   calibrated inference are not guaranteed by cross-validation or diagnostics.
#'   A custom regression learner receives only training rows through `fit(X,y)`;
#'   it must avoid internal resampling or itself preserve the cluster grouping.
#'   Cluster IDs are not automatically passed to custom learners.
#'
#' @return An object of class `nsi`, also inheriting the appropriate underlying
#'   measurement-bridge class. It includes estimates, covariance, held-out
#'   contributions, benchmark comparison, fold diagnostics and tuning records.
#'   Extended fits include `propensity_predictions` and `propensity_fits`.
#'   Clustered fits additionally include `n_clusters`, `cluster_influence` and
#'   `df`. Standard `coef()`, `vcov()`, `confint()`, `summary()` and `nobs()` work.
#' @examples
#' dat <- simulate_nsi(800, seed = 42)
#' fit <- estlatent_nsi(c("Y1", "Y2", "Y3"), "Z",
#'   measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
#'   data = dat, seed = 2026)
#' coef(fit)
#' confint(fit)
#' @seealso [simulate_nsi()], [nsi_control()], [nsi_tuning()]
#' @export
estlatent_nsi <- function(outcomes, treatment, assignment_prob = "estimate", instruments = NULL,
    covariates = NULL, data = NULL, measurement_types = "continuous", covariate_types = NULL,
    bridge_mode = c("conditional", "adjustment_only"),
    calibration = c("common", "covariate_dependent"),
    bridge_basis = NULL, instrument_basis = NULL, calibration_basis = NULL,
    n_folds = 5L, fold_id = NULL, cross_validate = TRUE, cv_control = NULL,
    regression_control = NULL, projection_control = NULL,
    conf_level = .95, seed = NULL, control = list(), cluster = NULL,
    small_sample = TRUE, propensity_control = NULL) {
  call <- match.call()
  if (!is.null(data) && !is.data.frame(data))
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  bridge_mode <- match.arg(bridge_mode); calibration <- match.arg(calibration)
  if (!is.logical(small_sample) || length(small_sample) != 1L || is.na(small_sample))
    stop("small_sample must be TRUE or FALSE.")
  estimated <- identical(assignment_prob, "estimate")
  if (estimated && bridge_mode != "conditional")
    stop("Estimated assignment probabilities require bridge_mode = 'conditional'. Supply a known assignment_prob for adjustment_only.")
  if (!estimated && !is.null(propensity_control))
    stop("propensity_control requires assignment_prob = 'estimate'.")
  if (is.null(covariates) && is.null(cluster) && is.numeric(assignment_prob) &&
      length(assignment_prob) == 1L && bridge_mode == "conditional" &&
      calibration == "common" && is.null(covariate_types) &&
      is.null(calibration_basis) && is.null(regression_control) && is.null(projection_control)) {
    fit <- measurement_bridge_ate(outcomes, treatment, assignment_prob, instruments,
      data, measurement_types, bridge_basis, instrument_basis, n_folds, fold_id,
      cross_validate, cv_control, conf_level, seed, control)
  } else if (is.null(cluster) && !estimated) {
    fit <- measurement_bridge_covariate_ate(outcomes, treatment, assignment_prob, instruments,
      covariates, data, measurement_types, covariate_types, bridge_mode, calibration,
      bridge_basis, instrument_basis, calibration_basis, n_folds, fold_id,
      cross_validate, cv_control, regression_control, projection_control,
      conf_level, seed, control)
  } else {
    fit <- .nsi_fit_design(outcomes, treatment, assignment_prob, instruments,
      covariates, data, measurement_types, covariate_types, bridge_mode, calibration,
      bridge_basis, instrument_basis, calibration_basis, n_folds, fold_id,
      cross_validate, cv_control, regression_control, projection_control,
      conf_level, seed, control, cluster, propensity_control)
  }
  fit$call <- call
  cluster_ids <- .nsi_cluster(cluster, data, fit$n)
  .nsi_inference(fit, cluster_ids, small_sample, estimated)
}

#' @rdname estlatent_nsi
#' @export
nsi <- estlatent_nsi

#' @export
confint.nsi <- function(object, parm, level = object$conf_level, ...) {
  if (!missing(parm) && !all(parm %in% c(1, "ATE"))) stop("Only the ATE coefficient is available.")
  .mb_scalar(level, "level", 0, 1)
  if (level <= 0 || level >= 1) stop("level must be strictly between zero and one.")
  q <- if (is.finite(object$df)) stats::qt((1 + level) / 2, object$df) else
    stats::qnorm((1 + level) / 2)
  matrix(object$estimate + c(-1, 1) * q * object$se, 1L,
    dimnames = list("ATE", paste0(format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), "%")))
}

#' @export
summary.nsi <- function(object, ...) {
  statistic <- if (object$se > 0) object$estimate / object$se else NA_real_
  p <- if (is.finite(object$df)) 2 * stats::pt(-abs(statistic), object$df) else
    2 * stats::pnorm(-abs(statistic))
  out <- list(call = object$call, coefficients = matrix(c(object$estimate, object$se, statistic, p),
    1L, dimnames = list("ATE", c("Estimate", "Std. Error",
      if (is.finite(object$df)) "t value" else "z value", "Pr(>|stat|)"))),
    conf_int = object$conf_int, conf_level = object$conf_level,
    n = object$n, n_folds = object$settings$n_folds, df = object$df,
    n_clusters = object$n_clusters, benchmark = object$benchmark,
    variance_ratio = object$variance_ratio, folds = object$diagnostics$folds,
    inference = object$inference, first_stage = object$settings$first_stage)
  class(out) <- "summary.nsi"
  out
}

#' @export
print.nsi <- function(x, digits = 4L, ...) {
  cat(if (identical(x$settings$first_stage, "linear"))
    "Scaled Index treatment effect with affine bridges\n" else if (identical(x$settings$first_stage, "custom"))
    "Scaled Index treatment effect with custom bridges\n" else
    "Nonparametric Scaled Index treatment effect\n")
  if (!is.null(x$settings$first_stage)) cat("First-stage bridge:", x$settings$first_stage, "\n")
  cat("Estimate:", format(x$estimate, digits = digits), " SE:", format(x$se, digits = digits),
    "  ", 100 * x$conf_level, "% CI: [", format(x$conf_int[1], digits = digits), ", ",
    format(x$conf_int[2], digits = digits), "]\n", sep = "")
  cat("Observations:", x$n, " Outer folds:", x$settings$n_folds)
  if (!is.null(x$n_clusters)) cat(" Clusters:", x$n_clusters)
  cat("\nBenchmark SE:", format(x$benchmark$se, digits = digits),
    " Variance ratio:", format(x$variance_ratio, digits = digits), "\n")
  if (any(x$diagnostics$folds$status == "benchmark_fallback"))
    cat("Benchmark fallbacks occurred; inspect diagnostics$folds.\n")
  invisible(x)
}

#' @export
print.summary.nsi <- function(x, digits = 4L, ...) {
  cat(if (identical(x$first_stage, "linear"))
    "Scaled Index treatment effect with affine bridges\n" else if (identical(x$first_stage, "custom"))
    "Scaled Index treatment effect with custom bridges\n" else
    "Nonparametric Scaled Index treatment effect\n")
  if (!is.null(x$first_stage)) cat("First-stage bridge:", x$first_stage, "\n")
  stats::printCoefmat(x$coefficients, digits = digits)
  # Older saved summary objects did not retain the confidence level.
  label <- if (is.null(x$conf_level)) "Confidence interval" else
    paste0(format(100 * x$conf_level, trim = TRUE), "% confidence interval")
  cat(label, ": [", format(x$conf_int[[1L]], digits = digits), ", ",
    format(x$conf_int[[2L]], digits = digits), "]\n", sep = "")
  cat("Observations:", x$n)
  if (!is.null(x$n_folds)) cat(" Outer folds:", x$n_folds)
  if (!is.null(x$n_clusters)) cat(" Clusters:", x$n_clusters)
  cat("\nReference distribution:",
    if (is.finite(x$df)) paste0("Student t (df = ", x$df, ")") else "standard normal", "\n")
  cat("Benchmark estimate:", format(x$benchmark$estimate, digits = digits),
    " SE:", format(x$benchmark$se, digits = digits),
    " Variance ratio to benchmark:", format(x$variance_ratio, digits = digits), "\n")
  print(x$folds, row.names = FALSE)
  invisible(x)
}
