# Covariate engine entry with explicit design context for all nested fits.
.nsi_fit_design <- function(
    outcomes, treatment, assignment_prob, instruments, covariates = NULL,
    data = NULL, measurement_types = NULL, covariate_types = NULL,
    bridge_mode = c("conditional", "adjustment_only"),
    calibration = c("common", "covariate_dependent"),
    bridge_basis = NULL, instrument_basis = NULL, calibration_basis = NULL,
    n_folds = 5L, fold_id = NULL, cross_validate = TRUE, cv_control = NULL,
    regression_control = NULL, projection_control = NULL,
    conf_level = .95, seed = NULL, control = list(), cluster = NULL,
    propensity_control = NULL) {
  call <- match.call()
  first_stage <- "nonparametric"
  bridge_mode <- match.arg(bridge_mode); calibration <- match.arg(calibration)
  if (bridge_mode == "adjustment_only" && calibration != "common")
    stop("adjustment_only requires common calibration; use conditional for covariate-dependent bridges.")
  if (bridge_mode != "adjustment_only" && !is.null(projection_control))
    stop("projection_control applies only to bridge_mode='adjustment_only'.")
  .mb_scalar(conf_level, "conf_level", 0, 1)
  if (conf_level <= 0 || conf_level >= 1) stop("conf_level must be strictly between 0 and 1.")
  if (!is.logical(cross_validate) || length(cross_validate) != 1L || is.na(cross_validate))
    stop("cross_validate must be TRUE or FALSE.")
  seed <- .mb_seed(seed)
  control <- .mb_control(control, measurement_bridge_control, "control")
  if (cross_validate && (!is.null(control$bridge_penalty) || !is.null(control$correction_penalty)))
    stop("Fixed bridge/correction penalties cannot be combined with cross_validate=TRUE.")
  if (!cross_validate && !is.null(cv_control)) stop("cv_control requires cross_validate=TRUE.")
  if (!is.null(data) && !is.data.frame(data)) data <- as.data.frame(data, stringsAsFactors = FALSE)
  # Parse the existing outcome/instrument interface first; types are reconciled below.
  d <- .mb_input(outcomes, treatment, instruments, data, measurement_types, instrument_basis,
    require_full_l2 = TRUE)
  x <- .mbx_covariate_input(covariates, data, d$n, covariate_types, instrument_basis)
  if (length(intersect(names(x$X), c(names(d$Y), d$treatment_name))))
    stop("Pre-treatment covariate names must be distinct from treatment and outcome names.")
  d$X <- x$X; d$x_types <- x$types; d$mode <- bridge_mode; d$calibration <- calibration
  d$regression_tune <- cross_validate
  d$cluster <- .nsi_cluster(cluster, data, d$n)
  estimated <- identical(assignment_prob, "estimate")
  d$propensity_settings <- if (estimated)
    .mb_control(propensity_control, nsi_propensity_control, "propensity_control") else NULL
  assignment <- if (estimated) list(e = rep(NA_real_, d$n), source = "estimated_cross_fitted") else
    .mbx_assignment(assignment_prob, d$X, data, d$n)
  d$e <- assignment$e
  for (j in d$auxiliary) {
    if (bridge_mode == "conditional" && !all(names(d$X) %in% names(d$W[[j]])))
      stop("conditional bridge instruments for ", j, " must explicitly include every covariate: ",
           paste(setdiff(names(d$X), names(d$W[[j]])), collapse = ", "),
           ". Use adjustment_only if only the original bridge moments are justified.")
    for (nm in intersect(names(d$X), names(d$W[[j]]))) {
      if (!identical(as.character(d$X[[nm]]), as.character(d$W[[j]][[nm]])))
        stop("Instrument covariate ", nm, " disagrees with covariates.")
      d$w_types[[j]][[nm]] <- d$x_types[[nm]]
    }
    if (d$types[[j]] == "continuous" && all(d$w_types[[j]] == "categorical"))
      stop("Full L2 identification is impossible for continuous measurement ", j,
           " using only finite categorical instruments.")
    if (calibration == "covariate_dependent" && d$types[[j]] == "continuous") {
      excluded <- c(names(d$X), d$treatment_name)
      if (!any(d$w_types[[j]][setdiff(names(d$w_types[[j]]), excluded)] == "continuous"))
        stop("A continuous covariate-dependent bridge for ", j,
             " requires continuous conditioning variation beyond X and treatment; finite conditional instrument cells cannot identify full L2(Yj,X).")
    }
  }
  if (is.null(instrument_basis) && ncol(d$X)) instrument_basis <- list(type = "bounded_ns", df = 3L)
  cv_settings <- if (cross_validate)
    .mb_control(cv_control, measurement_bridge_covariate_cv_control, "cv_control") else NULL
  if (!cross_validate && is.null(regression_control)) regression_control <- list(
    basis_grid = list(linear = list(type = "poly", degree = 1L)), penalty_grid = 0)
  regression_settings <- .mb_control(regression_control, measurement_bridge_regression_control, "regression_control")
  projection_settings <- if (bridge_mode == "adjustment_only") {
    if (is.null(projection_control)) regression_settings else
      .mb_control(projection_control, measurement_bridge_regression_control, "projection_control")
  } else NULL
  d$projection_settings <- projection_settings
  # Context-dependent schema checks happen before any fold can use fallback.
  .mbx_regression_input(d$X, d$Y[[1L]], d$Z, seq_len(d$n), d$x_types,
    regression_settings, control)
  if (!is.null(projection_settings)) .mbx_regression_input(
    d$X, d$Y[[1L]], d$Z, seq_len(d$n), d$x_types, projection_settings, control)
  d$first_stage <- first_stage
  .mb_check_specs(d, bridge_basis, instrument_basis, control)
  .mbx_check_calibration_basis(calibration_basis, d, control)
  if (cross_validate) .mb_check_cv_specs(d, bridge_basis, instrument_basis, control, cv_settings)
  .mbx_fixed_penalties(d, d$n, control)
  folds <- .nsi_folds(d$n, n_folds, seed, fold_id, d$cluster)
  # Canonical labels make replay with the returned fold_id preserve seed offsets.
  folds <- match(folds, unique(folds))
  K <- max(folds); n <- d$n; J <- length(d$auxiliary)
  contributions <- benchmark <- delta <- probability_predictions <- numeric(n)
  propensity_fits <- vector("list", K)
  predictions <- matrix(0, n, 2L, dimnames = list(NULL, c("mu0", "mu1")))
  corrections <- raw_corrections <- weights <- projection_adjustment <-
    matrix(0, n, J, dimnames = list(NULL, d$auxiliary))
  cv <- regression_cv <- projection_cv <- fold_fits <- training <- evaluation <- basis_metadata <-
    regression_metadata <- vector("list", K)
  statuses <- vector("list", K)
  for (k in seq_len(K)) {
    tr <- which(folds != k); va <- which(folds == k)
    regression <- .nsi_regression_fit(d, tr, regression_settings, control,
      .mb_seed(seed, k * 104729 + 17))
    mu <- .mbx_regression_predict(regression, d$X[va, , drop = FALSE])
    if (!identical(dim(mu), c(length(va), 2L)) || any(!is.finite(mu)))
      stop("Invalid outer evaluation arm-regression predictions in fold ", k, ".")
    predictions[va, ] <- mu
    delta[va] <- mu[, 2L] - mu[, 1L]
    e <- .nsi_probabilities(regression, d, va)
    probability_predictions[va] <- e
    propensity_fits[k] <- list(regression$propensity)
    a <- d$Z[va] / e - (1 - d$Z[va]) / (1 - e)
    benchmark[va] <- delta[va] + a * (d$Y[[1L]][va] - mu[cbind(seq_along(va), d$Z[va] + 1L)])
    regression_cv[[k]] <- regression$cv
    regression_metadata[[k]] <- list(selected = regression$selected, training_indices = tr,
      models = lapply(regression$models, function(m) list(kind = m$kind,
        dimension = m$dimension, rank = m$rank, training_n = m$training_n,
        penalty = m$penalty, basis = m$basis$info, diagnostics = m$diagnostics)))
    tuning <- NULL
    penalties <- .mbx_fixed_penalties(d, length(tr), control)
    result <- tryCatch({
      pb <- bridge_basis; bb <- instrument_basis
      if (J && cross_validate) {
        tuning <- .mbx_tune(d, tr, bridge_basis, instrument_basis, control,
          regression_settings, cv_settings, .mb_seed(seed, k * 104729), calibration_basis)
        penalties <- tuning$penalties
        pb <- tuning$selected_basis$bridge_basis; bb <- tuning$selected_basis$instrument_basis
      }
      .mbx_fit_core(d, tr, pb, bb, control, penalties, regression = regression,
        regression_settings = regression_settings, seed = .mb_seed(seed, k * 104729 + 31),
        calibration_basis = calibration_basis)
    }, error = identity)
    status <- if (!J) "benchmark_only" else "ok"
    reason <- ""
    if (inherits(result, "error")) {
      if (control$failure_action == "error")
        stop("Outer training fold ", k, ": ", conditionMessage(result), call. = FALSE)
      reason <- conditionMessage(result); status <- "benchmark_fallback"
      cv[k] <- list(if (!is.null(result$cv)) result$cv else tuning)
      contributions[va] <- benchmark[va]
      core <- NULL
    } else {
      core <- result
      cv[k] <- list(tuning)
      ev <- tryCatch(.mbx_evaluate_core(core, d, va), error = function(e)
        stop("Outer evaluation fold ", k, ": ", conditionMessage(e), call. = FALSE))
      corrections[va, ] <- ev$corrections
      raw_corrections[va, ] <- ev$raw_corrections
      weights[va, ] <- ev$weights
      projection_adjustment[va, ] <- ev$projection_adjustment
      contributions[va] <- benchmark[va] + rowSums(corrections[va, , drop = FALSE])
      if (J && isTRUE(core$zero_correction)) status <- "zero_correction"
      evaluation[[k]] <- ev$diagnostics
      training[[k]] <- list(bridges = lapply(core$bridges, function(b) b$fit$diagnostics),
        joint = core$joint$diagnostics, projection = if (!is.null(core$projection)) core$projection$regression$selected else NULL)
      projection_cv[k] <- list(if (!is.null(core$projection)) core$projection$regression$cv else NULL)
      basis_metadata[[k]] <- lapply(core$bridges, function(b)
        list(bridge = b$p_basis$info, instrument = b$b_basis$info,
          bridge_diagnostics = b$p_basis$diagnostics, instrument_diagnostics = b$b_basis$diagnostics))
    }
    statuses[[k]] <- data.frame(fold = k, n_train = length(tr), n_valid = length(va),
      status = status, reason = reason, stringsAsFactors = FALSE)
    if (control$keep_fits) fold_fits[[k]] <- list(regression = regression, core = core,
      mu = regression, bridges = core$bridges, joint = core$joint,
      penalties = penalties, status = status, train_indices = tr)
  }
  if (any(!is.finite(contributions))) stop("Nonfinite completed covariate contributions.")
  estimate <- mean(contributions); influence <- contributions - estimate
  V <- mean(influence^2); se <- sqrt(V / n); q <- stats::qnorm((1 + conf_level) / 2)
  Vb <- mean((benchmark - mean(benchmark))^2)
  statuses <- do.call(rbind, statuses)
  if (any(statuses$status == "benchmark_fallback"))
    warning(sum(statuses$status == "benchmark_fallback"),
      " outer training fold(s) used the covariate-adjusted benchmark fallback; inspect diagnostics$folds.", call. = FALSE)
  has_continuous <- any(d$types == "continuous") || any(d$x_types == "continuous") ||
    any(vapply(d$w_types, function(t) any(t == "continuous"), logical(1)))
  fit <- list(call = call, implementation_version = "covariates-0.1.0",
    coefficients = c(ATE = estimate), estimate = estimate,
    vcov = matrix(V / n, 1L, 1L, dimnames = list("ATE", "ATE")), se = se,
    conf_int = c(lower = estimate - q * se, upper = estimate + q * se), conf_level = conf_level,
    asymptotic_variance = V, n = n, contributions = contributions, influence = influence,
    benchmark_contributions = benchmark,
    benchmark = list(estimate = mean(benchmark), se = sqrt(Vb / n), asymptotic_variance = Vb,
      type = "covariate_adjusted"), variance_ratio = if (Vb > 0) V / Vb else NA_real_,
    mu_predictions = predictions, conditional_contrast = delta,
    propensity_predictions = probability_predictions, propensity_fits = propensity_fits,
    corrections = corrections, raw_corrections = raw_corrections, weights = weights,
    projection_adjustment = projection_adjustment, fold_id = folds,
    fold_fits = if (control$keep_fits) fold_fits else NULL,
    diagnostics = list(folds = statuses, training = training, evaluation = evaluation),
    cv = cv, regression_cv = regression_cv, projection_cv = projection_cv,
    regression_metadata = regression_metadata,
    basis_metadata = basis_metadata, population_model = paste(
      "full_l2_covariates", bridge_mode, calibration, sep = "/"),
    population_assumptions_verified = FALSE,
    inference_regime = if (has_continuous) "sieve_assumptions_required" else
      "finite_auxiliary_and_covariate_support_assumptions_required",
    computational_regime = setNames(ifelse(d$types == "categorical" &
      !(calibration == "covariate_dependent" && any(d$x_types == "continuous")), "full_category_basis", "sieve"), d$auxiliary),
    inference = paste("Normal interval for a population ATE under independent Bernoulli assignment with known probabilities.",
      "The full contribution includes covariate treatment-effect variation. Valid bridges, identification, score consistency",
      "and bridge-bias rates remain assumptions; diagnostics do not certify efficiency."),
    settings = list(first_stage = first_stage,
      assignment_prob = probability_predictions, assignment_source = assignment$source,
      assignment_mechanism = if (estimated) "estimated_conditional_assignment" else "known_assignment",
      propensity_control = d$propensity_settings, covariate_names = names(d$X),
      covariate_types = d$x_types, measurement_types = d$types,
      instrument_types = d$w_types, instrument_names = lapply(d$W, names),
      bridge_mode = bridge_mode, calibration = calibration, bridge_basis = bridge_basis,
      instrument_basis = instrument_basis, calibration_basis = calibration_basis,
      n_folds = K, cross_validate = cross_validate, cv_control = cv_settings,
      regression_control = regression_settings, projection_control = projection_settings,
      seed = seed, control = control))
  class(fit) <- c("measurement_bridge_covariate_ate", "measurement_bridge_ate")
  fit
}

#' @export
