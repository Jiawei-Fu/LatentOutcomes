#' Training-only tuning for the GMM bridge first stage
#'
#' Select bridge bases and penalties inside outer training samples. The GMM
#' representer is fitted by an exact minimum-norm balance equation; no NSI
#' correction penalty is selected.
#'
#' @inheritParams measurement_bridge_cv_control
#' @return A settings list for `cv_control` in [estlatent_gmm()].
#' @export
gmm_cv_control <- function(n_folds = 3L, bridge_grid = c(0, .01, .1, 1),
    validation_ridge = 1e-8, basis_grid = NULL,
    validation_instrument_basis = list(type = "bounded_ns", df = 3L),
    bridge_loss = c("u_statistic", "moment")) {
  ans <- measurement_bridge_cv_control(n_folds = n_folds,
    bridge_grid = bridge_grid, correction_grid = 0, include_zero = FALSE,
    validation_ridge = validation_ridge, basis_grid = basis_grid,
    validation_instrument_basis = validation_instrument_basis,
    bridge_loss = match.arg(bridge_loss))
  ans[c("correction_grid", "include_zero")] <- NULL
  ans
}

# Minimum-L2 instrument representer of the treatment-weighted bridge functional.
# C' eta = E[P a] makes the held-out score orthogonal to bridge perturbations
# in the fitted P span. This is not a regression of Y1 on Yj.
.lo_gmm_representer <- function(P, B, a, control) {
  n <- nrow(P)
  C <- crossprod(B, P) / n
  G <- crossprod(B) / n
  target <- crossprod(P, a) / n
  inverse_C <- .mb_solver_spd(G, C, "GMM representer instrument Gram",
    control$rank_tol, control$max_condition)$solution
  normal <- .mb_solver_spd(crossprod(C, inverse_C), target,
    "GMM representer moment system", control$rank_tol, control$max_condition)
  eta <- drop(inverse_C %*% normal$solution)
  balance <- drop(crossprod(C, eta) - target)
  list(coefficients = eta, target = drop(target), balance = balance,
    condition = normal$condition,
    training_norm = mean(drop(B %*% eta)^2))
}

.lo_gmm_pool <- function(scores, cluster, weight, control) {
  n <- nrow(scores); p <- ncol(scores)
  means <- colMeans(scores)
  centered <- sweep(scores, 2L, means, "-")
  independent <- if (is.null(cluster)) centered else
    rowsum(centered, cluster, reorder = FALSE)
  omega <- crossprod(independent) / n
  # With one score there is nothing to optimize, including the zero-variance case.
  if (weight == "identity" || p == 1L) weights <- rep(1 / p, p) else {
    solution <- tryCatch(.mb_solver_spd(omega, rep(1, p),
      "GMM score covariance", control$rank_tol, control$max_condition)$solution,
      error = function(e) stop(conditionMessage(e),
        " Use gmm_weight = 'identity' to request equal weights explicitly.", call. = FALSE))
    weights <- as.numeric(solution / sum(solution))
  }
  names(weights) <- colnames(scores)
  contributions <- drop(scores %*% weights)
  list(weights = weights, means = means, covariance = omega,
    contributions = contributions, influence = drop(centered %*% weights),
    covariance_rank = .mb_solver_rank(omega, control$rank_tol)$rank)
}

#' Estimate a latent-outcome treatment effect by second-stage GMM
#'
#' Fit measurement bridges on training folds, construct orthogonal held-out
#' treatment-effect scores, and combine their means by scalar GMM. The first
#' outcome fixes the effect scale. The default first stage uses the same
#' nonparametric bridge fitting and training-only bridge selection as NSI.
#'
#' @inheritParams estlatent_nsi
#' @param first_stage `"nonparametric"` (default) or `"sem"`. Supplying a
#'   measurement syntax string selects `"sem"` when this argument is omitted.
#' @param measurement_models A single lavaan measurement syntax string, such as
#'   `"eta =~ 1*Y1 + Y2 + Y3"`. Only identified continuous single-factor models
#'   with the benchmark loading fixed to one and common calibration are supported.
#'   All resolved auxiliary types must be continuous for SEM. Specify
#'   `measurement_types = "continuous"` to force continuous treatment of auxiliaries.
#'   The optional **lavaan** package fits loadings and intercepts on each training
#'   sample, then converts them to bridges; no individual factor scores are used.
#'   Fixed/equal loadings and compatible residual covariances are supported.
#'   Custom bridge-formula lists are not supported. See [gmm_measurement_models()].
#' @param mod Optional second-stage regression formula, for example
#'   `eta ~ Z + X_1 + X_2` or `~ Z + X_1 + X_2` (also accepted as a string).
#'   Here `eta` is a latent-outcome label, not a data column. The right-hand side
#'   may use only the declared treatment and pretreatment `covariates`; include
#'   every covariate in each bridge instrument set. Fixed transformations and
#'   interactions are supported; sample-dependent transformations are rejected.
#'   With `mod = NULL`, estimate the ATE using known or estimated assignment
#'   probabilities. With a formula, estimate the benchmark-scale linear
#'   projection coefficients; omit `assignment_prob`, `propensity_control` and
#'   `regression_control`, which do not apply to these regression moments.
#'   Put the regression in `mod`, not inside the measurement-model string.
#' @param assignment_prob Defaults to `"estimate"` for ATE estimation. Each
#'   training split estimates treatment probabilities from the supplied
#'   pretreatment covariates, or uses its treatment proportion if there are
#'   none. A known probability can be supplied as a scalar, aligned numeric
#'   vector, column name or function of the covariate frame. Varying probabilities
#'   must be functions of the included covariates. Omit this argument when using
#'   a regression formula in `mod`, which uses no assignment probabilities.
#' @param instruments By default (`NULL`), each auxiliary's conditioning set
#'   contains treatment, all declared covariates and the other auxiliaries. The
#'   benchmark and that auxiliary are excluded. To choose different valid
#'   instruments, supply a list named by auxiliary with column names in `data`
#'   or aligned data frames. Include treatment and every declared covariate.
#' @param cv_control Bridge-only tuning settings from [gmm_cv_control()].
#' @param control Numerical settings from [nsi_control()]. GMM uses no correction
#'   penalty, and fails explicitly on fitting failures. `correction_penalty`
#'   must be `NULL`; `failure_action` must be `"error"` when supplied.
#' @param gmm_weight `"efficient"` uses the inverse covariance of all held-out
#'   scores, including the benchmark. `"identity"` gives equal weights.
#'   Weights sum to one and efficient weights can be negative. Singular or
#'   ill-conditioned efficient covariance produces an error, with no hidden
#'   ridge or dropped score. Clustered fits use cluster-summed covariance.
#' @details Let `a = Z/e(X) - (1-Z)/(1-e(X))`, `phi_j = P_j theta_j`, and
#'   `u_j = Y1 - phi_j`. Each training sample fits a minimum-L2 representer
#'   `q_j = B_j eta_j` subject to `E_train[P_j * q_j] = E_train[P_j * a]`.
#'   The held-out scores are the benchmark augmented inverse-probability score
#'   `s_0` and `s_j = s_0 + (q_j - a) * u_j`. This correction accounts for
#'   first-stage bridge estimation through orthogonality; simply pooling fitted
#'   bridge outcomes would not do so. The second stage minimizes the quadratic
#'   GMM criterion for the common mean of these scores.
#'
#'   All bridge conditioning sets must include treatment and every covariate.
#'   Common and covariate-dependent calibration are available for nonparametric
#'   bridges. Missing data and unsupported settings are explicit errors.
#'   The SEM branch fits `Y_j = nu_j + lambda_j * eta + error_j` and constructs
#'   `phi_j = nu_1 + (Y_j - nu_j)/lambda_j` with `lambda_1 = 1`. Its bridge
#'   derivatives lie in the same affine span used for representer balance.
#'   The conditional bridge assumptions are still required; a fitted covariance
#'   model alone does not establish them. Multiple factors, ordinal measurement
#'   links and structural regressions inside the measurement syntax are rejected.
#'   This does not reproduce the legacy package's joint SEM estimator.
#'
#'   SEM has no bridge-basis or bridge-penalty CV. `cross_validate` continues
#'   to control benchmark-regression and propensity tuning. `cv_control`,
#'   `bridge_basis`, `calibration_basis` and bridge penalties do not apply to
#'   SEM and are rejected when supplied. Instrument features remain available
#'   through `instrument_basis` for fitting the orthogonal representers.
#'
#'   Standard errors use the full centered, pooled orthogonal score. The
#'   first-order effect of estimating the pooling weights vanishes when all
#'   score means share the target. Inference requires valid bridges, overlap,
#'   identification, whole-score consistency, and bridge/representer product
#'   bias rates. Estimated assignment probabilities additionally require
#'   propensity/outcome-regression and propensity/bridge error products to be
#'   negligible at the root-n scale. Conditional bridge moments include all
#'   covariates, so the first-order propensity derivative vanishes at the true
#'   bridge and benchmark outcome regressions. Causal interpretation also
#'   requires the conditional treatment-assignment assumptions.
#'   Cross-fitting and CV do not by themselves establish these
#'   assumptions. Cluster inference requires many independent clusters.
#'
#'   With `assignment_prob = "estimate"`, each outer training sample selects
#'   its propensity specification using only its own inner folds, then refits
#'   it on that outer training sample. That model's training predictions enter
#'   the representer balance target, and its held-out predictions enter every
#'   score. Outcome regression and propensity fits share the outer training
#'   sample but have separate tuning criteria. All built-in folds preserve
#'   clusters. With `cross_validate = FALSE`, the first propensity basis and
#'   penalty are used. Probabilities are never clipped.
#'   No GMM specification p-value is derived from adaptively selected scores;
#'   use the separate fixed-basis [nsi_spec_test()] for its documented null.
#'   With a regression formula, let `D` be the model-matrix row, `M = E[D D']`,
#'   and `beta = M^{-1} E[D eta]`. The benchmark moment is
#'   `D * (Y1 - D' beta)`; auxiliary moments add
#'   `(q_j - D) * (Y1 - phi_j)`, where the vector representer balances
#'   `E_train[P_j q_j'] = E_train[P_j D']`. The full stacked GMM sandwich uses
#'   the derivative `-E[D D']`, so it includes uncertainty from the random
#'   regression design and first-stage bridge estimation. This target is a
#'   linear projection, not automatically a vector of causal effects. Linking
#'   the benchmark projection to latent eta requires `E[D * (Y1 - eta)] = 0`. The
#'   treatment coefficient equals a causal effect under suitable assignment
#'   and effect-model assumptions; interactions and varying assignment can
#'   change its interpretation. No propensity is needed for the projection.
#'   Regression GMM separates the benchmark moments from zero-mean correction
#'   contrasts. It removes only numerical row-level redundancy in those contrasts
#'   and reports the retained rank and tolerance. The remaining covariance must
#'   be positive definite and well conditioned; no ridge is added.
#'   Formula mode is a package extension, not the paper's NSI estimator.
#'
#' @return With `mod` supplied, an `estlatent_gmm_regression` object with a named
#'   coefficient vector, full covariance matrix, coefficient table, design and
#'   moment matrices, GMM operator, and fold diagnostics. Standard `summary()`,
#'   `coef()`, `vcov()`, `confint()` and `nobs()` work for every coefficient.
#'   With `mod = NULL`, an object of class `estlatent_gmm`, also inheriting `nsi` and
#'   `measurement_bridge_ate`. Standard `summary()`, `coef()`, `vcov()`,
#'   `confint()` and `nobs()` work. In addition to the common estimate,
#'   covariance, benchmark and fold diagnostics, it contains `score_matrix`,
#'   `score_means`, `gmm_weights`, and `moment_covariance` (the covariance of
#'   root-n score means, before any CR1 multiplier). `fold_fits`, when requested
#'   through `keep_fits`, retains bridges and representers for each training fold.
#'   `propensity_predictions` contains the row-aligned held-out probabilities;
#'   `propensity_fits` retains the estimated outer-fold models and their tuning
#'   records, even when `keep_fits = FALSE`. Known-probability fits have `NULL`
#'   entries in `propensity_fits`.
#'   SEM fits additionally retain a `measurement_fits` list with fold-specific
#'   loadings, intercepts, model diagnostics and training indices. Full lavaan
#'   objects are retained only with `control = list(keep_fits = TRUE)`.
#' @examples
#' dat <- simulate_nsi(800, seed = 42)
#' fit <- estlatent_gmm(c("Y1", "Y2", "Y3"), "Z",
#'   measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
#'   data = dat, seed = 2026)
#' summary(fit)
#' fit$gmm_weights
#' @seealso [estlatent_nsi()], [gmm_cv_control()], [nsi_spec_test()]
#' @export
estlatent_gmm <- function(outcomes, treatment, assignment_prob = "estimate", instruments = NULL,
    covariates = NULL, data = NULL, measurement_types = "continuous", covariate_types = NULL,
    calibration = c("common", "covariate_dependent"),
    bridge_basis = NULL, instrument_basis = NULL, calibration_basis = NULL,
    n_folds = 5L, fold_id = NULL, cross_validate = TRUE, cv_control = NULL,
    regression_control = NULL, conf_level = .95, seed = NULL, control = list(),
    cluster = NULL, small_sample = TRUE,
    first_stage = c("nonparametric", "sem"),
    gmm_weight = c("efficient", "identity"), propensity_control = NULL,
    measurement_models = NULL, mod = NULL) {
  call <- match.call()
  if (!is.null(measurement_models)) {
    if (!is.character(measurement_models) || length(measurement_models) != 1L ||
        is.na(measurement_models) || !nzchar(measurement_models))
      stop("measurement_models must be one SEM syntax string; custom bridge formulas have been removed.")
    if (missing(first_stage)) first_stage <- "sem" else if (match.arg(first_stage) != "sem")
      stop("first_stage conflicts with the supplied SEM measurement_models.")
  }
  calibration <- match.arg(calibration); first_stage <- match.arg(first_stage)
  if (first_stage == "sem" && is.null(measurement_models))
    stop("first_stage = 'sem' requires measurement_models.")
  if (first_stage == "sem" && calibration != "common")
    stop("SEM measurement models require calibration = 'common'.")
  if (first_stage == "sem" && !is.null(calibration_basis))
    stop("calibration_basis cannot be combined with SEM measurement_models.")
  if (first_stage == "sem" && (!is.null(bridge_basis) || !is.null(cv_control)))
    stop("SEM measurement models do not use bridge_basis or cv_control; regression and propensity tuning have separate controls.")
  regression_mode <- !is.null(mod)
  if (regression_mode && missing(assignment_prob)) assignment_prob <- NULL
  if (regression_mode && (!is.null(assignment_prob) || !is.null(propensity_control) ||
      !is.null(regression_control)))
    stop("With mod, omit assignment_prob, propensity_control and regression_control: the second stage estimates regression projection coefficients without propensity or outcome-regression nuisance fits.")
  if (!regression_mode && is.null(assignment_prob))
    stop("For ATE estimation, supply a known assignment_prob or use the default 'estimate'.")
  gmm_weight <- match.arg(gmm_weight)
  estimated <- identical(assignment_prob, "estimate")
  if (!estimated && !is.null(propensity_control))
    stop("propensity_control requires assignment_prob = 'estimate'.")
  for (nm in c("cross_validate", "small_sample")) {
    value <- get(nm)
    if (!is.logical(value) || length(value) != 1L || is.na(value))
      stop(nm, " must be TRUE or FALSE.")
  }
  .mb_scalar(conf_level, "conf_level", 0, 1)
  if (conf_level <= 0 || conf_level >= 1) stop("conf_level must be strictly between 0 and 1.")
  seed <- .mb_seed(seed)
  if (is.null(control)) control <- list()
  if (!is.list(control)) stop("control must be a named list.")
  if (is.null(control$failure_action)) control$failure_action <- "error"
  control <- .mb_control(control, measurement_bridge_control, "control")
  if (control$failure_action != "error")
    stop("GMM requires control$failure_action = 'error'; it does not silently replace scores.")
  if (!is.null(control$correction_penalty)) stop("GMM does not use correction_penalty.")
  if (first_stage == "sem" && (!is.null(control$bridge_penalty) || control$critic_penalty != 0))
    stop("SEM measurement models do not use bridge_penalty or critic_penalty.")
  if (cross_validate && !is.null(control$bridge_penalty))
    stop("Fixed bridge_penalty cannot be combined with cross_validate = TRUE.")
  if (!cross_validate && !is.null(cv_control)) stop("cv_control requires cross_validate = TRUE.")
  cv_settings <- if (cross_validate && first_stage != "sem")
    .mb_control(cv_control, gmm_cv_control, "cv_control") else NULL
  if (!is.null(data) && !is.data.frame(data)) data <- as.data.frame(data, stringsAsFactors = FALSE)
  d <- .mb_input(outcomes, treatment, instruments, data, measurement_types,
    instrument_basis, require_full_l2 = first_stage == "nonparametric",
    covariates = covariates, covariate_types = covariate_types)
  d$first_stage <- first_stage
  d$mode <- "conditional"
  d$calibration <- calibration; d$regression_tune <- cross_validate
  d$cluster <- .nsi_cluster(cluster, data, d$n)
  d$propensity_settings <- if (estimated)
    .mb_control(propensity_control, nsi_propensity_control, "propensity_control") else NULL
  assignment <- if (regression_mode) list(e = rep(NA_real_, d$n),
    source = "not_used_for_regression") else if (estimated) list(e = rep(NA_real_, d$n),
    source = "estimated_cross_fitted") else .mbx_assignment(assignment_prob, d$X, data, d$n)
  d$e <- assignment$e
  if (!regression_mode && !estimated && length(d$auxiliary) && length(unique(d$e)) > 1L) {
    if (!ncol(d$X))
      stop("Varying GMM assignment probabilities require their pretreatment covariates in covariates and every instrument set.")
    keys <- .mb_cell_keys(d$X, lapply(d$X, function(v) unique(as.character(v))))
    if (any(vapply(split(d$e, keys), function(e) length(unique(e)) > 1L, logical(1))))
      stop("Assignment probabilities differ for identical covariate rows; include all assignment covariates.")
  }
  for (j in d$auxiliary) {
    if (!all(names(d$X) %in% names(d$W[[j]])))
      stop("GMM bridge instruments for ", j, " must explicitly include every covariate.")
    if (first_stage == "nonparametric" && d$types[[j]] == "continuous" &&
        calibration == "covariate_dependent" &&
        !any(d$w_types[[j]][setdiff(names(d$W[[j]]), c(names(d$X), d$treatment_name))] == "continuous") &&
        length(unique(d$Y[[j]])) > nrow(unique(d$W[[j]][, setdiff(names(d$W[[j]]), names(d$X)), drop = FALSE])))
      stop("A continuously distributed covariate-dependent bridge requires continuous instrument variation beyond X and treatment.")
  }
  sem_spec <- NULL
  if (first_stage == "sem") {
    sem_spec <- .lo_sem_spec(measurement_models, d)
    bridge_basis <- list(type = "poly", degree = 1L)
  }
  if (is.null(instrument_basis) && ncol(d$X))
    instrument_basis <- list(type = "bounded_ns", df = 3L)
  if (!cross_validate && is.null(regression_control)) regression_control <- list(
    basis_grid = list(linear = list(type = "poly", degree = 1L)), penalty_grid = 0)
  regression_settings <- .mb_control(regression_control,
    measurement_bridge_regression_control, "regression_control")
  if (!regression_mode) .mbx_regression_input(d$X, d$Y[[1L]], d$Z, seq_len(d$n), d$x_types,
    regression_settings, control)
  .mb_check_specs(d, bridge_basis, instrument_basis, control)
  .mbx_check_calibration_basis(calibration_basis, d, control)
  if (cross_validate && first_stage != "sem")
    .mb_check_cv_specs(d, bridge_basis, instrument_basis, control, cv_settings)
  .mbx_fixed_penalties(d, d$n, control)
  if (regression_mode) return(.lo_gmm_regression_fit(d, mod, data,
    bridge_basis, instrument_basis, calibration_basis, cv_settings,
    regression_settings, control, n_folds, fold_id, cross_validate,
    conf_level, seed, gmm_weight, small_sample, sem_spec, call))
  folds <- .nsi_folds(d$n, n_folds, seed, fold_id, d$cluster)
  n <- d$n; K <- max(folds); J <- length(d$auxiliary)
  scores <- matrix(NA_real_, n, J + 1L, dimnames = list(NULL,
    c(names(d$Y)[1L], d$auxiliary)))
  predictions <- matrix(NA_real_, n, 2L, dimnames = list(NULL, c("mu0", "mu1")))
  probability_predictions <- numeric(n)
  propensity_fits <- vector("list", K)
  measurement_fits <- if (first_stage == "sem") vector("list", K) else NULL
  q_predictions <- phi_predictions <- matrix(NA_real_, n, J,
    dimnames = list(NULL, d$auxiliary))
  cv <- regression_cv <- fits <- training <- evaluation <- metadata <- vector("list", K)
  status <- vector("list", K)
  for (k in seq_len(K)) {
    tr <- which(folds != k); va <- which(folds == k)
    regression <- .nsi_regression_fit(d, tr, regression_settings, control,
      .mb_seed(seed, k * 104729 + 17))
    benchmark <- .mbx_benchmark(regression, d, va)
    predictions[va, ] <- benchmark$mu; scores[va, 1L] <- benchmark$contribution
    probability_predictions[va] <- benchmark$e
    propensity_fits[k] <- list(regression$propensity)
    regression_cv[k] <- list(regression$cv)
    penalties <- .mbx_fixed_penalties(d, length(tr), control)
    pb <- bridge_basis; bb <- instrument_basis
    if (J && cross_validate && first_stage != "sem") {
      tuning <- .mbx_tune(d, tr, bridge_basis, instrument_basis, control,
        regression_settings, cv_settings, .mb_seed(seed, k * 104729),
        calibration_basis, bridge_only = TRUE)
      cv[k] <- list(tuning)
      penalties <- tuning$penalties
      pb <- tuning$selected_basis$bridge_basis; bb <- tuning$selected_basis$instrument_basis
    }
    prepared <- .mbx_prepare(d, tr, pb, bb, control, calibration_basis)
    if (first_stage == "sem") {
      measurement <- .lo_sem_fit(sem_spec, d, tr, prepared, control)
      bridges <- measurement$bridges
      measurement_fits[[k]] <- measurement$measurement_fit
    } else bridges <- .mb_fit_prepared(prepared, penalties$bridge, control)
    representers <- stats::setNames(vector("list", J), d$auxiliary)
    evaluation[[k]] <- stats::setNames(vector("list", J), d$auxiliary)
    train_probability <- .nsi_probabilities(regression, d, tr)
    atr <- d$Z[tr] / train_probability - (1 - d$Z[tr]) / (1 - train_probability)
    ava <- d$Z[va] / benchmark$e - (1 - d$Z[va]) / (1 - benchmark$e)
    for (j in d$auxiliary) {
      b <- bridges[[j]]
      r <- .lo_gmm_representer(b$p_basis$X, b$b_basis$X, atr, control)
      representers[[j]] <- r
      basis <- .mbx_predict_bridge(b, d, va)
      phi <- drop(basis$P %*% b$fit$theta)
      qj <- drop(basis$B %*% r$coefficients)
      residual <- d$Y[[1L]][va] - phi
      scores[va, j] <- benchmark$contribution + (qj - ava) * residual
      phi_predictions[va, j] <- phi; q_predictions[va, j] <- qj
      evaluation[[k]][[j]] <- list(
        bridge_moments = drop(crossprod(basis$B, residual) / length(va)),
        balance = drop(crossprod(basis$P, qj - ava) / length(va)),
        representer_rms = sqrt(mean(qj^2)))
    }
    training[[k]] <- list(bridges = lapply(bridges, function(b) b$fit$diagnostics),
      representers = representers)
    metadata[[k]] <- lapply(bridges, function(b) list(bridge = b$p_basis$info,
      instrument = b$b_basis$info))
    status[[k]] <- data.frame(fold = k, n_train = length(tr), n_valid = length(va),
      status = if (J) "ok" else "benchmark_only", reason = "")
    if (control$keep_fits) fits[[k]] <- list(train_indices = tr,
      regression = regression, bridges = bridges, representers = representers,
      penalties = penalties)
  }
  if (any(!is.finite(scores))) stop("Nonfinite held-out GMM score.")
  pool <- .lo_gmm_pool(scores, d$cluster, gmm_weight, control)
  estimate <- mean(pool$contributions); influence <- pool$influence
  V <- mean(influence^2); se <- sqrt(V / n)
  benchmark <- scores[, 1L]; Vb <- mean((benchmark - mean(benchmark))^2)
  quantile <- stats::qnorm((1 + conf_level) / 2)
  fit <- list(call = call, coefficients = c(ATE = estimate), estimate = estimate,
    vcov = matrix(V / n, 1L, 1L, dimnames = list("ATE", "ATE")), se = se,
    conf_int = c(lower = estimate - quantile * se, upper = estimate + quantile * se),
    conf_level = conf_level, asymptotic_variance = V, n = n,
    contributions = pool$contributions, influence = influence,
    benchmark_contributions = benchmark,
    benchmark = list(estimate = mean(benchmark), se = sqrt(Vb / n),
      asymptotic_variance = Vb, type = "covariate_adjusted"),
    variance_ratio = if (Vb > 0) V / Vb else NA_real_,
    score_matrix = scores, score_means = pool$means, gmm_weights = pool$weights,
    moment_covariance = pool$covariance, covariance_rank = pool$covariance_rank,
    mu_predictions = predictions, bridge_predictions = phi_predictions,
    propensity_predictions = probability_predictions, propensity_fits = propensity_fits,
    measurement_fits = measurement_fits,
    representer_predictions = q_predictions, fold_id = folds,
    fold_fits = if (control$keep_fits) fits else NULL,
    cv = cv, regression_cv = regression_cv, basis_metadata = metadata,
    diagnostics = list(folds = do.call(rbind, status), training = training,
      evaluation = evaluation), population_assumptions_verified = FALSE,
    settings = list(first_stage = first_stage, gmm_weight = gmm_weight,
      benchmark_coding = d$benchmark_coding,
      measurement_coding = d$measurement_coding,
      measurement_models = measurement_models,
      assignment_prob = probability_predictions, assignment_source = assignment$source,
      assignment_mechanism = if (estimated) "estimated_conditional_assignment" else "known_assignment",
      propensity_control = d$propensity_settings,
      covariate_names = names(d$X), covariate_types = d$x_types,
      measurement_types = d$types, instrument_types = d$w_types,
      instrument_names = lapply(d$W, names), bridge_mode = "conditional",
      calibration = calibration, bridge_basis = bridge_basis,
      instrument_basis = instrument_basis, calibration_basis = calibration_basis,
      n_folds = K, cross_validate = cross_validate, cv_control = cv_settings,
      regression_control = regression_settings, seed = seed, control = control))
  class(fit) <- "measurement_bridge_ate"
  fit <- .nsi_inference(fit, d$cluster, small_sample, estimated)
  fit$inference <- paste(if (is.null(d$cluster))
    "Normal inference for independent observations." else
    paste0("Cluster-summed influence inference with t(", fit$df, ") reference."),
    if (estimated) "Assignment probabilities are estimated within training folds; overlap and conditional bridge moments are assumed." else
      "Known assignment probabilities and conditional bridge moments are assumed.",
    "Orthogonal-score inference requires identification, score consistency and bridge/representer product-bias rates.",
    if (estimated) "Estimated probabilities additionally require propensity/outcome-regression and propensity/bridge product-bias rates." else "")
  class(fit) <- c("estlatent_gmm", "nsi", "measurement_bridge_ate")
  fit
}

#' @export
summary.estlatent_gmm <- function(object, ...) {
  out <- summary.nsi(object, ...)
  out$gmm_weights <- object$gmm_weights
  out$score_means <- object$score_means
  out$first_stage <- object$settings$first_stage
  out$gmm_weight <- object$settings$gmm_weight
  out$estimated_propensity <- isTRUE(object$settings$estimated_propensity)
  out$propensity_range <- if (!is.null(object$propensity_predictions))
    range(object$propensity_predictions) else NULL
  class(out) <- c("summary.estlatent_gmm", "summary.nsi")
  out
}

#' @export
print.estlatent_gmm <- function(x, digits = 4L, ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' @export
print.summary.estlatent_gmm <- function(x, digits = 4L, ...) {
  cat("Latent outcome effect: second-stage GMM\n")
  cat("First stage:", x$first_stage, " | GMM weighting:", x$gmm_weight, "\n")
  cat("Assignment probabilities:", if (isTRUE(x$estimated_propensity))
    "estimated within training folds" else "known", "\n")
  if (isTRUE(x$estimated_propensity) && !is.null(x$propensity_range))
    cat("Held-out probability range: [", format(x$propensity_range[1L], digits = digits),
      ", ", format(x$propensity_range[2L], digits = digits), "]\n", sep = "")
  stats::printCoefmat(x$coefficients, digits = digits)
  cat(100 * x$conf_level, "% confidence interval: [",
    format(x$conf_int[1L], digits = digits), ", ",
    format(x$conf_int[2L], digits = digits), "]\n", sep = "")
  cat("Observations:", x$n, " Outer folds:", x$n_folds)
  if (!is.null(x$n_clusters)) cat(" Clusters:", x$n_clusters)
  cat("\nBenchmark estimate:", format(x$benchmark$estimate, digits = digits),
    " SE:", format(x$benchmark$se, digits = digits),
    " Variance ratio:", format(x$variance_ratio, digits = digits), "\n")
  cat("Score means and pooling weights:\n")
  print(cbind(Estimate = x$score_means, Weight = x$gmm_weights), digits = digits)
  invisible(x)
}
