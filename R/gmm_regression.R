# Second-stage regression GMM. The design is a fixed function of treatment and
# declared covariates; fitting a bridge never creates individual factor scores.

.lo_gmm_regression_expression <- function(x, variables) {
  if (is.numeric(x) && length(x) == 1L && is.finite(x)) return(invisible(NULL))
  if (is.name(x)) {
    if (!as.character(x) %in% variables)
      stop("mod may use only treatment and declared covariates; unknown variable: ",
        as.character(x), ".", call. = FALSE)
    return(invisible(NULL))
  }
  if (!is.call(x) || !is.name(x[[1L]]))
    stop("Unsupported expression in mod.", call. = FALSE)
  allowed <- c("+", "-", "*", "/", ":", "^", "(", "I", "log", "log1p",
    "exp", "sqrt", "abs", "asinh", "sin", "cos")
  if (!as.character(x[[1L]]) %in% allowed)
    stop("Unsupported function in mod: ", as.character(x[[1L]]),
      ". Use fixed arithmetic, interactions or pointwise transforms; adaptive bases, offsets and external functions are not supported.",
      call. = FALSE)
  for (z in as.list(x)[-1L]) .lo_gmm_regression_expression(z, variables)
  invisible(NULL)
}

.lo_gmm_regression_design <- function(mod, d) {
  if (is.character(mod) && length(mod) == 1L && !is.na(mod))
    mod <- tryCatch(stats::as.formula(mod), error = function(e)
      stop("mod must be a formula such as eta ~ Z + X or ~ Z + X.", call. = FALSE))
  if (!inherits(mod, "formula") || !length(mod) %in% c(2L, 3L))
    stop("mod must be a formula such as eta ~ Z + X or ~ Z + X.", call. = FALSE)
  if (length(mod) == 3L && (!is.name(mod[[2L]]) || as.character(mod[[2L]]) != "eta"))
    stop("The left side of mod must be eta, or omit it and use a one-sided formula.", call. = FALSE)
  rhs <- mod[[length(mod)]]
  variables <- c(d$treatment_name, names(d$X))
  .lo_gmm_regression_expression(rhs, variables)
  frame <- d$X
  for (nm in names(frame)) if (d$x_types[[nm]] == "categorical" && !is.factor(frame[[nm]]))
    frame[[nm]] <- factor(frame[[nm]])
  frame[[d$treatment_name]] <- d$Z
  f <- stats::as.formula(call("~", rhs), env = baseenv())
  mf <- stats::model.frame(f, frame, na.action = stats::na.pass,
    drop.unused.levels = FALSE)
  D <- stats::model.matrix(f, mf)
  if (nrow(D) != d$n || !ncol(D) || any(!is.finite(D)))
    stop("mod must produce a nonempty, finite design with one row per observation; rows are not removed.",
      call. = FALSE)
  storage.mode(D) <- "double"
  # Factor contrasts and other regressors can produce the same column label.
  # Distinct fitted coefficients must remain individually addressable.
  colnames(D) <- make.unique(colnames(D))
  list(matrix = D, formula = stats::as.formula(call("~", as.name("eta"), rhs),
    env = baseenv()), terms = stats::terms(f), contrasts = attr(D, "contrasts"),
    levels = lapply(mf[vapply(mf, is.factor, logical(1L))], levels))
}

.lo_gmm_regression_covariance <- function(x, cluster) {
  centered <- sweep(x, 2L, colMeans(x), "-")
  independent <- if (is.null(cluster)) centered else
    rowsum(centered, cluster, reorder = FALSE)
  crossprod(independent) / nrow(x)
}

# Compress linear identities among zero-derivative contrasts before checking
# their covariance. In particular every auxiliary intercept contrast is zero.
# Normalization makes the rank check invariant to regressor units.
.lo_gmm_regression_contrasts <- function(delta, control) {
  m <- ncol(delta)
  if (!m) return(list(transform = matrix(numeric(), 0L, 0L),
    scores = matrix(numeric(), nrow(delta), 0L), rank = 0L,
    singular_values = numeric(), cutoff = 0, scales = numeric()))
  scales <- sqrt(colMeans(delta^2))
  active <- which(scales > 0)
  if (!length(active)) return(list(transform = matrix(0, m, 0L),
    scores = matrix(numeric(), nrow(delta), 0L), rank = 0L,
    singular_values = numeric(), cutoff = 0, scales = scales))
  standardized <- sweep(delta[, active, drop = FALSE], 2L, scales[active], "/")
  decomposition <- svd(standardized, nu = 0L, nv = min(dim(standardized)))
  cutoff <- control$rank_tol * max(decomposition$d)
  rank <- sum(decomposition$d > cutoff)
  transform <- matrix(0, m, rank)
  if (rank) transform[active, ] <- sweep(decomposition$v[, seq_len(rank), drop = FALSE],
    1L, scales[active], "/")
  rownames(transform) <- colnames(delta)
  colnames(transform) <- paste0("contrast", seq_len(rank))
  list(transform = transform, scores = delta %*% transform, rank = rank,
    singular_values = decomposition$d, cutoff = cutoff, scales = scales)
}

.lo_gmm_regression_fit <- function(d, mod, data, bridge_basis,
    instrument_basis, calibration_basis, cv_settings, regression_settings,
    control, n_folds, fold_id, cross_validate, conf_level, seed, gmm_weight,
    small_sample, sem_spec, call) {
  design <- .lo_gmm_regression_design(mod, d)
  D <- design$matrix; n <- nrow(D); p <- ncol(D); J <- length(d$auxiliary)
  if (p > control$max_basis) stop("The second-stage design exceeds control$max_basis.")
  # Check the design after converting each column to unit RMS. Changing the
  # units of one regressor cannot change whether its coefficient is identified.
  scale <- sqrt(colMeans(D^2))
  if (any(!is.finite(scale)) || any(scale == 0))
    stop("Second-stage regression design has a zero or numerically unrepresentable column.")
  standardized <- sweep(D, 2L, scale, "/")
  .mb_solver_full_rank(standardized / sqrt(n), "Second-stage regression design",
    control$rank_tol, control$max_condition)
  Q <- crossprod(D) / n
  Q_inverse <- .mb_solver_spd(crossprod(standardized) / n, diag(p),
    "Second-stage regression Gram matrix", control$rank_tol,
    control$max_condition)$solution / outer(scale, scale)
  dimnames(Q_inverse) <- dimnames(Q)
  folds <- .nsi_folds(n, n_folds, seed, fold_id, d$cluster)
  K <- max(folds); labels <- c(names(d$Y)[1L], d$auxiliary)
  block_names <- unlist(lapply(labels, function(j) paste(j, colnames(D), sep = ":")))
  baseline <- D * d$Y[[1L]]
  H <- matrix(NA_real_, n, p * (J + 1L), dimnames = list(NULL, block_names))
  H[, seq_len(p)] <- baseline
  delta <- matrix(0, n, p * J,
    dimnames = list(NULL, block_names[-seq_len(p)]))
  contrast_reference_ss <- numeric(p * J)
  phi_predictions <- matrix(NA_real_, n, J, dimnames = list(NULL, d$auxiliary))
  q_predictions <- stats::setNames(lapply(d$auxiliary, function(j)
    matrix(NA_real_, n, p, dimnames = list(NULL, colnames(D)))), d$auxiliary)
  cv <- fits <- training <- evaluation <- metadata <- status <- vector("list", K)
  measurement_fits <- if (d$first_stage == "sem") vector("list", K) else NULL
  for (k in seq_len(K)) {
    tr <- which(folds != k); va <- which(folds == k)
    penalties <- .mbx_fixed_penalties(d, length(tr), control)
    pb <- bridge_basis; bb <- instrument_basis
    if (J && cross_validate && d$first_stage != "sem") {
      tuning <- .mbx_tune(d, tr, bridge_basis, instrument_basis, control,
        regression_settings, cv_settings, .mb_seed(seed, k * 104729),
        calibration_basis, bridge_only = TRUE)
      cv[k] <- list(tuning); penalties <- tuning$penalties
      pb <- tuning$selected_basis$bridge_basis
      bb <- tuning$selected_basis$instrument_basis
    }
    prepared <- .mbx_prepare(d, tr, pb, bb, control, calibration_basis)
    if (d$first_stage == "sem") {
      measurement <- .lo_sem_fit(sem_spec, d, tr, prepared, control)
      bridges <- measurement$bridges
      measurement_fits[[k]] <- measurement$measurement_fit
    } else bridges <- .mb_fit_prepared(prepared, penalties$bridge, control)
    representers <- stats::setNames(vector("list", J), d$auxiliary)
    evaluation[[k]] <- stats::setNames(vector("list", J), d$auxiliary)
    for (j_index in seq_along(d$auxiliary)) {
      j <- d$auxiliary[j_index]; b <- bridges[[j]]
      basis <- .mbx_predict_bridge(b, d, va)
      phi <- drop(basis$P %*% b$fit$theta)
      q <- matrix(NA_real_, length(va), p, dimnames = list(NULL, colnames(D)))
      rlist <- stats::setNames(vector("list", p), colnames(D))
      for (ell in seq_len(p)) {
        r <- .lo_gmm_representer(b$p_basis$X, b$b_basis$X, D[tr, ell], control)
        q[, ell] <- drop(basis$B %*% r$coefficients)
        # A constant target has exactly that constant minimum-norm representer.
        # Preserve this algebraic identity, avoiding amplification of roundoff.
        if (all(D[, ell] == D[1L, ell])) q[, ell] <- D[va, ell]
        rlist[[ell]] <- r
      }
      residual <- d$Y[[1L]][va] - phi
      columns <- (j_index - 1L) * p + seq_len(p)
      delta[va, columns] <- (q - D[va, , drop = FALSE]) * residual
      contrast_reference_ss[columns] <- contrast_reference_ss[columns] +
        colSums((D[va, , drop = FALSE] * residual)^2)
      H[va, p + columns] <- baseline[va, , drop = FALSE] + delta[va, columns, drop = FALSE]
      phi_predictions[va, j] <- phi; q_predictions[[j]][va, ] <- q
      representers[[j]] <- rlist
      evaluation[[k]][[j]] <- list(
        bridge_moments = drop(crossprod(basis$B, residual) / length(va)),
        balance = crossprod(basis$P, q - D[va, , drop = FALSE]) / length(va),
        representer_rms = sqrt(colMeans(q^2)))
    }
    training[[k]] <- list(bridges = lapply(bridges, function(b) b$fit$diagnostics),
      representers = representers)
    metadata[[k]] <- lapply(bridges, function(b) list(bridge = b$p_basis$info,
      instrument = b$b_basis$info))
    status[[k]] <- data.frame(fold = k, n_train = length(tr), n_valid = length(va),
      status = if (J) "ok" else "benchmark_only", reason = "")
    if (control$keep_fits) fits[[k]] <- list(train_indices = tr,
      bridges = bridges, representers = representers, penalties = penalties)
  }
  if (any(!is.finite(H))) stop("Nonfinite held-out regression GMM score.")
  # Screen numerical-zero contrasts before standardizing them. Otherwise a
  # representer equal to a regressor up to solver roundoff would be amplified.
  zero_cutoff <- control$rank_tol * sqrt(contrast_reference_ss / n)
  numerical_zero <- if (J) sqrt(colMeans(delta^2)) <= zero_cutoff else logical()
  if (any(numerical_zero)) {
    delta[, numerical_zero] <- 0
    for (j in seq_len(J)) {
      at <- (j - 1L) * p + seq_len(p)
      H[, p + at] <- baseline + delta[, at, drop = FALSE]
    }
  }
  beta0 <- drop(Q_inverse %*% colMeans(baseline))
  baseline_moments0 <- baseline - D * drop(D %*% beta0)
  compression <- .lo_gmm_regression_contrasts(delta, control)
  reduced <- compression$scores; r <- ncol(reduced)
  adjustment <- matrix(0, p, p * J)
  if (gmm_weight == "efficient" && r) {
    joint <- .lo_gmm_regression_covariance(cbind(baseline_moments0, reduced), d$cluster)
    columns <- p + seq_len(r)
    solved <- .mb_solver_spd(joint[columns, columns, drop = FALSE],
      joint[columns, seq_len(p), drop = FALSE], "Regression GMM contrast covariance",
      control$rank_tol, control$max_condition)
    adjustment <- t(solved$solution) %*% t(compression$transform)
    contrast_condition <- solved$condition
  } else {
    contrast_condition <- if (r) NA_real_ else 1
    if (gmm_weight == "identity" && J)
      for (j in seq_len(J)) adjustment[, (j - 1L) * p + seq_len(p)] <- -diag(p) / (J + 1L)
  }
  adjusted_numerator <- baseline - delta %*% t(adjustment)
  coefficients <- drop(Q_inverse %*% colMeans(adjusted_numerator))
  names(coefficients) <- colnames(D)
  adjusted_moments <- adjusted_numerator - D * drop(D %*% coefficients)
  influence <- adjusted_moments %*% Q_inverse
  influence <- sweep(influence, 2L, colMeans(influence), "-")
  colnames(influence) <- colnames(D)
  benchmark_influence <- baseline_moments0 %*% Q_inverse
  benchmark_influence <- sweep(benchmark_influence, 2L, colMeans(benchmark_influence), "-")
  G <- if (is.null(d$cluster)) NULL else length(unique(d$cluster))
  multiplier <- if (!is.null(G) && small_sample) G / (G - 1L) else 1
  vcov <- multiplier * .lo_gmm_regression_covariance(influence, d$cluster) / n
  benchmark_vcov <- multiplier * .lo_gmm_regression_covariance(benchmark_influence, d$cluster) / n
  dimnames(vcov) <- dimnames(benchmark_vcov) <- list(colnames(D), colnames(D))
  se <- sqrt(pmax(diag(vcov), 0)); df <- if (is.null(G)) Inf else G - 1L
  quantile <- if (is.finite(df)) stats::qt((1 + conf_level) / 2, df) else
    stats::qnorm((1 + conf_level) / 2)
  conf_int <- cbind(lower = coefficients - quantile * se, upper = coefficients + quantile * se)
  moments <- H - do.call(cbind, rep(list(D * drop(D %*% coefficients)), J + 1L))
  moment_covariance <- .lo_gmm_regression_covariance(moments, d$cluster)
  moment_scales <- rep(scale, J + 1L)
  standardized_covariance <- moment_covariance / outer(moment_scales, moment_scales)
  operator <- matrix(0, p, p * (J + 1L), dimnames = list(colnames(D), block_names))
  operator[, seq_len(p)] <- diag(p)
  for (j in seq_len(J)) {
    at <- (j - 1L) * p + seq_len(p)
    operator[, seq_len(p)] <- operator[, seq_len(p), drop = FALSE] + adjustment[, at, drop = FALSE]
    operator[, p + at] <- -adjustment[, at, drop = FALSE]
  }
  operator <- Q_inverse %*% operator
  names(beta0) <- colnames(D)
  out <- list(call = call, coefficients = coefficients, estimate = coefficients,
    se = se, vcov = vcov, conf_int = conf_int, conf_level = conf_level, df = df,
    n = n, n_clusters = G, cluster = d$cluster, influence = influence,
    cluster_influence = if (is.null(d$cluster)) NULL else rowsum(influence, d$cluster, reorder = FALSE),
    benchmark = list(coefficients = beta0, se = sqrt(pmax(diag(benchmark_vcov), 0)),
      vcov = benchmark_vcov, type = "benchmark_OLS"),
    model = design$formula, terms = design$terms, contrasts = design$contrasts,
    xlevels = design$levels, design_matrix = D, gram_matrix = Q,
    score_matrix = H, moment_matrix = moments, score_means = colMeans(H),
    moment_covariance = moment_covariance, gmm_operator = operator,
    jacobian = -do.call(rbind, rep(list(Q), J + 1L)),
    control_variate_coefficients = adjustment, contrast_transform = compression$transform,
    contrast_rank = compression$rank,
    covariance_rank = .mb_solver_rank(standardized_covariance, control$rank_tol)$rank,
    rank_diagnostics = list(contrast_count = ncol(delta), contrast_rank = compression$rank,
      singular_values = compression$singular_values, cutoff = compression$cutoff,
      numerical_zero_columns = names(numerical_zero)[numerical_zero],
      zero_cutoff = zero_cutoff,
      column_scales = compression$scales, contrast_covariance_condition = contrast_condition,
      rank_tol = control$rank_tol, rank_reduction = compression$rank < ncol(delta)),
    bridge_predictions = phi_predictions, representer_predictions = q_predictions,
    measurement_fits = measurement_fits, fold_id = folds,
    fold_fits = if (control$keep_fits) fits else NULL, cv = cv, basis_metadata = metadata,
    diagnostics = list(folds = do.call(rbind, status), training = training, evaluation = evaluation),
    population_assumptions_verified = FALSE,
    inference = paste(if (is.null(G)) "Normal inference for independent observations." else
      paste0("Cluster-summed influence inference with t(", df, ") reference."),
      "The target is the benchmark-scale linear projection of eta on the specified regressors.",
      "Its treatment coefficient is not generally the marginal ATE.",
      "Inference requires valid conditional bridges, identification, score consistency, stable contrast rank and bridge/representer product-bias rates."),
    settings = list(first_stage = d$first_stage, gmm_weight = gmm_weight,
      benchmark_coding = d$benchmark_coding,
      measurement_coding = d$measurement_coding,
      measurement_models = if (is.null(sem_spec)) NULL else sem_spec$model,
      estimand = "latent_linear_projection", mod = design$formula,
      assignment_source = "not_used_for_regression", covariate_names = names(d$X),
      covariate_types = d$x_types, measurement_types = d$types,
      instrument_types = d$w_types, instrument_names = lapply(d$W, names),
      bridge_mode = "conditional", calibration = d$calibration,
      bridge_basis = bridge_basis, instrument_basis = instrument_basis,
      calibration_basis = calibration_basis, n_folds = K, cross_validate = cross_validate,
      cv_control = cv_settings, seed = seed, control = control,
      variance = if (is.null(G)) "HC0" else if (small_sample) "cluster_CR1" else "cluster_CR0"))
  class(out) <- c("estlatent_gmm_regression", "estlatent_gmm")
  out
}

#' @export
coef.estlatent_gmm_regression <- function(object, ...) object$coefficients
#' @export
vcov.estlatent_gmm_regression <- function(object, ...) object$vcov
#' @export
nobs.estlatent_gmm_regression <- function(object, ...) object$n

#' @export
confint.estlatent_gmm_regression <- function(object, parm, level = object$conf_level, ...) {
  .mb_scalar(level, "level", 0, 1)
  if (level <= 0 || level >= 1) stop("level must be strictly between zero and one.")
  if (missing(parm)) parm <- seq_along(object$coefficients)
  if (is.numeric(parm)) {
    if (any(!is.finite(parm)) || any(parm < 1 | parm > length(object$coefficients)) ||
        any(parm != floor(parm)))
      stop("parm contains an invalid coefficient index.")
  } else if (!is.character(parm) || anyNA(parm) || any(!parm %in% names(object$coefficients))) {
    stop("parm must name available regression coefficients.")
  } else if (any(parm %in% names(object$coefficients)[duplicated(names(object$coefficients))])) {
    stop("This fit has duplicate coefficient names. Select coefficients by their numeric indices.")
  }
  q <- if (is.finite(object$df)) stats::qt((1 + level) / 2, object$df) else
    stats::qnorm((1 + level) / 2)
  ans <- cbind(object$coefficients[parm] - q * object$se[parm],
    object$coefficients[parm] + q * object$se[parm])
  colnames(ans) <- paste0(format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), "%")
  ans
}

#' @export
summary.estlatent_gmm_regression <- function(object, ...) {
  statistic <- ifelse(object$se > 0, object$coefficients / object$se, NA_real_)
  probability <- if (is.finite(object$df)) 2 * stats::pt(-abs(statistic), object$df) else
    2 * stats::pnorm(-abs(statistic))
  coefficients <- cbind(Estimate = object$coefficients, "Std. Error" = object$se,
    statistic, "Pr(>|stat|)" = probability)
  colnames(coefficients)[3L] <- if (is.finite(object$df)) "t value" else "z value"
  out <- list(call = object$call, model = object$model, coefficients = coefficients,
    conf_int = object$conf_int, conf_level = object$conf_level, n = object$n,
    n_folds = object$settings$n_folds, n_clusters = object$n_clusters,
    df = object$df, first_stage = object$settings$first_stage,
    gmm_weight = object$settings$gmm_weight, contrast_rank = object$contrast_rank,
    rank_diagnostics = object$rank_diagnostics, benchmark = object$benchmark,
    inference = object$inference, folds = object$diagnostics$folds)
  class(out) <- "summary.estlatent_gmm_regression"
  out
}

#' @export
print.estlatent_gmm_regression <- function(x, digits = 4L, ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' @export
print.summary.estlatent_gmm_regression <- function(x, digits = 4L, ...) {
  cat("Latent outcome regression: second-stage GMM\n")
  cat("Model:", paste(deparse(x$model), collapse = " "), "\n")
  cat("First stage:", x$first_stage, " | GMM weighting:", x$gmm_weight, "\n")
  stats::printCoefmat(x$coefficients, digits = digits)
  cat(100 * x$conf_level, "% confidence intervals:\n", sep = "")
  print(x$conf_int, digits = digits)
  cat("Observations:", x$n, " Outer folds:", x$n_folds)
  if (!is.null(x$n_clusters)) cat(" Clusters:", x$n_clusters)
  cat("\nIndependent contrast directions:", x$contrast_rank, "of",
    x$rank_diagnostics$contrast_count, "\n")
  invisible(x)
}
