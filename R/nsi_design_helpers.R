# Design extensions: explicit cluster IDs and nested, training-only propensity fits.
.nsi_cluster <- function(cluster, data, n) {
  if (is.null(cluster)) return(NULL)
  if (is.character(cluster) && length(cluster) == 1L && !is.null(data)) {
    if (is.na(cluster) || !cluster %in% names(data)) stop("Unknown cluster column.")
    cluster <- data[[cluster]]
  }
  if (!is.atomic(cluster) || !is.null(dim(cluster)) || length(cluster) != n ||
      anyNA(cluster) || (is.numeric(cluster) && any(!is.finite(cluster))))
    stop("cluster must give one finite, nonmissing ID per observation.")
  cluster <- as.character(cluster)
  if (any(!nzchar(cluster)) || length(unique(cluster)) < 2L)
    stop("At least two nonempty cluster IDs are required.")
  cluster
}

.nsi_folds <- function(n, n_folds, seed = NULL, fold_id = NULL, cluster = NULL) {
  if (is.null(cluster)) return(.mb_folds(n, n_folds, seed, fold_id))
  if (length(cluster) != n || anyNA(cluster)) stop("Invalid cluster-fold alignment.")
  ids <- match(as.character(cluster), unique(as.character(cluster)))
  if (!is.null(fold_id)) {
    folds <- .mb_folds(n, n_folds, seed, fold_id)
    split_count <- vapply(split(folds, ids), function(x) length(unique(x)), integer(1))
    if (any(split_count != 1L)) stop("A cluster is split across supplied folds.")
    return(folds)
  }
  G <- max(ids)
  .mb_scalar(n_folds, "n_folds", 2, G, integer = TRUE)
  .mb_folds(G, n_folds, seed)[ids]
}

#' Controls for estimated assignment probabilities
#'
#' Specify training-only ridge logistic regression and its nested validation.
#' The intercept is unpenalized; predictions are never clipped.
#' @param n_folds Number of inner folds for propensity tuning.
#' @param basis_grid Named list of covariate basis specifications. The default
#'   is a linear tensor basis, including full cells for categorical covariates.
#'   It uses the same syntax as [measurement_bridge_regression_control()].
#' @param penalty_grid Positive ridge multipliers considered in input order.
#' @param penalty_power Multipliers are divided by training size to this power.
#' @param maxit Maximum Newton iterations.
#' @param tolerance Maximum absolute gradient for convergence.
#' @return A validated list for the `propensity_control` argument of
#'   [estlatent_nsi()] or [estlatent_gmm()].
#' @export
nsi_propensity_control <- function(n_folds = 3L,
    basis_grid = list(linear = list(type = "poly", degree = 1L)),
    penalty_grid = c(.01, .1, 1, 10), penalty_power = .5,
    maxit = 100L, tolerance = 1e-8) {
  checked <- measurement_bridge_regression_control(n_folds = n_folds,
    basis_grid = basis_grid, penalty_grid = penalty_grid, penalty_power = penalty_power)
  if (any(checked$penalty_grid <= 0)) stop("Propensity penalties must be strictly positive.")
  .mb_scalar(maxit, "maxit", 1, integer = TRUE)
  .mb_scalar(tolerance, "tolerance", .Machine$double.eps, 1)
  checked$learner <- NULL
  checked$maxit <- as.integer(maxit); checked$tolerance <- tolerance
  checked
}

.nsi_logistic_fit <- function(X, z, types, spec, multiplier, settings, control) {
  if (length(unique(z)) != 2L) stop("Propensity training requires both treatment arms.")
  basis <- .mbx_regression_basis_fit(X, types, spec, control)
  B <- basis$X; center <- colMeans(B); centered <- sweep(B, 2L, center)
  s <- svd(centered, nu = 0L, nv = min(dim(centered)))
  keep <- if (length(s$d) && max(s$d) > 0) which(s$d > control$rank_tol * max(s$d)) else integer()
  rotation <- s$v[, keep, drop = FALSE]
  A <- cbind(1, centered %*% rotation)
  penalty <- multiplier / nrow(X)^settings$penalty_power
  ridge <- diag(penalty, ncol(A)); ridge[1L, 1L] <- 0
  coefficient <- c(stats::qlogis(mean(z)), rep(0, length(keep)))
  objective <- function(b) {
    eta <- drop(A %*% b)
    mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - z * eta) +
      sum(b * drop(ridge %*% b)) / 2
  }
  value <- objective(coefficient); converged <- FALSE; gradient_max <- Inf
  for (iteration in seq_len(settings$maxit)) {
    e <- stats::plogis(drop(A %*% coefficient))
    gradient <- drop(crossprod(A, e - z)) / nrow(X) + drop(ridge %*% coefficient)
    gradient_max <- max(abs(gradient))
    if (gradient_max < settings$tolerance) { converged <- TRUE; break }
    hessian <- crossprod(A, A * (e * (1 - e))) / nrow(X) + ridge
    R <- chol((hessian + t(hessian)) / 2)
    step <- drop(backsolve(R, forwardsolve(t(R), gradient)))
    fraction <- 1
    repeat {
      proposed <- coefficient - fraction * step; next_value <- objective(proposed)
      if (is.finite(next_value) && next_value <= value + 1e-13) break
      fraction <- fraction / 2
      if (fraction < 2^-25) stop("Propensity line search failed.")
    }
    coefficient <- proposed; value <- next_value
  }
  e <- stats::plogis(drop(A %*% coefficient))
  gradient_max <- max(abs(drop(crossprod(A, e - z)) / nrow(X) + drop(ridge %*% coefficient)))
  converged <- gradient_max < settings$tolerance
  if (!converged || any(!is.finite(coefficient))) stop("Propensity logistic regression did not converge.")
  list(basis = basis, center = center, rotation = rotation, coefficient = coefficient,
    penalty = penalty, training_n = nrow(X), converged = converged,
    iterations = iteration, gradient_max = gradient_max, variables = names(X))
}

.nsi_propensity_predict <- function(fit, X, linear = FALSE) {
  if (!identical(names(X), fit$variables)) stop("Propensity covariate columns do not match training.")
  B <- .mbx_regression_basis_predict(fit$basis, X)
  eta <- drop(cbind(1, sweep(B, 2L, fit$center) %*% fit$rotation) %*% fit$coefficient)
  if (linear) return(eta)
  e <- stats::plogis(eta)
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1))
    stop("Estimated propensity reaches zero or one; overlap is required and probabilities are not clipped.")
  e
}

.nsi_propensity_fit <- function(d, rows, control, seed) {
  settings <- d$propensity_settings
  grid <- expand.grid(basis = seq_along(settings$basis_grid),
    penalty = seq_along(settings$penalty_grid), KEEP.OUT.ATTRS = FALSE)
  grid$basis_name <- names(settings$basis_grid)[grid$basis]
  grid$multiplier <- settings$penalty_grid[grid$penalty]
  records <- summary <- folds <- NULL
  if (d$regression_tune && nrow(grid) > 1L) {
    folds <- .nsi_folds(length(rows), settings$n_folds, seed, cluster = d$cluster[rows])
    records <- vector("list", max(folds) * nrow(grid)); at <- 0L
    for (k in seq_len(max(folds))) {
      tr <- rows[folds != k]; va <- rows[folds == k]
      for (candidate in seq_len(nrow(grid))) {
        g <- grid[candidate, ]
        result <- tryCatch({
          model <- .nsi_logistic_fit(d$X[tr, , drop = FALSE], d$Z[tr], d$x_types,
            settings$basis_grid[[g$basis]], g$multiplier, settings, control)
          eta <- .nsi_propensity_predict(model, d$X[va, , drop = FALSE], linear = TRUE)
          loss <- mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - d$Z[va] * eta)
          if (!is.finite(loss)) stop("Nonfinite propensity validation loss.")
          loss
        }, error = identity)
        failed <- inherits(result, "error"); at <- at + 1L
        records[[at]] <- data.frame(candidate = candidate, fold = k,
          n_train = length(tr), n_valid = length(va),
          loss = if (failed) Inf else result, status = if (failed) "failed" else "ok",
          error = if (failed) conditionMessage(result) else "")
      }
    }
    records <- do.call(rbind, records)
    summary <- do.call(rbind, lapply(seq_len(nrow(grid)), function(candidate) {
      tab <- records[records$candidate == candidate, ]
      ok <- all(tab$status == "ok") && all(is.finite(tab$loss))
      data.frame(candidate = candidate, valid = ok,
        loss = if (ok) stats::weighted.mean(tab$loss, tab$n_valid) else Inf)
    }))
    if (!any(summary$valid)) stop("No propensity candidate succeeded in all inner folds.")
    selected <- which.min(summary$loss)
  } else selected <- 1L
  g <- grid[selected, ]
  fit <- .nsi_logistic_fit(d$X[rows, , drop = FALSE], d$Z[rows], d$x_types,
    settings$basis_grid[[g$basis]], g$multiplier, settings, control)
  fit$training_indices <- rows
  fit$selected <- g; fit$cv <- list(records = records, summary = summary,
    folds = if (is.null(folds)) NULL else data.frame(row = rows, fold = folds),
    candidates = grid)
  fit
}

.nsi_regression_fit <- function(d, rows, settings, control, seed) {
  fit <- .mbx_regression_fit(d$X, d$Y[[1L]], d$Z, rows, d$x_types,
    settings, control, seed, tune = d$regression_tune, cluster = d$cluster)
  if (!is.null(d$propensity_settings))
    fit$propensity <- .nsi_propensity_fit(d, rows, control, .mb_seed(seed, 32452843L))
  fit
}

.nsi_probabilities <- function(regression, d, rows) {
  if (is.null(regression$propensity)) d$e[rows] else
    .nsi_propensity_predict(regression$propensity, d$X[rows, , drop = FALSE])
}

.nsi_moment_loss <- function(B, residual, chol, loss, cluster = NULL) {
  if (is.null(cluster) || loss != "u_statistic")
    return(.mb_cv_moment_loss(B, residual, chol, loss))
  if (length(cluster) != nrow(B)) stop("Validation cluster IDs do not align.")
  transformed <- t(forwardsolve(t(chol), t(B))) * residual
  totals <- rowsum(transformed, as.character(cluster), reorder = FALSE)
  sizes <- as.numeric(table(cluster)); n <- nrow(B)
  denominator <- n^2 - sum(sizes^2)
  if (denominator <= 0) stop("Cross-cluster validation requires at least two clusters.")
  diagonal <- sum(totals^2); moment <- sum((colSums(transformed) / n)^2)
  value <- (sum(colSums(transformed)^2) - diagonal) / denominator
  if (!is.finite(value)) stop("Nonfinite cross-cluster validation loss.")
  list(value = value, moment_loss = moment, diagonal_sum = diagonal,
    n_valid = n, n_clusters = length(sizes), loss_type = "cross_cluster_u_statistic")
}

.nsi_inference <- function(fit, cluster = NULL, small_sample = TRUE, estimated = FALSE) {
  fit$df <- Inf
  if (!is.null(cluster)) {
    G <- length(unique(cluster)); n <- fit$n
    adjustment <- if (small_sample) G / (G - 1) else 1
    summed <- drop(rowsum(matrix(fit$influence, ncol = 1L), cluster, reorder = FALSE))
    variance <- adjustment * sum(summed^2) / n^2
    bscore <- fit$benchmark_contributions - mean(fit$benchmark_contributions)
    bsum <- drop(rowsum(matrix(bscore, ncol = 1L), cluster, reorder = FALSE))
    bvariance <- adjustment * sum(bsum^2) / n^2
    fit$vcov[,] <- variance; fit$se <- sqrt(variance)
    fit$asymptotic_variance <- n * variance
    fit$benchmark$se <- sqrt(bvariance)
    fit$benchmark$asymptotic_variance <- n * bvariance
    fit$variance_ratio <- if (bvariance > 0) variance / bvariance else NA_real_
    fit$df <- G - 1L; fit$n_clusters <- G; fit$cluster <- cluster
    fit$cluster_influence <- summed
    fit$settings$variance <- if (small_sample) "cluster_CR1" else "cluster_CR0"
    q <- stats::qt((1 + fit$conf_level) / 2, df = fit$df)
    fit$conf_int <- c(lower = fit$estimate - q * fit$se, upper = fit$estimate + q * fit$se)
  }
  fit$settings$estimated_propensity <- estimated
  fit$inference <- paste(if (is.null(cluster)) "Normal inference for independent observations." else
      paste0("Cluster-summed influence inference with t(", fit$df, ") reference; independent clusters are required."),
    if (estimated) "Estimated assignment probabilities additionally require overlap and propensity/outcome nuisance product rates." else
      "Known assignment probabilities are used.",
    "Valid bridges, identification, bridge-bias rates and whole-score consistency remain assumptions.",
    if (!is.null(cluster)) "Correction weights minimize the row-level objective; cluster efficiency is not claimed." else "")
  class(fit) <- unique(c("nsi", class(fit)))
  fit
}
