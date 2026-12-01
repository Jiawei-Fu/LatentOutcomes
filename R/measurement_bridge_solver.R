# Numerical engine for the full-L2 measurement-bridge estimator.
# Only base R is required. Probability weights are supported here for exact
# population fixtures; they are not a public survey-weight interface.

.mb_solver_scalar <- function(x, label, positive = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      if (positive) x <= 0 else x < 0) {
    stop(label, " must be a finite ", if (positive) "positive" else "nonnegative",
         " scalar.", call. = FALSE)
  }
  as.numeric(x)
}

.mb_solver_matrix <- function(x, label, n = NULL) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
    stop(label, " must be a finite numeric matrix.", call. = FALSE)
  }
  if (!is.null(n) && nrow(x) != n) {
    stop(label, " has the wrong number of rows.", call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

.mb_solver_weights <- function(weights, n) {
  if (is.null(weights)) return(rep.int(1 / n, n))
  if (!is.numeric(weights) || length(weights) != n ||
      any(!is.finite(weights)) || any(weights < 0) ||
      !is.finite(sum(weights)) || sum(weights) <= 0) {
    stop("weights must be finite, nonnegative, and have positive sum, with one value per row.",
         call. = FALSE)
  }
  as.numeric(weights / sum(weights))
}

.mb_solver_tolerances <- function(rank_tol, max_condition) {
  .mb_solver_scalar(rank_tol, "rank_tol", positive = TRUE)
  if (rank_tol >= 1) stop("rank_tol must be less than one.", call. = FALSE)
  .mb_solver_scalar(max_condition, "max_condition", positive = TRUE)
  if (max_condition < 1) stop("max_condition must be at least one.", call. = FALSE)
  invisible(NULL)
}

.mb_solver_rank <- function(x, rank_tol) {
  d <- if (length(x)) svd(x, nu = 0L, nv = 0L)$d else numeric()
  cutoff <- if (length(d)) rank_tol * max(d) else 0
  rank <- sum(d > cutoff)
  condition <- if (!length(d)) 1 else if (rank < min(dim(x))) Inf else max(d) / min(d)
  list(rank = rank, singular_values = d, cutoff = cutoff, condition = condition)
}

.mb_solver_full_rank <- function(x, label, rank_tol, max_condition) {
  info <- .mb_solver_rank(x, rank_tol)
  if (info$rank != ncol(x)) {
    stop(label, " is rank deficient (rank ", info$rank, " of ", ncol(x),
         "). A penalty cannot establish bridge identification or restore missing basis directions.",
         call. = FALSE)
  }
  if (info$condition > max_condition) {
    stop(label, " is ill-conditioned (condition ", format(info$condition, digits = 5),
         "; limit ", format(max_condition), ").", call. = FALSE)
  }
  info
}

# All systems here are positive-definite Gram/normal systems. Their numerical
# rank threshold squares rank_tol because their eigenvalues are squared design
# singular values; max_condition separately limits the actual solved system.
.mb_solver_spd <- function(A, rhs, label, rank_tol, max_condition) {
  A <- (A + t(A)) / 2
  vals <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  largest <- max(vals)
  cutoff <- rank_tol^2 * max(largest, 0)
  rank <- sum(vals > cutoff)
  condition <- if (min(vals) <= 0) Inf else largest / min(vals)
  if (rank < ncol(A) || !is.finite(condition) || condition > max_condition) {
    stop(label, " is singular or ill-conditioned (rank ", rank, " of ", ncol(A),
         "; condition ", format(condition, digits = 5), "; limit ",
         format(max_condition), "). Specify an explicit penalty or a stable basis; no automatic ridge was added.",
         call. = FALSE)
  }
  R <- tryCatch(chol(A), error = function(e) NULL)
  if (is.null(R)) stop(label, " failed its Cholesky factorization.", call. = FALSE)
  solution <- backsolve(R, forwardsolve(t(R), rhs))
  if (any(!is.finite(solution))) stop(label, " produced nonfinite coefficients.", call. = FALSE)
  remainder <- A %*% solution - rhs
  abs_residual <- max(abs(remainder))
  scale <- max(abs(rhs)) + max(rowSums(abs(A))) * max(abs(solution))
  relative_residual <- abs_residual / max(scale, .Machine$double.xmin)
  if (relative_residual > max(100 * .Machine$double.eps, 10 * rank_tol)) {
    stop(label, " failed the checked normal-equation residual.", call. = FALSE)
  }
  list(solution = solution, rank = rank, eigenvalues = vals,
       condition = condition, normal_residual = abs_residual,
       relative_normal_residual = relative_residual)
}

# A complete right null space is essential when M is wide. Requesting nv=p
# explicitly retains the p-min(n,p) directions absent from a thin SVD.
.mb_null_space <- function(M, rank_tol = 1e-10) {
  M <- .mb_solver_matrix(M, "M")
  .mb_solver_scalar(rank_tol, "rank_tol", positive = TRUE)
  if (rank_tol >= 1) stop("rank_tol must be less than one.", call. = FALSE)
  p <- ncol(M)
  if (p == 0L) {
    return(list(basis = matrix(numeric(), 0L, 0L), rank = 0L,
                singular_values = numeric(), cutoff = 0))
  }
  if (nrow(M) == 0L || all(M == 0)) {
    return(list(basis = diag(p), rank = 0L,
                singular_values = rep(0, min(dim(M))), cutoff = 0))
  }
  dec <- svd(M, nu = 0L, nv = p)
  cutoff <- rank_tol * max(dec$d)
  rank <- sum(dec$d > cutoff)
  N <- if (rank == p) matrix(numeric(), p, 0L) else dec$v[, seq.int(rank + 1L, p), drop = FALSE]
  list(basis = N, rank = rank, singular_values = dec$d, cutoff = cutoff)
}

# Conditional-moment bridge fitting, not a regression of y on P. C = B'WP and
# Q = (B'WB + critic_penalty I)^-1; all inverses are applied by factorization.
.mb_bridge_fit <- function(y, P, B, penalty = 0, critic_penalty = 0,
                           weights = NULL, rank_tol = 1e-10,
                           max_condition = 1e12) {
  if (!is.numeric(y) || !length(y) || any(!is.finite(y))) {
    stop("y must be a nonempty finite numeric vector.", call. = FALSE)
  }
  y <- as.numeric(y)
  n <- length(y)
  P <- .mb_solver_matrix(P, "P", n)
  B <- .mb_solver_matrix(B, "B", n)
  if (!ncol(P) || !ncol(B)) stop("P and B must each have at least one column.", call. = FALSE)
  penalty <- .mb_solver_scalar(penalty, "penalty")
  critic_penalty <- .mb_solver_scalar(critic_penalty, "critic_penalty")
  .mb_solver_tolerances(rank_tol, max_condition)
  w <- .mb_solver_weights(weights, n)
  sw <- sqrt(w)
  p_info <- .mb_solver_full_rank(P * sw, "Weighted bridge design P", rank_tol, max_condition)
  b_info <- .mb_solver_full_rank(B * sw, "Weighted instrument design B", rank_tol, max_condition)
  C <- crossprod(B, P * w)
  c_info <- .mb_solver_full_rank(C, "Bridge moment matrix C", rank_tol, max_condition)
  g <- crossprod(B, y * w)
  Gb <- crossprod(B, B * w)
  Rp <- crossprod(P, P * w)
  critic <- .mb_solver_spd(Gb + diag(critic_penalty, ncol(B)), cbind(C, g),
                          "Critic Gram system", rank_tol, max_condition)
  QC <- critic$solution[, seq_len(ncol(P)), drop = FALSE]
  Qg <- critic$solution[, ncol(P) + 1L, drop = FALSE]
  A <- crossprod(C, QC) + penalty * Rp
  rhs <- crossprod(C, Qg)
  fit <- .mb_solver_spd(A, rhs, "Bridge normal system", rank_tol, max_condition)
  theta <- as.numeric(fit$solution)
  names(theta) <- colnames(P)
  fitted <- as.numeric(P %*% theta)
  residual <- y - fitted
  moments <- as.numeric(crossprod(B, residual * w))
  names(moments) <- colnames(B)
  list(theta = theta, fitted = fitted, residual = residual, M = t(C), Gb = Gb,
       diagnostics = list(
         n = n, bridge_dimension = ncol(P), instrument_dimension = ncol(B),
         bridge_rank = p_info$rank, instrument_rank = b_info$rank,
         moment_rank = c_info$rank,
         bridge_singular_values = p_info$singular_values,
         instrument_singular_values = b_info$singular_values,
         moment_singular_values = c_info$singular_values,
         bridge_condition = p_info$condition, instrument_condition = b_info$condition,
         moment_condition = c_info$condition, critic_condition = critic$condition,
         normal_rank = fit$rank, normal_eigenvalues = fit$eigenvalues,
         normal_condition = fit$condition, normal_residual = fit$normal_residual,
         relative_normal_residual = fit$relative_normal_residual,
         residual_moments = moments, residual_moment_max = max(abs(moments)),
         residual_second_moment = sum(w * residual^2), penalty = penalty,
         critic_penalty = critic_penalty, rank_tol = rank_tol,
         max_condition = max_condition, rank_reduction = FALSE))
}

# Joint constrained variance minimization. Columns of the reduced design are
# (residual_j * B_j) N_j. Its Gram matrix keeps every cross-bridge block, whereas
# the penalty is block diagonal and measures squared fitted weight functions.
.mb_joint_fit <- function(residuals, instrument_matrices, constraints, psi_b,
                          lambda = 0, weights = NULL, rank_tol = 1e-10,
                          max_condition = 1e12) {
  if (!is.numeric(psi_b) || !length(psi_b) || any(!is.finite(psi_b))) {
    stop("psi_b must be a nonempty finite numeric vector.", call. = FALSE)
  }
  psi_b <- as.numeric(psi_b)
  n <- length(psi_b)
  if (!is.list(instrument_matrices) || !is.list(constraints)) {
    stop("instrument_matrices and constraints must be lists.", call. = FALSE)
  }
  J <- length(instrument_matrices)
  if (is.matrix(residuals)) residuals <- lapply(seq_len(ncol(residuals)), function(j) residuals[, j])
  if (!is.list(residuals) || length(residuals) != J || length(constraints) != J) {
    stop("residuals, instrument_matrices, and constraints must contain the same number of bridges.",
         call. = FALSE)
  }
  lambda <- .mb_solver_scalar(lambda, "lambda")
  .mb_solver_tolerances(rank_tol, max_condition)
  w <- .mb_solver_weights(weights, n)
  bridge_names <- names(instrument_matrices)
  if (is.null(bridge_names)) bridge_names <- if (J) paste0("bridge", seq_len(J)) else character()
  if (anyNA(bridge_names) || any(!nzchar(bridge_names)) || anyDuplicated(bridge_names)) {
    stop("Bridge names must be nonempty and unique.", call. = FALSE)
  }
  # Named inputs are matched explicitly, preventing silent bridge-order mistakes.
  for (what in c("residuals", "constraints")) {
    values <- get(what)
    if (!is.null(names(values))) {
      if (!setequal(names(values), bridge_names) || anyDuplicated(names(values))) {
        stop("Named ", what, " must match instrument_matrices names.", call. = FALSE)
      }
      values <- values[bridge_names]
      if (what == "residuals") residuals <- values else constraints <- values
    }
  }
  Bs <- Ns <- Ms <- reduced <- vector("list", J)
  null_info <- vector("list", J)
  beta <- setNames(vector("list", J), bridge_names)
  dims <- integer(J)
  weight_values <- matrix(0, n, J, dimnames = list(NULL, bridge_names))
  for (j in seq_len(J)) {
    Bs[[j]] <- .mb_solver_matrix(instrument_matrices[[j]], paste0("B for ", bridge_names[j]), n)
    Ms[[j]] <- .mb_solver_matrix(constraints[[j]], paste0("M for ", bridge_names[j]))
    if (ncol(Ms[[j]]) != ncol(Bs[[j]])) stop("Constraint and instrument dimensions differ for ", bridge_names[j], ".", call. = FALSE)
    r <- residuals[[j]]
    if (!is.numeric(r) || length(r) != n || any(!is.finite(r))) stop("Invalid residuals for ", bridge_names[j], ".", call. = FALSE)
    .mb_solver_full_rank(Bs[[j]] * sqrt(w), paste0("Weighted instrument design for ", bridge_names[j]), rank_tol, max_condition)
    null_info[[j]] <- .mb_null_space(Ms[[j]], rank_tol)
    Ns[[j]] <- null_info[[j]]$basis
    dims[j] <- ncol(Ns[[j]])
    reduced[[j]] <- (Bs[[j]] %*% Ns[[j]]) * r
    beta[[j]] <- setNames(rep(0, ncol(Bs[[j]])), colnames(Bs[[j]]))
  }
  names(dims) <- names(null_info) <- bridge_names
  rdim <- sum(dims)
  normal <- list(rank = 0L, eigenvalues = numeric(), condition = 1,
                 normal_residual = 0, relative_normal_residual = 0)
  correction <- rep(0, n)
  if (rdim > 0L) {
    X <- do.call(cbind, reduced)
    A <- crossprod(X, X * w)
    G <- matrix(0, rdim, rdim)
    offsets <- c(0L, cumsum(dims))
    for (j in seq_len(J)) {
      if (!dims[j]) next
      idx <- seq.int(offsets[j] + 1L, offsets[j + 1L])
      BN <- Bs[[j]] %*% Ns[[j]]
      G[idx, idx] <- crossprod(BN, BN * w)
    }
    rhs <- -crossprod(X, psi_b * w)
    normal <- .mb_solver_spd(A + lambda * G, rhs, "Joint correction normal system",
                             rank_tol, max_condition)
    zeta <- as.numeric(normal$solution)
    for (j in seq_len(J)) {
      if (!dims[j]) next
      idx <- seq.int(offsets[j] + 1L, offsets[j + 1L])
      beta[[j]][] <- as.numeric(Ns[[j]] %*% zeta[idx])
      weight_values[, j] <- as.numeric(Bs[[j]] %*% beta[[j]])
      correction <- correction + residuals[[j]] * weight_values[, j]
    }
  }
  balance <- lapply(seq_len(J), function(j) as.numeric(Ms[[j]] %*% beta[[j]]))
  names(balance) <- bridge_names
  balance_max <- vapply(balance, function(x) if (length(x)) max(abs(x)) else 0, numeric(1))
  balance_relative <- vapply(seq_len(J), function(j) {
    scale <- if (length(Ms[[j]])) max(rowSums(abs(Ms[[j]]))) * max(abs(beta[[j]]), 0) else 0
    balance_max[j] / max(scale, .Machine$double.xmin)
  }, numeric(1))
  names(balance_relative) <- bridge_names
  if (any(balance_relative > max(100 * .Machine$double.eps, 10 * rank_tol))) {
    stop("Joint correction failed its checked null-constraint residual.", call. = FALSE)
  }
  penalty_norm <- sum(w * rowSums(weight_values^2))
  completed_second_moment <- sum(w * (psi_b + correction)^2)
  list(beta = beta, correction = correction, weight_values = weight_values,
       diagnostics = list(
         n = n, null_dimensions = dims, null_dimension = rdim,
         constraint_ranks = vapply(null_info, `[[`, numeric(1), "rank"),
         constraint_singular_values = lapply(null_info, `[[`, "singular_values"),
         constraint_residuals = balance, constraint_residual_max = balance_max,
         relative_constraint_residual = balance_relative,
         normal_rank = normal$rank, normal_eigenvalues = normal$eigenvalues,
         normal_condition = normal$condition, normal_residual = normal$normal_residual,
         relative_normal_residual = normal$relative_normal_residual,
         benchmark_second_moment = sum(w * psi_b^2),
         completed_second_moment = completed_second_moment,
         weight_penalty_norm = penalty_norm,
         penalized_objective = completed_second_moment + lambda * penalty_norm,
         correction_mean = sum(w * correction),
         correction_second_moment = sum(w * correction^2),
         weight_rms = sqrt(colSums(weight_values^2 * w)),
         weight_max_abs = if (J) apply(abs(weight_values), 2L, max) else numeric(),
         lambda = lambda, rank_tol = rank_tol, max_condition = max_condition,
         rank_reduction = FALSE))
}
