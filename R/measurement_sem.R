# Optional continuous single-factor measurement models for GMM. These helpers
# use fitted loadings/intercepts to construct affine bridges, never factor scores.

#' SEM measurement models for the GMM first stage
#'
#' Specify how continuous indicators measure one latent outcome, then convert
#' the fitted measurement model to benchmark-scale bridges for second-stage GMM.
#'
#' @section SEM measurement models:
#' Supply one lavaan syntax string to `measurement_models`, for example
#' `"eta =~ 1*Y1 + Y2 + Y3"`. This selects `first_stage = "sem"` when that
#' argument is omitted and requires the optional **lavaan** package. The model
#' must be an identified continuous single-factor measurement model containing
#' exactly the selected outcomes, with the benchmark loading fixed to one.
#' Only common calibration is supported. Multiple factors, structural
#' regressions, ordinal thresholds and nonlinear constraints are not supported.
#'
#' Numeric loading constraints such as `1.4*Y2`, shared labels such as
#' `equal*Y2 + equal*Y3`, and simple equalities between parameter labels or
#' numeric constants are supported. Admissible residual covariances, such as
#' `Y2 ~~ Y3`, are allowed only with compatible conditioning sets. For example,
#' with four measurements that covariance permits `Y2` and `Y3` bridges using
#' treatment and `Y4` as instruments, but rejects `Y3` as an instrument for the
#' `Y2` bridge. A declared free or nonzero covariance between a measurement
#' instrument's error and either the benchmark error or the bridge auxiliary's
#' error is rejected conservatively. Covariance zeros alone do not establish
#' the conditional-mean restrictions needed by a bridge: those restrictions
#' remain substantive assumptions given the supplied treatment, covariates and
#' instruments.
#'
#' Each outer training sample fits the measurement model by ML. For fitted
#' intercepts `nu` and loadings `lambda`, the bridge for auxiliary `Yj` is
#' `nu[1] + (Yj - nu[j]) / lambda[j]`. These are affine bridges on the benchmark
#' scale, not factor scores. The second-stage representer balances the constant
#' and linear measurement directions, so the GMM score remains orthogonal to
#' first-stage loading/intercept estimation errors under the bridge and
#' regularity assumptions. The reported standard error is computed from those
#' orthogonal held-out scores, not by treating estimated bridges as known.
#'
#' Nonconvergence, inadmissible covariance matrices, zero loadings, and
#' deficient constrained information or representer systems are errors. The
#' result's `measurement_fits` contains training indices, fitted loadings and
#' intercepts, variance matrices, assumptions, and numerical diagnostics by
#' outer fold. For the paper's benchmark-normalized eta, `benchmark_intercepts`
#' equals `nu_j - lambda_j * nu_1`, and `benchmark_latent_mean` adds `nu_1`
#' to the internal CFA factor mean. Thus the benchmark intercept is zero on
#' the reported latent scale even though lavaan internally centers its factor.
#' Full lavaan objects are retained only when
#' `control = list(keep_fits = TRUE)`.
#' @name gmm_measurement_models
#' @aliases measurement_models
#' @rdname gmm_measurement_models
NULL

.lo_sem_require <- function() {
  if (!requireNamespace("lavaan", quietly = TRUE))
    stop("SEM measurement models require the optional 'lavaan' package; install it with install.packages('lavaan').",
      call. = FALSE)
  invisible(NULL)
}

# Return the tangent basis of the model's free parameters under simple equality
# constraints. Checking the unconstrained gradient would incorrectly reject
# ordinary equal-loading models, whose individual derivatives need not vanish.
.lo_sem_tangent <- function(table) {
  p <- max(c(0L, table$free))
  if (!p) return(matrix(numeric(), 0L, 0L))
  rows <- list()
  add <- function(left, right = integer()) {
    h <- numeric(p)
    if (length(left)) h[left[1L]] <- h[left[1L]] + 1
    if (length(right)) h[right[1L]] <- h[right[1L]] - 1
    if (any(h != 0)) rows[[length(rows) + 1L]] <<- h
  }
  labels <- unique(table$label[nzchar(table$label) & table$free > 0L])
  for (label in labels) {
    ids <- unique(table$free[table$label == label & table$free > 0L])
    if (length(ids) > 1L) for (id in ids[-1L]) add(id, ids[1L])
  }
  index <- function(token) unique(table$free[
    (table$plabel == token | (nzchar(table$label) & table$label == token)) &
      table$free > 0L])
  for (i in which(table$op == "==")) add(index(table$lhs[i]), index(table$rhs[i]))
  if (!length(rows)) return(diag(p))
  .mb_null_space(do.call(rbind, rows), rank_tol = 1e-12)$basis
}

# lavaan stores an equality-constrained parameter as free even when the
# equalities fix its value. Resolve literal constants, labels and parameter
# aliases before checking the benchmark scale and allowed residual covariances.
.lo_sem_fixed_values <- function(table) {
  eq <- table$op == "=="
  labeled <- !eq & nzchar(table$label)
  left <- c(table$lhs[eq], table$label[labeled])
  right <- c(table$rhs[eq], table$plabel[labeled])
  tokens <- unique(c(table$plabel[!eq], left, right))
  values <- stats::setNames(suppressWarnings(as.numeric(tokens)), tokens)
  specified <- !eq & table$free == 0L & is.finite(table$ustart)
  values[table$plabel[specified]] <- table$ustart[specified]
  repeat {
    changed <- FALSE
    for (i in seq_along(left)) {
      a <- values[[left[i]]]; b <- values[[right[i]]]
      if (is.na(a) && is.finite(b)) {
        values[[left[i]]] <- b
        changed <- TRUE
      } else if (is.na(b) && is.finite(a)) {
        values[[right[i]]] <- a
        changed <- TRUE
      } else if (is.finite(a) && is.finite(b) && a != b) {
        stop("Incompatible fixed values in SEM equality constraints.", call. = FALSE)
      }
    }
    if (!changed) break
  }
  values
}

.lo_sem_spec <- function(model, d) {
  .lo_sem_require()
  if (!is.character(model) || !length(model) || anyNA(model) ||
      !any(nzchar(trimws(model))))
    stop("A SEM measurement model must be nonempty lavaan syntax.", call. = FALSE)
  model <- paste(model, collapse = "\n")
  if (!length(d$auxiliary))
    stop("SEM measurement models require at least one auxiliary outcome.", call. = FALSE)
  if (any(d$types != "continuous") ||
      any(!vapply(d$Y, is.numeric, logical(1))))
    stop("SEM measurement models require numeric outcomes declared continuous; ordinal and categorical SEM models are not supported.",
      call. = FALSE)
  if (!is.null(d$calibration) && d$calibration != "common")
    stop("SEM measurement models require calibration = 'common'.", call. = FALSE)
  table <- tryCatch(lavaan::lavaanify(model, meanstructure = TRUE,
    int.ov.free = TRUE, int.lv.free = FALSE, auto = TRUE, model.type = "cfa",
    auto.fix.first = TRUE, auto.fix.single = FALSE, auto.var = TRUE,
    auto.cov.lv.x = FALSE, auto.cov.y = FALSE, std.lv = FALSE),
    error = function(e) stop("Invalid SEM measurement model: ", conditionMessage(e), call. = FALSE))
  allowed <- c("=~", "~~", "~1", "==")
  if (any(!table$op %in% allowed))
    stop("SEM measurement models support factor loadings, intercepts, residual covariances and simple equality constraints only; structural regressions, ordinal thresholds and nonlinear constraints are not supported.",
      call. = FALSE)
  factors <- unique(table$lhs[table$op == "=~"])
  if (length(factors) != 1L)
    stop("SEM measurement models currently require exactly one latent factor.", call. = FALSE)
  factor <- factors[1L]; outcomes <- names(d$Y); benchmark <- outcomes[1L]
  if (factor %in% outcomes)
    stop("The SEM factor name must differ from observed outcome names.", call. = FALSE)
  load <- table[table$op == "=~", , drop = FALSE]
  if (anyDuplicated(load$rhs) || !setequal(load$rhs, outcomes))
    stop("The SEM factor must load on every selected outcome exactly once, with no other indicators.", call. = FALSE)
  variables <- unique(c(table$lhs[table$op != "=="],
    table$rhs[table$op %in% c("=~", "~~")]))
  if (length(setdiff(variables, c(outcomes, factor))))
    stop("SEM measurement syntax may contain only the selected outcomes and its latent factor; treatment and covariates belong in the GMM arguments.", call. = FALSE)
  covariance <- table[table$op == "~~", , drop = FALSE]
  cross_latent <- (covariance$lhs == factor) != (covariance$rhs == factor)
  if (any(cross_latent))
    stop("SEM factor-residual covariances are not supported.", call. = FALSE)
  # Keep explicit constraints linear and auditable; fixed values can also be
  # supplied directly using lavaan's numeric pre-multiplication syntax.
  tokens <- unique(c(table$plabel[nzchar(table$plabel)], table$label[nzchar(table$label)]))
  valid_token <- function(x) x %in% tokens ||
    (grepl("^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$", x) &&
       is.finite(as.numeric(x)))
  for (i in which(table$op == "==")) {
    if (!valid_token(table$lhs[i]) || !valid_token(table$rhs[i]))
      stop("SEM equality constraints must equate parameter labels or finite numeric constants; nonlinear expressions are not supported.",
        call. = FALSE)
  }
  fixed <- .lo_sem_fixed_values(table)
  load_values <- unname(fixed[load$plabel])
  anchor <- load_values[load$rhs == benchmark]
  if (length(anchor) != 1L || !is.finite(anchor) || anchor != 1)
    stop("Fix the benchmark loading to 1 in the SEM model, for example 'eta =~ 1*",
      benchmark, " + ...'.", call. = FALSE)
  if (any(load_values == 0, na.rm = TRUE))
    stop("Every SEM outcome loading must be nonzero; zero-loading outcomes cannot define benchmark-scale bridges.",
      call. = FALSE)
  # Covariance zero is weaker than the conditional-mean restrictions required
  # by the estimator. Reject declared conflicts; do not claim that passing this
  # check verifies conditional independence or scientific instrument validity.
  residual <- covariance[covariance$lhs %in% outcomes & covariance$rhs %in% outcomes &
    covariance$lhs != covariance$rhs, , drop = FALSE]
  residual_values <- unname(fixed[residual$plabel])
  active <- is.na(residual_values) | residual_values != 0
  residual <- residual[active, , drop = FALSE]
  for (j in d$auxiliary) {
    observed_instruments <- intersect(names(d$W[[j]]), outcomes)
    for (k in observed_instruments) {
      connected <- function(a, b) any((residual$lhs == a & residual$rhs == b) |
        (residual$lhs == b & residual$rhs == a))
      if (connected(benchmark, k) || connected(j, k))
        stop("SEM residual covariance conflicts with bridge instruments for ", j,
          ": measurement ", k, " has a declared residual covariance with ",
          benchmark, " or ", j, ". Supply conditioning sets compatible with the measurement model.",
          call. = FALSE)
    }
  }
  list(model = model, parameter_table = table, factor = factor,
    outcomes = outcomes, benchmark = benchmark, residual_covariances = residual,
    assumptions = paste("A correctly specified continuous single-factor measurement model is required.",
      "Conditional bridge restrictions still require measurement errors to have the appropriate conditional means given the supplied instruments, treatment and covariates; covariance zeros alone do not establish this."))
}

.lo_sem_fit <- function(spec, d, rows, prepared, control) {
  .lo_sem_require()
  warnings <- character()
  fit <- withCallingHandlers(lavaan::cfa(model = spec$parameter_table,
    data = d$Y[rows, spec$outcomes, drop = FALSE], meanstructure = TRUE,
    int.ov.free = TRUE, int.lv.free = FALSE, auto.fix.first = TRUE,
    auto.fix.single = FALSE, auto.var = TRUE, auto.cov.lv.x = FALSE,
    auto.cov.y = FALSE, std.lv = FALSE, fixed.x = FALSE,
    estimator = "ML", missing = "listwise", se = "none", test = "none",
    ncpus = 1L), warning = function(w) warnings <<- c(warnings, conditionMessage(w)))
  if (!isTRUE(lavaan::lavInspect(fit, "converged")))
    stop("The SEM measurement model did not converge in its training fold.", call. = FALSE)
  if (!isTRUE(lavaan::lavInspect(fit, "post.check")))
    stop("The SEM measurement model failed its admissibility check.", call. = FALSE)
  est <- lavaan::lavInspect(fit, "est")
  loadings <- stats::setNames(as.numeric(est$lambda[spec$outcomes, spec$factor]), spec$outcomes)
  intercepts <- stats::setNames(as.numeric(est$nu[spec$outcomes, 1L]), spec$outcomes)
  if (any(!is.finite(c(loadings, intercepts))) ||
      any(abs(loadings) <= control$rank_tol * max(1, abs(loadings))))
    stop("SEM loadings/intercepts are nonfinite or a loading is numerically zero.", call. = FALSE)
  if (abs(loadings[spec$benchmark] - 1) > 1e-12)
    stop("The fitted SEM benchmark loading is not fixed to 1.", call. = FALSE)
  theta <- as.matrix(est$theta[spec$outcomes, spec$outcomes, drop = FALSE])
  psi <- as.matrix(est$psi)
  if (any(!is.finite(theta)) || any(!is.finite(psi)))
    stop("SEM variance matrices are nonfinite.", call. = FALSE)
  residual_eigen <- eigen((theta + t(theta)) / 2, symmetric = TRUE, only.values = TRUE)$values
  factor_eigen <- eigen((psi + t(psi)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (min(residual_eigen) <= control$rank_tol * max(1, abs(residual_eigen)) ||
      min(factor_eigen) <= control$rank_tol * max(1, abs(factor_eigen)))
    stop("SEM variance matrices must be positive definite and away from a numerical boundary.", call. = FALSE)
  parameter_table <- lavaan::parTable(fit)
  tangent <- .lo_sem_tangent(parameter_table)
  information <- as.matrix(lavaan::lavInspect(fit, "information"))
  if (nrow(information) != nrow(tangent) || any(!is.finite(information)))
    stop("Invalid SEM information matrix.", call. = FALSE)
  reduced <- crossprod(tangent, information %*% tangent)
  if (ncol(tangent)) {
    checked <- .mb_solver_spd(reduced, diag(ncol(reduced)),
      "SEM identified information system", control$rank_tol, control$max_condition)
    gradient <- as.numeric(lavaan::lavInspect(fit, "gradient"))
    projected_gradient <- drop(crossprod(tangent, gradient))
    if (any(!is.finite(projected_gradient)) || max(abs(projected_gradient)) > 1e-5)
      stop("The SEM measurement model has not reached a sufficiently small constrained gradient.", call. = FALSE)
    condition <- checked$condition
  } else {
    projected_gradient <- numeric(); condition <- 1
  }
  n <- length(rows)
  bridges <- stats::setNames(lapply(d$auxiliary, function(j) {
    bridge <- prepared[[j]]; info <- bridge$p_basis$info
    if (!identical(info$kind, "univariate") || info$basis != "poly" || info$degree != 1L)
      stop("SEM bridges require a prepared degree-one polynomial basis.", call. = FALSE)
    P <- bridge$p_basis$X; B <- bridge$b_basis$X
    p_check <- .mb_solver_full_rank(P / sqrt(n), "SEM bridge design P",
      control$rank_tol, control$max_condition)
    b_check <- .mb_solver_full_rank(B / sqrt(n), "SEM bridge instrument design B",
      control$rank_tol, control$max_condition)
    C <- crossprod(B, P) / n
    c_check <- .mb_solver_full_rank(C, "SEM representer moment matrix C",
      control$rank_tol, control$max_condition)
    raw_intercept <- intercepts[spec$benchmark] - intercepts[j] / loadings[j]
    raw_slope <- 1 / loadings[j]
    coefficients <- c(raw_intercept + raw_slope * info$center, raw_slope * info$scale)
    names(coefficients) <- colnames(P)
    fitted <- drop(P %*% coefficients)
    residual <- d$Y[[1L]][rows] - fitted
    moments <- drop(crossprod(B, residual) / n)
    bridge$fit <- list(theta = coefficients, fitted = fitted, residual = residual,
      M = t(C), Gb = crossprod(B) / n,
      diagnostics = list(n = n, method = "SEM affine calibration",
        loading = unname(loadings[j]), measurement_intercept = unname(intercepts[j]),
        benchmark_intercept = unname(intercepts[spec$benchmark]),
        affine_intercept = unname(raw_intercept), affine_slope = unname(raw_slope),
        bridge_dimension = ncol(P), instrument_dimension = ncol(B),
        bridge_rank = p_check$rank, instrument_rank = b_check$rank,
        moment_rank = c_check$rank, bridge_condition = p_check$condition,
        instrument_condition = b_check$condition, moment_condition = c_check$condition,
        residual_moments = moments, residual_moment_max = max(abs(moments)),
        residual_second_moment = mean(residual^2), penalty = 0,
        rank_reduction = FALSE))
    bridge$y_ref <- NULL
    bridge
  }), d$auxiliary)
  measurement_fit <- list(model = spec$model, factor = spec$factor,
    loadings = loadings, intercepts = intercepts,
    factor_mean = as.numeric(est$alpha), factor_variance = as.numeric(psi),
    benchmark_intercepts = intercepts - loadings * intercepts[spec$benchmark],
    benchmark_latent_mean = as.numeric(est$alpha) + unname(intercepts[spec$benchmark]),
    residual_covariance = theta, training_indices = rows,
    diagnostics = list(converged = TRUE, admissible = TRUE,
      information_condition = condition,
      free_parameter_count = nrow(tangent), effective_parameter_count = ncol(tangent),
      projected_gradient_max = if (length(projected_gradient)) max(abs(projected_gradient)) else 0,
      residual_eigenvalues = residual_eigen, factor_eigenvalues = factor_eigen,
      warnings = warnings), assumptions = spec$assumptions)
  if (control$keep_fits) measurement_fit$fit <- fit
  list(bridges = bridges, measurement_fit = measurement_fit)
}
