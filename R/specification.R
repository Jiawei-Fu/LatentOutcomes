#' Test finite-basis measurement-bridge restrictions
#'
#' A separate, unpenalized, two-step GMM overidentification test. Bridge
#' coefficients are refitted for this test; it does not apply a naive chi-square
#' test to the residuals of the regularized NSI estimator.
#'
#' @inheritParams measurement_bridge_ate
#' @inheritParams measurement_bridge_covariate_ate
#' @param instruments By default (`NULL`), test each auxiliary's bridge using
#'   treatment, the supplied covariates and all other auxiliaries as instruments.
#'   Each set excludes the benchmark and that auxiliary. A named list of column
#'   names in `data` or aligned data frames selects other conditioning sets.
#' @param bridge_basis For continuous auxiliaries, an explicitly prespecified
#'   polynomial basis, for example `list(type="poly", degree=2L)`. Categorical
#'   bridges use all category indicators. Splines and dimension functions are
#'   not supported by this fixed-basis test.
#' @param instrument_basis Prespecified instrument dictionary. Defaults to
#'   degree-one polynomial features for continuous variables and joint indicators
#'   for categorical variables. Supports per-variable and per-bridge overrides.
#' @param calibration_basis Prespecified polynomial/categorical covariate basis
#'   for covariate-dependent bridges. Defaults to degree-one polynomials.
#' @param cluster Optional cluster column name or aligned ID vector. Moment
#'   covariance uses centered cluster sums (CR0) and a chi-square reference.
#' @param rank_tol Relative numerical rank tolerance.
#' @param max_condition Maximum permitted condition number.
#' @param max_basis Maximum number of columns per basis and maximum total number
#'   of stacked moment conditions.
#' @param support Prespecified categorical support, as in [nsi_control()].
#' @return An `nsi_spec_test` object with `joint` (a one-row test table),
#'   `by_bridge` (tests and unadjusted p-values), `details` (the GMM refits and
#'   covariance matrices), `basis_metadata`, and `assumptions`.
#'   All p-values are unadjusted. The joint test concerns the whole stacked
#'   system; each per-bridge test concerns that bridge's moment restrictions.
#'   `summary()` and `print()` are available. Rows with no overidentifying
#'   restrictions or inadequate rank/covariance have status `"not_testable"`
#'   and `NA` statistics/p-values, with a reason.
#' @details The null is that there exist coefficients for the chosen bridge
#'   spans satisfying every tested moment
#'   \deqn{E[b_j(W_j)\{Y_1-p_j(Y_j)'\theta_j\}]=0.}
#'   Covariate-dependent calibration replaces `p_j(Y_j)` by `p_j(Y_j,X)`.
#'   Initial estimates use per-bridge minimum distance with the instrument Gram
#'   matrix. The second step weights the stacked moments by their estimated
#'   covariance, retaining cross-bridge dependence. With `q` moments and `p`
#'   coefficients, `J = n * gbar' * Omega^(-1) * gbar` has a limiting
#'   chi-square distribution with `q-p` degrees of freedom under the stated
#'   fixed-dimensional, strong-identification and moment conditions.
#'
#'   IID covariance is the mean outer product of centered observation moments.
#'   Cluster covariance is the sum of outer products of centered cluster sums,
#'   divided by `n`; no small-sample multiplier is applied. It requires many
#'   independent clusters. A singular/ill-conditioned covariance or unidentified
#'   moment map is reported rather than repaired by a ridge or pseudoinverse.
#'
#'   For confirmatory testing, prespecify the measurement types, dictionaries,
#'   and dimensions. When using `measurement_types = "auto"`, inspect the inferred
#'   types in `settings$measurement_types` and use a prespecified polynomial
#'   bridge basis for any continuous auxiliaries. Selecting types or degrees
#'   based on fit results does not yield selection-adjusted p-values.
#'   Polynomial standardization preserves its span.
#'   Adaptive spline knots and growing dictionaries are outside this interface.
#'   Categorical bridges span their finite support; for continuous outcomes a
#'   rejection may reflect an inadequate polynomial bridge approximation.
#'   Non-rejection does not establish completeness, strong identification,
#'   randomization, the latent measurement model, or the full conditional moment
#'   restriction beyond the tested dictionary.
#'
#'   Assignment probabilities and second-stage outcome regressions do not enter
#'   this test. Select conditioning sets appropriate for the scientific question.
#' @references Hansen, L. P. (1982). Large Sample Properties of Generalized
#'   Method of Moments Estimators. Econometrica 50(4), 1029--1054.
#'   \doi{10.2307/1912775}.
#' @seealso [estlatent_nsi()], [nsi_control()]
#' @examples
#' dat <- simulate_nsi(800, seed = 42)
#' check <- nsi_spec_test(c("Y1", "Y2", "Y3"), "Z",
#'   measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
#'   data = dat)
#' summary(check)
#' check$joint
#' @export
nsi_spec_test <- function(outcomes, treatment, instruments = NULL, data = NULL,
    measurement_types = "continuous", bridge_basis = NULL, instrument_basis = NULL,
    covariates = NULL, covariate_types = NULL,
    calibration = c("common", "covariate_dependent"), calibration_basis = NULL,
    cluster = NULL, rank_tol = 1e-10, max_condition = 1e12, max_basis = 300L,
    support = list()) {
  call <- match.call()
  calibration <- match.arg(calibration)
  if (!is.null(data) && !is.data.frame(data)) data <- as.data.frame(data)
  ctl <- nsi_control(rank_tol = rank_tol, max_condition = max_condition,
    max_basis = max_basis, support = support, failure_action = "error")
  for (spec in list(bridge_basis, instrument_basis, calibration_basis))
    .nsi_spec_dictionary(spec)
  if (is.null(instrument_basis)) instrument_basis <- list(type = "poly", degree = 1L)
  d <- .mb_input(outcomes, treatment, instruments, data, measurement_types, instrument_basis,
                 require_full_l2 = FALSE, covariates = covariates, covariate_types = covariate_types)
  if (!length(d$auxiliary)) stop("At least one auxiliary measurement is required for a bridge test.")
  # Resolve omitted families here. The main estimator's spline defaults must
  # never silently enter a fixed-polynomial specification test.
  .mb_check_basis_names(instrument_basis, d, TRUE)
  raw_instruments <- instrument_basis
  instrument_basis <- list(type = "poly", degree = 1L,
    variable_types = raw_instruments$variable_types,
    by_bridge = stats::setNames(lapply(d$auxiliary, function(j)
      .mb_spec(raw_instruments, j, list(type = "poly", degree = 1L), TRUE)), d$auxiliary))
  for (j in d$auxiliary) {
    spec <- .mb_spec(bridge_basis, j, list())
    if (d$types[[j]] == "continuous" && !identical(spec$type, "poly"))
      stop("Continuous bridge ", j, " requires an explicitly prespecified polynomial bridge_basis.")
  }
  d$calibration <- calibration
  if (calibration == "common" && !is.null(calibration_basis))
    stop("calibration_basis requires covariate_dependent calibration.")
  if (calibration == "covariate_dependent" && !ncol(d$X))
    stop("Covariate-dependent calibration requires covariates.")
  for (j in d$auxiliary) {
    if (calibration == "covariate_dependent" && !all(names(d$X) %in% names(d$W[[j]])))
      stop("Covariate-dependent bridge instruments must contain every covariate.")
  }
  if (calibration == "covariate_dependent")
    calibration_basis <- .mb_basis_merge_spec(list(type = "poly", degree = 1L),
      if (is.null(calibration_basis)) list() else calibration_basis)
  .mb_check_specs(d, bridge_basis, instrument_basis, ctl)
  .mbx_check_calibration_basis(calibration_basis, d, ctl)
  ids <- .nsi_cluster(cluster, data, d$n)
  prepared <- stats::setNames(lapply(d$auxiliary, function(j) {
    # Reuse basis constructors, but never reuse fitted NSI bridge coefficients.
    one <- d; one$auxiliary <- j; one$Y <- d$Y[c(1L, match(j, names(d$Y)))]
    tryCatch(.mbx_prepare(one, seq_len(d$n), bridge_basis, instrument_basis,
                          ctl, calibration_basis)[[j]], error = identity)
  }), d$auxiliary)
  results <- lapply(seq_along(prepared), function(i) {
    one <- prepared[i]
    .nsi_spec_gmm(one, d$Y[[1L]], ids, ctl, names(one))
  })
  names(results) <- d$auxiliary
  joint <- .nsi_spec_gmm(prepared, d$Y[[1L]], ids, ctl, "Joint")
  by_bridge <- do.call(rbind, lapply(results, `[[`, "table"))
  rownames(by_bridge) <- NULL
  out <- list(call = call, joint = joint$table, by_bridge = by_bridge,
    details = list(joint = joint$details, by_bridge = lapply(results, `[[`, "details")),
    n = d$n, n_clusters = if (is.null(ids)) NULL else length(unique(ids)),
    covariance = if (is.null(ids)) "IID HC0" else "Cluster CR0",
    calibration = calibration, settings = list(measurement_types = d$types,
      benchmark_coding = d$benchmark_coding,
      measurement_coding = d$measurement_coding),
    basis_metadata = lapply(prepared, function(z) if (inherits(z, "error"))
      list(error = conditionMessage(z)) else list(bridge = z$p_basis$info, instrument = z$b_basis$info)),
    assumptions = paste("Fixed prespecified dictionaries, strong identification, finite moments and nonsingular moment covariance are required.",
      if (is.null(ids)) "Rows must be independent." else "Many independent clusters are required.",
      "This tests finite-basis moment compatibility; it does not certify the latent measurement model or completeness."))
  class(out) <- "nsi_spec_test"
  out
}

.nsi_spec_dictionary <- function(spec) {
  if (is.null(spec)) return(invisible(NULL))
  if (!is.list(spec)) stop("Specification-test basis settings must be lists.")
  for (nm in names(spec)) {
    value <- spec[[nm]]
    if (is.function(value)) stop("The specification test requires fixed basis dimensions, not functions or adaptive tuning.")
    if (nm == "type" && (!is.character(value) || length(value) != 1L ||
        is.na(value) || !value %in% c("poly", "categorical", "indicator", "indicators")))
      stop("The specification test supports prespecified polynomial and categorical bases only; spline selection is unsupported.")
    if (is.list(value)) .nsi_spec_dictionary(value)
  }
  invisible(NULL)
}

.nsi_spec_gmm <- function(prepared, y, cluster, control, label) {
  n <- length(y)
  q <- p <- NA_integer_
  fail <- function(reason, details = NULL) list(table = data.frame(
    test = label, statistic = NA_real_, df = if (is.na(q) || is.na(p)) NA_integer_ else q - p,
    p_value = NA_real_, moments = q, coefficients = p, status = "not_testable",
    reason = reason, stringsAsFactors = FALSE), details = details)
  bad <- vapply(prepared, inherits, logical(1), "error")
  if (any(bad)) return(fail(paste(names(prepared)[bad],
    vapply(prepared[bad], conditionMessage, character(1)), collapse = "; ")))
  P <- lapply(prepared, function(z) z$p_basis$X)
  B <- lapply(prepared, function(z) z$b_basis$X)
  dims_p <- vapply(P, ncol, integer(1)); dims_b <- vapply(B, ncol, integer(1))
  p <- sum(dims_p); q <- sum(dims_b)
  if (q > control$max_basis) return(fail("Total moment dimension exceeds max_basis; prespecify a smaller dictionary."))
  if (q < p) return(fail("Fewer moment conditions than bridge coefficients: underidentified finite model."))
  if (q == p) return(fail("No overidentifying restrictions (zero degrees of freedom)."))
  units <- if (is.null(cluster)) n else length(unique(cluster))
  if (units <= q) return(fail("Too few independent observations/clusters for a nonsingular centered moment covariance."))
  tryCatch({
    initial <- Map(function(a, b) .mb_bridge_fit(y, a, b, penalty = 0,
      critic_penalty = 0, rank_tol = control$rank_tol,
      max_condition = control$max_condition), P, B)
    first <- unlist(lapply(initial, `[[`, "theta"), use.names = FALSE)
    C <- matrix(0, q, p); h <- numeric(q)
    p_end <- cumsum(dims_p); b_end <- cumsum(dims_b)
    p_indices <- lapply(seq_along(P), function(j) seq.int(p_end[j] - dims_p[j] + 1L, p_end[j]))
    b_indices <- lapply(seq_along(B), function(j) seq.int(b_end[j] - dims_b[j] + 1L, b_end[j]))
    for (j in seq_along(B)) {
      C[b_indices[[j]], p_indices[[j]]] <- crossprod(B[[j]], P[[j]]) / n
      h[b_indices[[j]]] <- drop(crossprod(B[[j]], y)) / n
    }
    moments <- function(theta) do.call(cbind, lapply(seq_along(B), function(j)
      B[[j]] * (y - drop(P[[j]] %*% theta[p_indices[[j]]]))))
    g0 <- moments(first); centered <- sweep(g0, 2L, colMeans(g0))
    independent <- if (is.null(cluster)) centered else rowsum(centered, cluster, reorder = FALSE)
    omega <- crossprod(independent) / n
    weighted <- .mb_solver_spd(omega, cbind(C, h), "Moment covariance",
      control$rank_tol, control$max_condition)
    WC <- weighted$solution[, seq_len(p), drop = FALSE]
    Wh <- weighted$solution[, p + 1L, drop = FALSE]
    solved <- .mb_solver_spd(crossprod(C, WC), crossprod(C, Wh),
      "Efficient GMM normal system", control$rank_tol, control$max_condition)
    theta <- as.numeric(solved$solution)
    g <- colMeans(moments(theta))
    whitened <- forwardsolve(t(chol(omega)), g)
    statistic <- n * sum(whitened^2)
    if (!is.finite(statistic)) stop("Nonfinite overidentification statistic.")
    list(table = data.frame(test = label, statistic = statistic, df = q - p,
      p_value = stats::pchisq(statistic, df = q - p, lower.tail = FALSE),
      moments = q, coefficients = p, status = "ok", reason = "", stringsAsFactors = FALSE),
      details = list(initial_coefficients = first, coefficients = theta,
        moment_mean = g, covariance = omega, moment_map = C, target_moments = h,
        covariance_condition = weighted$condition, normal_condition = solved$condition,
        initial_bridge_diagnostics = lapply(initial, `[[`, "diagnostics"),
        n = n, independent_units = units))
  }, error = function(e) fail(conditionMessage(e)))
}

#' @export
summary.nsi_spec_test <- function(object, ...) {
  out <- object[c("call", "joint", "by_bridge", "n", "n_clusters", "covariance",
                  "calibration", "assumptions")]
  # Earlier saved objects may carry an adjusted column. Summaries use their
  # original unadjusted p_value column without recomputing the test.
  out$by_bridge$p_adjusted <- NULL
  class(out) <- "summary.nsi_spec_test"
  out
}

#' @export
print.nsi_spec_test <- function(x, digits = 4L, ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' @export
print.summary.nsi_spec_test <- function(x, digits = 4L, ...) {
  cat("Finite-basis bridge specification tests (two-step GMM)\n")
  cat("Observations:", x$n, " Covariance:", x$covariance)
  if (!is.null(x$n_clusters)) cat(" Clusters:", x$n_clusters)
  cat("\nJoint overidentification test:\n")
  print(x$joint, digits = digits, row.names = FALSE)
  cat("Per-bridge tests (unadjusted p-values):\n")
  table <- x$by_bridge
  table$p_adjusted <- NULL
  print(table, digits = digits, row.names = FALSE)
  invisible(x)
}
