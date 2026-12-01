.mb_scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x < lower || x > upper || (integer && x != as.integer(x)))
    stop(name, " must be a finite ", if (integer) "integer" else "number",
         " in [", lower, ", ", upper, "].", call. = FALSE)
  invisible(x)
}

#' Numerical controls and fixed penalties
#'
#' Construct a validated settings list for NSI estimation.
#'
#' @param bridge_penalty Nonnegative absolute bridge penalty, scalar or named by
#'   auxiliary; `NULL` uses zero for categorical and `0.1/n_train^penalty_power`
#'   for continuous nonparametric bridges. Affine bridges use zero by default.
#'   Fixed penalties cannot be combined with CV.
#' @param correction_penalty Nonnegative absolute joint penalty, `Inf` for zero
#'   correction, or `NULL` for `1/n_train^penalty_power` in fixed mode.
#' @param critic_penalty Nonnegative absolute ridge for the bridge critic Gram matrix.
#' @param penalty_power Positive exponent used to scale penalty multipliers.
#' @param rank_tol Relative numerical rank tolerance in `(0,1)`.
#' @param max_condition Maximum allowed matrix condition number.
#' @param max_basis Maximum number of columns in a basis.
#' @param failure_action `"benchmark"` warns and uses the benchmark on correction
#'   training failure; `"error"` stops. Invalid inputs and evaluation failures stop.
#' @param keep_fits Retain full fold-specific models in addition to diagnostics.
#' @param support Optional named lists `levels` (measurement category dictionaries)
#'   and `instruments` (per-bridge allowed categorical joint-cell data frames).
#'   Specify genuine support; do not include impossible cells.
#' @param diagnostic_extra_df Extra dimensions for enriched continuous balance checks.
#' @return A validated list accepted as `control`.
#' @details Penalties in this constructor are absolute. CV grids are multipliers.
#'   No unreported ridge is introduced. For finite categorical models,
#'   `cross_validate=FALSE` with `penalty_power=.25` supplies a vanishing correction
#'   penalty slower than `n^(-1/2)`, as in the sufficient-rate conditions of paper
#'   Theorem 4; its other regularity assumptions are still required.
#' @export
measurement_bridge_control <- function(
    bridge_penalty = NULL, correction_penalty = NULL, critic_penalty = 0,
    penalty_power = 0.5, rank_tol = 1e-10, max_condition = 1e12,
    max_basis = 300L, failure_action = c("benchmark", "error"),
    keep_fits = FALSE, support = list(), diagnostic_extra_df = 2L) {
  failure_action <- match.arg(failure_action)
  for (nm in c("critic_penalty", "penalty_power", "rank_tol", "max_condition"))
    .mb_scalar(get(nm), nm, lower = if (nm == "max_condition") 1 else 0)
  if (rank_tol <= 0 || rank_tol >= 1 || penalty_power <= 0)
    stop("rank_tol must be in (0,1) and penalty_power must be positive.")
  .mb_scalar(max_basis, "max_basis", 1, integer = TRUE)
  .mb_scalar(diagnostic_extra_df, "diagnostic_extra_df", 1, integer = TRUE)
  if (!is.logical(keep_fits) || length(keep_fits) != 1L || is.na(keep_fits))
    stop("keep_fits must be TRUE or FALSE.")
  .mb_cv_named_list(support, "support")
  if (length(setdiff(names(support), c("levels", "instruments"))))
    stop("support must be a list with optional levels and instruments lists.")
  for (nm in names(support)) if (!is.list(support[[nm]]) || (length(support[[nm]]) &&
      (is.null(names(support[[nm]])) || any(!nzchar(names(support[[nm]]))) || anyDuplicated(names(support[[nm]])))))
    stop("support$", nm, " must be a named list.")
  if (!is.null(bridge_penalty) && (!is.numeric(bridge_penalty) || !length(bridge_penalty) ||
      anyNA(bridge_penalty) || any(!is.finite(bridge_penalty)) || any(bridge_penalty < 0)))
    stop("bridge_penalty must contain finite nonnegative values.")
  if (!is.null(correction_penalty) && (!is.numeric(correction_penalty) ||
      length(correction_penalty) != 1L || is.na(correction_penalty) || correction_penalty < 0))
    stop("correction_penalty must be a nonnegative number or Inf.")
  list(bridge_penalty = bridge_penalty, correction_penalty = correction_penalty,
       critic_penalty = critic_penalty, penalty_power = penalty_power,
       rank_tol = rank_tol, max_condition = max_condition, max_basis = as.integer(max_basis),
       failure_action = failure_action, keep_fits = keep_fits, support = support,
       diagnostic_extra_df = as.integer(diagnostic_extra_df))
}

.mb_control <- function(x, constructor, name) {
  if (is.null(x)) x <- list()
  if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop(name, " must be a named list.")
  unknown <- setdiff(names(x), names(formals(constructor)))
  if (length(unknown)) stop("Unknown ", name, " setting(s): ", paste(unknown, collapse = ", "))
  do.call(constructor, x)
}

.mb_seed <- function(seed, offset = 0L) {
  if (is.null(seed)) return(NULL)
  .mb_scalar(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  as.integer((as.double(seed) + offset) %% .Machine$integer.max)
}

.mb_folds <- function(n, n_folds, seed = NULL, fold_id = NULL) {
  if (!is.null(fold_id)) {
    if (!is.atomic(fold_id) || length(fold_id) != n || anyNA(fold_id))
      stop("fold_id must have one nonmissing label per observation.")
    out <- match(as.character(fold_id), unique(as.character(fold_id)))
    if (max(out) < 2L) stop("fold_id must contain at least two folds.")
    # Preserve generated 1:K labels when replayed: fold numbers determine the
    # nested tuning seeds. Arbitrary labels are still mapped by first appearance.
    if (is.numeric(fold_id) && all(is.finite(fold_id)) &&
        all(fold_id == floor(fold_id)) &&
        setequal(fold_id, seq_len(max(out)))) out <- as.integer(fold_id)
    return(out)
  }
  .mb_scalar(n_folds, "n_folds", 2, n, integer = TRUE)
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    })
    set.seed(.mb_seed(seed))
  }
  sample(rep(seq_len(n_folds), length.out = n))
}

.mb_valid_frame <- function(x, name) {
  if (!is.data.frame(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!nrow(x) || !ncol(x) || is.null(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))
    stop(name, " must have rows and uniquely named columns.")
  for (nm in names(x)) {
    v <- x[[nm]]
    if (!(is.numeric(v) || is.logical(v) || is.factor(v) || is.character(v)) || !is.null(dim(v)))
      stop(name, "$", nm, " has an unsupported column type.")
    if (anyNA(v) || (is.factor(v) && anyNA(as.character(v))) ||
        (is.numeric(v) && any(!is.finite(v))))
      stop(name, "$", nm, " contains missing or nonfinite data; rows are not silently removed.")
  }
  x
}

.mb_named_types <- function(x, allowed, name, choices = c("categorical", "continuous")) {
  if (is.null(x)) return(setNames(character(), character()))
  if (!is.character(x) || is.null(names(x)) || anyNA(x) || any(!nzchar(names(x))) ||
      anyDuplicated(names(x)) || any(!x %in% choices) ||
      length(setdiff(names(x), allowed)))
    stop(name, " must be a named vector of ", paste(choices, collapse = "/"),
         " types for known variables.")
  x
}

.mb_auto_measurement_type <- function(x) {
  # Inputs have already been validated as numeric, factor, text, or logical.
  if (!is.numeric(x)) return("categorical")
  distinct <- length(unique(x))
  if (distinct <= 7L) "categorical" else "continuous"
}

.mb_numeric_measurement <- function(x, name) {
  coding <- list(name = name, source_class = class(x), method = "numeric", mapping = NULL)
  if (is.numeric(x)) return(list(values = x, coding = coding))
  if (is.logical(x)) {
    labels <- c("FALSE", "TRUE")
    scores <- c(0, 1)
    coding$method <- "logical"
  } else {
    labels <- if (is.factor(x)) levels(x) else sort(unique(x), method = "radix")
    scores <- suppressWarnings(as.numeric(labels))
    if (any(is.infinite(scores) | is.nan(scores)))
      stop("Measurement ", name, " contains nonfinite numeric labels.")
    if (all(!is.na(scores))) {
      coding$method <- "numeric_labels"
    } else {
      scores <- as.numeric(seq_along(labels))
      coding$method <- if (is.factor(x)) "factor_levels" else "sorted_labels"
    }
  }
  coding$mapping <- data.frame(label = labels, value = scores, stringsAsFactors = FALSE)
  list(values = unname(scores[match(as.character(x), labels)]), coding = coding)
}

.mb_input <- function(outcomes, treatment, instruments, data, measurement_types, instrument_basis,
                      require_full_l2 = TRUE, covariates = NULL, covariate_types = NULL,
                      condition_on_covariates = TRUE) {
  if (!is.null(data)) {
    if (!is.data.frame(data)) data <- as.data.frame(data, stringsAsFactors = FALSE)
    if (!nrow(data) || !ncol(data) || anyDuplicated(names(data)) || any(!nzchar(names(data))))
      stop("data must have rows and uniquely named columns.")
  }
  if (is.character(outcomes) && !is.null(data)) {
    if (!length(outcomes) || anyNA(outcomes) || anyDuplicated(outcomes) || any(!outcomes %in% names(data)))
      stop("outcomes must name distinct columns in data, benchmark first.")
    Y <- data[, outcomes, drop = FALSE]
  } else {
    if (is.null(dim(outcomes)) && !is.list(outcomes)) outcomes <- data.frame(Y1 = outcomes)
    Y <- .mb_valid_frame(outcomes, "outcomes")
  }
  Y <- .mb_valid_frame(Y, "outcomes")
  raw_Y <- Y
  benchmark <- .mb_numeric_measurement(Y[[1L]], names(Y)[1L])
  Y[[1L]] <- benchmark$values
  n <- nrow(Y)
  if (n < 4L) stop("At least four observations are required.")
  if (is.character(treatment) && length(treatment) == 1L && !is.null(data)) {
    if (!treatment %in% names(data)) stop("Unknown treatment column.")
    z_name <- treatment
    Z <- data[[treatment]]
  } else { z_name <- "Z"; Z <- treatment }
  if (!(is.numeric(Z) || is.logical(Z)) || length(Z) != n || anyNA(Z) || any(!Z %in% c(0, 1)))
    stop("treatment must contain one numeric 0/1 value per observation.")
  if (z_name %in% names(Y)) stop("The treatment and outcome column names must be distinct.")
  if (length(unique(Z)) != 2L) stop("Both treatment arms must be observed.")
  x <- .mbx_covariate_input(covariates, data, n, covariate_types, instrument_basis)
  if (length(intersect(names(x$X), c(names(Y), z_name))))
    stop("Pretreatment covariate names must differ from treatment and outcome names.")
  auxiliary <- names(Y)[-1L]
  types <- setNames(rep("continuous", length(auxiliary)), auxiliary)
  choices <- c("categorical", "continuous", "auto")
  if (is.character(measurement_types) && length(measurement_types) == 1L &&
      is.null(names(measurement_types)) && !is.na(measurement_types) &&
      measurement_types %in% choices)
    measurement_types <- setNames(rep(measurement_types, length(auxiliary)), auxiliary)
  supplied <- .mb_named_types(measurement_types, auxiliary, "measurement_types", choices)
  types[names(supplied)] <- supplied
  inferred <- names(types)[types == "auto"]
  types[inferred] <- vapply(raw_Y[inferred], .mb_auto_measurement_type, character(1L))
  measurement_coding <- setNames(lapply(auxiliary, function(j) {
    if (types[[j]] == "continuous") return(.mb_numeric_measurement(Y[[j]], j))
    list(values = Y[[j]], coding = list(name = j, source_class = class(Y[[j]]),
      method = "categorical", mapping = NULL))
  }), auxiliary)
  for (j in auxiliary) Y[[j]] <- measurement_coding[[j]]$values
  measurement_coding <- lapply(measurement_coding, `[[`, "coding")
  if (is.null(instruments)) {
    common <- setNames(data.frame(treatment = Z), z_name)
    if (condition_on_covariates) common <- cbind(common, x$X)
    instruments <- setNames(lapply(auxiliary, function(j)
      cbind(common, Y[setdiff(auxiliary, j)])), auxiliary)
  }
  Z <- as.numeric(Z)
  if (!is.list(instruments) || length(instruments) != length(auxiliary) ||
      (length(auxiliary) && (is.null(names(instruments)) || anyDuplicated(names(instruments)) ||
                            !setequal(names(instruments), auxiliary))))
    stop("instruments must be a named list with one entry per auxiliary measurement (or list() for benchmark only).")
  instruments <- instruments[auxiliary]
  W <- lapply(auxiliary, function(j) {
    w <- instruments[[j]]
    if (is.character(w) && !is.null(data)) {
      if (!length(w) || anyNA(w) || anyDuplicated(w) || any(!w %in% names(data)))
        stop("Invalid instrument column names for ", j, ".")
      w <- data[, w, drop = FALSE]
    }
    w <- .mb_valid_frame(w, paste0("instruments$", j))
    if (nrow(w) != n) stop("Instrument rows must align with outcomes.")
    if (any(c(names(Y)[1L], j) %in% names(w)))
      stop("Conditioning sets must exclude the benchmark and the bridge's own auxiliary: ",
           j, ". These conditioning sets are unsupported by this interface.")
    wz <- if (z_name %in% names(w)) w[[z_name]] else NULL
    if (is.factor(wz) || is.character(wz)) wz <- suppressWarnings(as.numeric(as.character(wz)))
    if (!z_name %in% names(w) || !isTRUE(all.equal(as.numeric(wz), Z, check.attributes = FALSE)))
      stop("Every conditioning set must contain treatment as column '", z_name, "'.")
    for (nm in intersect(names(w), names(Y))) {
      matches_raw <- identical(as.character(w[[nm]]), as.character(raw_Y[[nm]]))
      matches_coded <- types[[nm]] == "continuous" && is.numeric(w[[nm]]) &&
        identical(as.numeric(w[[nm]]), as.numeric(Y[[nm]]))
      if (!matches_raw && !matches_coded)
        stop("Instrument column ", nm, " disagrees with the same-named measurement.")
      w[[nm]] <- Y[[nm]]
    }
    for (nm in intersect(names(w), names(x$X)))
      if (!identical(as.character(w[[nm]]), as.character(x$X[[nm]])))
        stop("Instrument covariate ", nm, " disagrees with covariates.")
    w
  })
  names(W) <- auxiliary
  declared <- if (is.list(instrument_basis)) instrument_basis$variable_types else NULL
  declared <- .mb_named_types(declared, unique(unlist(lapply(W, names))), "instrument_basis$variable_types")
  for (nm in intersect(names(declared), names(types)))
    if (declared[[nm]] != types[[nm]]) stop("Contradictory measurement/instrument type for ", nm, ".")
  if (z_name %in% names(declared) && declared[[z_name]] != "categorical") stop("Treatment is categorical.")
  w_types <- lapply(W, function(w) {
    ans <- vapply(w, function(x) if (is.factor(x) || is.character(x) || is.logical(x)) "categorical" else "continuous", character(1))
    common <- intersect(names(ans), names(types)); ans[common] <- types[common]
    common <- intersect(names(ans), names(declared)); ans[common] <- declared[common]
    common <- intersect(names(ans), names(x$types)); ans[common] <- x$types[common]
    ans[z_name] <- "categorical"
    for (nm in names(ans)) if (ans[[nm]] == "continuous" && !is.numeric(w[[nm]]))
      stop("Continuous instrument ", nm, " must be numeric.")
    ans
  })
  # "continuous" chooses a numerical basis, not a population support assumption.
  # A finite-valued numeric measurement can be identified by categorical W.
  # Only reject the observable support mismatch here; rank and population
  # identification requirements still apply to every accepted configuration.
  for (j in auxiliary) if (require_full_l2 && types[[j]] == "continuous" &&
      all(w_types[[j]] == "categorical") &&
      length(unique(Y[[j]])) > nrow(unique(W[[j]])))
    stop("Full L2 support check failed for measurement ", j,
         ": more observed measurement values than finite categorical instrument cells. An unrestricted continuously distributed measurement cannot be identified from finite categorical instruments; a full-rank finite sieve does not fix this.")
  list(Y = Y, Z = Z, X = x$X, W = W, types = types, x_types = x$types, w_types = w_types, n = n,
       benchmark_coding = benchmark$coding,
       measurement_coding = measurement_coding,
       auxiliary = auxiliary, treatment_name = z_name)
}

.mb_spec <- function(spec, j, default, instrument = FALSE) {
  if (is.null(spec)) return(default)
  if (!is.list(spec)) stop("Basis specifications must be lists.")
  fields <- c("type", "df", "degree", "by_variable", "by_bridge", "variable_types")
  if (length(spec) && !any(names(spec) %in% fields)) {
    spec <- if (is.null(spec[[j]])) list() else spec[[j]]
  }
  if (instrument) {
    spec$variable_types <- NULL
    overrides <- spec$by_bridge; spec$by_bridge <- NULL
    if (!is.null(overrides) && !is.null(overrides[[j]])) spec <- .mb_basis_merge_spec(spec, overrides[[j]])
  }
  # A list keyed by auxiliary measurement is also accepted.
  if (!is.null(spec[[j]]) && is.list(spec[[j]])) spec <- spec[[j]]
  if (identical(spec$type, "poly") && is.null(spec$df)) default$df <- NULL
  .mb_basis_merge_spec(default, spec)
}

# Configuration errors must not be mistaken for numerical failures and replaced
# by benchmark-only fits. This check uses schemas, not held-out observations.
.mb_check_basis_names <- function(spec, d, instrument) {
  if (is.null(spec)) return(invisible(NULL))
  if (!is.list(spec) || (length(spec) && (is.null(names(spec)) || any(!nzchar(names(spec))) || anyDuplicated(names(spec)))))
    stop("Basis settings must be named lists.")
  fields <- if (instrument) c("type", "df", "degree", "by_variable", "by_bridge", "variable_types") else c("type", "df", "degree")
  if (length(spec) && !any(names(spec) %in% fields)) {
    if (length(setdiff(names(spec), d$auxiliary))) stop("Unknown auxiliary name in basis settings: ", paste(setdiff(names(spec), d$auxiliary), collapse = ", "))
  } else if (length(setdiff(names(spec), fields))) stop("Unknown basis setting(s): ", paste(setdiff(names(spec), fields), collapse = ", "))
  if (instrument && !is.null(spec$by_bridge)) {
    if (!is.list(spec$by_bridge) || is.null(names(spec$by_bridge)) || anyDuplicated(names(spec$by_bridge)) ||
        length(setdiff(names(spec$by_bridge), d$auxiliary))) stop("by_bridge must be named for known auxiliary measurements.")
  }
}

.mb_check_specs <- function(d, bridge_basis, instrument_basis, control) {
  check_one <- function(spec, type) {
    .mb_basis_spec(spec)
    family <- spec$type
    if (type == "categorical") {
      if (!is.null(family) && !family %in% c("categorical", "indicator", "indicators") ||
          !is.null(spec$df) || !is.null(spec$degree))
        stop("Categorical bridges require the complete category-indicator basis; reduced bases are unsupported.")
    } else {
      if (!is.null(family) && !family %in% c("bounded_ns", "ns", "poly")) stop("Unknown continuous basis type.")
      if (!identical(family, "poly") && !is.null(spec$degree)) stop("Spline degree is fixed; use df.")
      if (!is.null(spec$df) && !is.function(spec$df)) .mb_scalar(spec$df, "basis df", if (identical(family, "poly")) 1 else 2, control$max_basis, TRUE)
      if (!is.null(spec$degree) && !is.function(spec$degree)) .mb_scalar(spec$degree, "polynomial degree", 0, control$max_basis - 1, TRUE)
      if (identical(family, "poly") && is.numeric(spec$df) && is.numeric(spec$degree) && spec$df != spec$degree + 1)
        stop("Polynomial df must equal degree + 1.")
    }
  }
  .mb_check_basis_names(bridge_basis, d, FALSE)
  .mb_check_basis_names(instrument_basis, d, TRUE)
  if (length(setdiff(names(control$support$levels), names(d$Y))) ||
      length(setdiff(names(control$support$instruments), d$auxiliary))) stop("Support metadata has unknown auxiliary names.")
  benchmark_support <- control$support$levels[[names(d$Y)[1L]]]
  if (!is.null(benchmark_support) && (!is.numeric(benchmark_support) || anyNA(benchmark_support) ||
      any(!is.finite(benchmark_support)) || anyDuplicated(benchmark_support) ||
      any(!d$Y[[1L]] %in% benchmark_support))) stop("Prespecified benchmark support must contain all numeric benchmark values.")
  for (j in d$auxiliary) {
    p <- .mb_spec(bridge_basis, j, if (d$types[[j]] == "categorical") list(type = "categorical") else list(type = "bounded_ns", df = 4L))
    check_one(p, d$types[[j]])
    b <- .mb_spec(instrument_basis, j, list(type = "bounded_ns", df = 5L), TRUE)
    .mb_basis_spec(b, instrument = TRUE)
    overrides <- b$by_variable; b$by_variable <- NULL
    if (!is.null(overrides) && (!is.list(overrides) || is.null(names(overrides)) || anyDuplicated(names(overrides)) ||
        length(setdiff(names(overrides), unique(unlist(lapply(d$W, names)))))))
      stop("by_variable must be named for known conditioning variables.")
    # Common instrument features apply to continuous columns, not category cells.
    check_one(b, "continuous")
    for (nm in intersect(names(overrides), names(d$W[[j]]))) {
      ov <- overrides[[nm]]
      if (!is.list(ov)) stop("by_variable overrides must be named lists.")
      base <- if (d$w_types[[j]][[nm]] == "categorical") list(type = "categorical") else b
      if (identical(ov$type, "poly") && is.null(ov$df)) base$df <- NULL
      if (!is.null(ov$type) && ov$type != "poly") base$degree <- NULL
      check_one(.mb_basis_merge_spec(base, ov), d$w_types[[j]][[nm]])
    }
  }
  invisible(NULL)
}

.mb_mu <- function(d, rows) {
  if (length(unique(d$Z[rows])) != 2L) stop("Every training fold must contain both treatment arms.")
  c(mean(d$Y[[1L]][rows][d$Z[rows] == 0]), mean(d$Y[[1L]][rows][d$Z[rows] == 1]))
}

.mb_prepare <- function(d, rows, bridge_basis, instrument_basis, control) {
  out <- lapply(d$auxiliary, function(j) {
    ps <- .mb_spec(bridge_basis, j,
                   if (d$types[[j]] == "categorical") list(type = "categorical") else list(type = "bounded_ns", df = 4L))
    bs <- .mb_spec(instrument_basis, j, list(type = "bounded_ns", df = 5L), TRUE)
    if (!is.null(bs$by_variable)) bs$by_variable <- bs$by_variable[intersect(names(bs$by_variable), names(d$W[[j]]))]
    p <- .mb_basis_fit(d$Y[[j]][rows], d$types[[j]], ps,
                       levels = control$support$levels[[j]], control = control)
    b <- .mb_instrument_fit(d$W[[j]][rows, , drop = FALSE], d$w_types[[j]], bs,
                            support = control$support$instruments[[j]], control = control)
    diagnostic <- if (d$types[[j]] == "categorical" || identical(d$first_stage, "sem")) p else
      .mb_basis_fit(d$Y[[j]][rows], "continuous",
                    list(type = "bounded_ns", df = ncol(p$X) + control$diagnostic_extra_df), control = control)
    list(p_basis = p, b_basis = b, diagnostic_basis = diagnostic,
         type = d$types[[j]], y_ref = d$Y[[1L]][rows], name = j)
  })
  names(out) <- d$auxiliary
  out
}

.mb_fit_prepared <- function(prepared, penalties, control) {
  lapply(names(prepared), function(j) {
    x <- prepared[[j]]
    x$fit <- .mb_bridge_fit(x$y_ref, x$p_basis$X, x$b_basis$X,
      penalty = penalties[[j]], critic_penalty = control$critic_penalty,
      rank_tol = control$rank_tol, max_condition = control$max_condition)
    x$y_ref <- NULL
    x
  }) |> stats::setNames(names(prepared))
}

.mb_joint <- function(bridges, psi_b, lambda, control) {
  .mb_joint_fit(lapply(bridges, function(x) x$fit$residual),
    lapply(bridges, function(x) x$b_basis$X), lapply(bridges, function(x) x$fit$M),
    psi_b, lambda = lambda, rank_tol = control$rank_tol, max_condition = control$max_condition)
}

.mb_evaluate <- function(bridges, joint, d, rows) {
  J <- length(d$auxiliary)
  corrections <- weights <- matrix(0, length(rows), J, dimnames = list(NULL, d$auxiliary))
  diagnostics <- setNames(vector("list", J), d$auxiliary)
  for (j in d$auxiliary) {
    x <- bridges[[j]]
    P <- .mb_basis_predict(x$p_basis, d$Y[[j]][rows])
    B <- .mb_instrument_predict(x$b_basis, d$W[[j]][rows, , drop = FALSE])
    phi <- drop(P %*% x$fit$theta)
    v <- drop(B %*% joint$beta[[j]])
    u <- d$Y[[1L]][rows] - phi
    corrections[, j] <- v * u; weights[, j] <- v
    F <- .mb_basis_predict(x$diagnostic_basis, d$Y[[j]][rows])
    moments <- drop(crossprod(F, v) / length(rows))
    diagnostics[[j]] <- list(bridge_moments = drop(crossprod(B, u) / length(rows)),
      balance = drop(crossprod(P, v) / length(rows)), enriched_balance = moments,
      weight_rms = sqrt(mean(v^2)), weight_max = max(abs(v)), correction_mean = mean(v * u),
      category_means = if (x$type == "categorical") tapply(v, as.character(d$Y[[j]][rows]), mean) else NULL)
  }
  if (any(!is.finite(corrections)) || any(!is.finite(weights))) stop("Nonfinite evaluation contribution.")
  list(corrections = corrections, weights = weights, diagnostics = diagnostics)
}

.mb_fixed_penalties <- function(d, n, control) {
  ans <- setNames(ifelse(d$types == "categorical", 0, 0.1 / n^control$penalty_power), d$auxiliary)
  if (identical(d$first_stage, "sem")) ans[] <- 0
  p <- control$bridge_penalty
  if (!is.null(p)) {
    if (length(p) == 1L && is.null(names(p))) ans[] <- p
    else {
      if (is.null(names(p)) || anyDuplicated(names(p)) || !setequal(names(p), d$auxiliary))
        stop("A vector bridge_penalty must be named for every auxiliary measurement.")
      ans <- p[d$auxiliary]
    }
  }
  list(bridge = ans, correction = if (is.null(control$correction_penalty))
    1 / n^control$penalty_power else control$correction_penalty)
}

#' Estimate a benchmark-scale effect using joint measurement bridges
#'
#' Low-level interface for independent observations and a known constant
#' randomization probability. Most users can start with [estlatent_nsi()].
#'
#' @param outcomes Column names in `data`, or an aligned matrix/data frame.
#'   The first measurement is used automatically as the reference. Numeric
#'   labels are read as numbers, logical values use 0/1, other factors use
#'   1, 2, ... in factor-level order, and other character outcomes use 1, 2, ...
#'   in sorted-label order. See `settings$benchmark_coding` for the conversion.
#' @param treatment Name of a numeric 0/1 treatment column in `data`, or a numeric
#'   0/1 vector. Vector-input instrument frames must contain treatment as `Z`.
#' @param instruments Named list, one entry per auxiliary, of column names in
#'   `data` or aligned data frames. Each set must explicitly include treatment.
#'   Use `list()` for a benchmark-only analysis. Choose valid conditioning sets
#'   before fitting; adding variables changes the identifying restrictions.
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
#' @param bridge_basis Common or per-auxiliary list specifying `type`, `df`, or
#'   polynomial `degree`. Types are `"bounded_ns"`, `"ns"`, and `"poly"`.
#'   Categorical bridges always use all category indicators. Dimensions may be
#'   functions of training sample size. Spline dimensions are capped at the
#'   number of distinct training values. Saturated or repeated-knot spline bases
#'   place knots using distinct training values. Saved basis metadata records
#'   `requested_df` and the realized `df`.
#' @param instrument_basis Instrument basis list, with optional `by_bridge`,
#'   `by_variable`, and named `variable_types`. Categorical instruments use joint
#'   cells; continuous features form tensor products within cells.
#' @param n_folds Number of outer folds (default five).
#' @param fold_id Optional row-aligned fold labels, containing at least two folds.
#' @param cross_validate Whether to select bases/penalties within outer training
#'   samples. If `FALSE`, all built-in tuning is disabled.
#' @param cv_control Inner tuning settings; see [measurement_bridge_cv_control()].
#' @param conf_level Confidence level strictly between zero and one.
#' @param seed Optional nonnegative integer seed; preserves the caller's RNG state.
#' @param control Numerical and failure settings from [measurement_bridge_control()].
#' @param assignment_prob Known scalar treatment probability in `(0,1)`.
#' @details Fits the paper's equation (22) jointly across bridges, subject to
#'   empirical null-space constraints. The estimate averages outer-held-out
#'   contributions (19); its variance is the mean squared centered contribution
#'   divided by the sample size (26). Normal inference requires the bridge,
#'   identification, approximation, and nuisance-rate conditions of Theorem 2.
#'   Finite-basis balance and CV do not establish those conditions. Default tuning
#'   is not an automatic implementation of the sufficient rate in Theorem 4.
#'   Missing/nonfinite selected variables are rejected; no rows are dropped.
#'   An unseen evaluation category is an error. Training failures use a warned
#'   benchmark fallback by default; choose `failure_action="error"` for strict fits.
#' @return An S3 `measurement_bridge_ate` object with `estimate`, `se`,
#'   `conf_int`, `vcov`, held-out `contributions`, centered `influence`,
#'   `benchmark`, `corrections`, `weights`, `fold_id`, `diagnostics`, and `cv`.
#'   `basis_metadata` stores frozen training bases. `fold_fits` is retained when
#'   `control$keep_fits` is true. Standard `coef`, `vcov`, `confint`, `nobs`,
#'   `summary`, and `print` methods are available.
#' @references Fu and Green (2026), Sections 6.4--6.5 and Appendices B--C,
#'   \doi{10.48550/arXiv.2604.08681}.
#' @export
measurement_bridge_ate <- function(
    outcomes, treatment, assignment_prob, instruments, data = NULL,
    measurement_types = "continuous", bridge_basis = NULL, instrument_basis = NULL,
    n_folds = 5L, fold_id = NULL, cross_validate = TRUE, cv_control = NULL,
    conf_level = 0.95, seed = NULL, control = list()) {
  call <- match.call()
  first_stage <- "nonparametric"
  .mb_scalar(assignment_prob, "assignment_prob", 0, 1)
  if (assignment_prob <= 0 || assignment_prob >= 1) stop("assignment_prob must be strictly between zero and one.")
  .mb_scalar(conf_level, "conf_level", 0, 1)
  if (conf_level <= 0 || conf_level >= 1) stop("conf_level must be strictly between zero and one.")
  if (!is.logical(cross_validate) || length(cross_validate) != 1L || is.na(cross_validate))
    stop("cross_validate must be TRUE or FALSE.")
  seed <- .mb_seed(seed)
  control <- .mb_control(control, measurement_bridge_control, "control")
  if (cross_validate && (!is.null(control$bridge_penalty) || !is.null(control$correction_penalty)))
    stop("Fixed bridge/correction penalties cannot be combined with cross_validate = TRUE.")
  if (!cross_validate && !is.null(cv_control)) stop("cv_control requires cross_validate = TRUE.")
  cv_settings <- if (cross_validate) .mb_control(cv_control, measurement_bridge_cv_control, "cv_control") else NULL
  d <- .mb_input(outcomes, treatment, instruments, data, measurement_types, instrument_basis,
    require_full_l2 = TRUE)
  d$first_stage <- first_stage
  .mb_check_specs(d, bridge_basis, instrument_basis, control)
  if (cross_validate)
    .mb_check_cv_specs(d, bridge_basis, instrument_basis, control, cv_settings)
  # Check fixed settings before a numerical-fit failure could trigger fallback.
  .mb_fixed_penalties(d, d$n, control)
  folds <- .mb_folds(d$n, n_folds, seed, fold_id)
  K <- max(folds); n <- d$n; J <- length(d$auxiliary)
  a <- d$Z / assignment_prob - (1 - d$Z) / (1 - assignment_prob)
  m_b <- m <- numeric(n)
  corrections <- weight_values <- matrix(0, n, J, dimnames = list(NULL, d$auxiliary))
  fold_fits <- training <- evaluation <- cv <- basis_metadata <- vector("list", K)
  status_rows <- vector("list", K)
  for (k in seq_len(K)) {
    train <- which(folds != k); valid <- which(folds == k)
    mu <- .mb_mu(d, train) # Missing treatment arms are never silently repaired.
    psi_b <- a[train] * (d$Y[[1L]][train] - mu[d$Z[train] + 1L])
    m_b[valid] <- mu[2L] - mu[1L] + a[valid] * (d$Y[[1L]][valid] - mu[d$Z[valid] + 1L])
    fixed <- .mb_fixed_penalties(d, length(train), control)
    status <- if (!J) "benchmark_only" else "ok"
    reason <- ""
    tuning <- NULL
    result <- tryCatch({
      penalties <- fixed
      fitted_bridge_basis <- bridge_basis
      fitted_instrument_basis <- instrument_basis
      if (J && cross_validate) {
        tuning <- .mb_tune(d, train, assignment_prob, bridge_basis, instrument_basis,
                           control, cv_settings, .mb_seed(seed, k * 104729))
        penalties <- tuning$penalties
        if (!is.null(tuning$selected_basis)) {
          fitted_bridge_basis <- tuning$selected_basis$bridge_basis
          fitted_instrument_basis <- tuning$selected_basis$instrument_basis
        }
      }
      if (!J || is.infinite(penalties$correction)) {
        list(bridges = list(), joint = NULL, tuning = tuning, penalties = penalties,
             zero = TRUE)
      } else {
        prepared <- .mb_prepare(d, train, fitted_bridge_basis, fitted_instrument_basis, control)
        bridges <- .mb_fit_prepared(prepared, penalties$bridge, control)
        joint <- .mb_joint(bridges, psi_b, penalties$correction, control)
        list(bridges = bridges, joint = joint, tuning = tuning, penalties = penalties,
             zero = FALSE)
      }
    }, error = function(e) e)
    if (inherits(result, "error")) {
      if (control$failure_action == "error") stop("Outer training fold ", k, ": ", conditionMessage(result), call. = FALSE)
      status <- "benchmark_fallback"; reason <- conditionMessage(result)
      cv[[k]] <- if (!is.null(result$cv)) result$cv else if (!is.null(tuning)) {
        tuning$refit_status <- "failed"
        tuning$refit_error <- reason
        tuning
      } else list(error = reason)
      result <- list(bridges = list(), joint = NULL, penalties = NULL, zero = TRUE)
    } else {
      cv[k] <- list(result$tuning)
      if (J && result$zero) status <- "zero_correction"
    }
    # Prediction failures on held-out values are errors, not model-selection events.
    if (!result$zero) {
      ev <- tryCatch(.mb_evaluate(result$bridges, result$joint, d, valid),
        error = function(e) stop("Outer evaluation fold ", k, ": ", conditionMessage(e), call. = FALSE))
      corrections[valid, ] <- ev$corrections
      weight_values[valid, ] <- ev$weights
      evaluation[[k]] <- ev$diagnostics
      training[[k]] <- list(bridges = lapply(result$bridges, function(x) x$fit$diagnostics),
                             joint = result$joint$diagnostics)
      basis_metadata[[k]] <- lapply(result$bridges, function(x)
        list(bridge = x$p_basis$info, instrument = x$b_basis$info,
          diagnostic = x$diagnostic_basis$info,
          bridge_diagnostics = x$p_basis$diagnostics, instrument_diagnostics = x$b_basis$diagnostics))
    }
    m[valid] <- m_b[valid] + rowSums(corrections[valid, , drop = FALSE])
    status_rows[[k]] <- data.frame(fold = k, n_train = length(train), n_valid = length(valid),
                                   status = status, reason = reason, stringsAsFactors = FALSE)
    if (control$keep_fits) fold_fits[[k]] <- list(mu = mu, bridges = result$bridges,
      joint = result$joint, penalties = result$penalties, status = status, train_indices = train)
  }
  if (any(!is.finite(m))) stop("Nonfinite completed contributions.")
  estimate <- mean(m); influence <- m - estimate; V <- mean(influence^2)
  se <- sqrt(V / n); q <- stats::qnorm((1 + conf_level) / 2)
  benchmark_V <- mean((m_b - mean(m_b))^2)
  statuses <- do.call(rbind, status_rows)
  if (any(statuses$status == "benchmark_fallback"))
    warning(sum(statuses$status == "benchmark_fallback"), " outer training fold(s) used benchmark fallback; inspect diagnostics$folds.", call. = FALSE)
  fit <- list(call = call, implementation_version = "0.2.0",
    coefficients = c(ATE = estimate), estimate = estimate,
    vcov = matrix(V / n, 1L, 1L, dimnames = list("ATE", "ATE")),
    se = se, conf_int = c(lower = estimate - q * se, upper = estimate + q * se),
    conf_level = conf_level, asymptotic_variance = V, n = n,
    contributions = m, influence = influence, benchmark_contributions = m_b,
    benchmark = list(estimate = mean(m_b), se = sqrt(benchmark_V / n),
                     asymptotic_variance = benchmark_V),
    variance_ratio = if (benchmark_V > 0) V / benchmark_V else NA_real_,
    corrections = corrections, weights = weight_values, fold_id = folds,
    fold_fits = if (control$keep_fits) fold_fits else NULL,
    diagnostics = list(folds = statuses, training = training, evaluation = evaluation),
    cv = cv, basis_metadata = basis_metadata, population_model = "full_l2",
    inference_regime = if (any(d$types == "continuous") ||
      any(vapply(d$w_types, function(x) any(x == "continuous"), logical(1)))) "sieve_assumptions_required" else
      if (!is.null(control$support$levels[[names(d$Y)[1L]]])) "finite_support_assumptions_required" else "finite_auxiliary_bases_benchmark_support_unspecified",
    population_assumptions_verified = FALSE,
    computational_regime = setNames(ifelse(d$types == "categorical", "full_category_basis", "sieve"), d$auxiliary),
    inference = "Normal interval conditional on valid bridges, population identification, and the manuscript's score-consistency and bias-rate conditions; diagnostics do not certify efficiency.",
    settings = list(first_stage = first_stage, assignment_prob = assignment_prob, measurement_types = d$types,
      benchmark_coding = d$benchmark_coding,
      measurement_coding = d$measurement_coding,
      instrument_types = d$w_types, instrument_names = lapply(d$W, names),
      bridge_basis = bridge_basis, instrument_basis = instrument_basis,
      n_folds = K, cross_validate = cross_validate, cv_control = cv_settings,
      seed = seed, control = control))
  class(fit) <- "measurement_bridge_ate"
  fit
}

#' Inspect selected tuning parameters
#'
#' One row per outer fold and auxiliary measurement. Full candidate losses and
#' failure reasons remain in the fitted object's `cv` component.
#'
#' @param object A fitted NSI, measurement bridge or GMM object, including
#'   GMM regression with a second-stage formula.
#' @return A data frame of selected families, dimensions, multipliers, absolute
#'   penalties, and fold status. Fixed fits without CV return an empty data frame.
#' @export
measurement_bridge_tuning <- function(object) {
  if (!inherits(object, c("measurement_bridge_ate", "estlatent_gmm")))
    stop("object must be a fitted NSI, measurement bridge or GMM object.")
  if (identical(object$settings$cross_validate, FALSE)) return(data.frame())
  rows <- list()
  scalar <- function(x, name = NULL, default = NA_real_) {
    if (!is.null(name)) {
      if (is.null(x) || !name %in% names(x)) return(default)
      x <- x[[name]]
    }
    if (is.null(x) || length(x) != 1L) default else x
  }
  for (k in seq_along(object$cv)) {
    cv <- object$cv[[k]]
    if (is.null(cv)) next
    for (j in names(object$settings$measurement_types)) {
      info <- object$basis_metadata[[k]][[j]]
      spec <- cv$selected_basis$bridge_basis[[j]]
      family <- if (!is.null(info$bridge$basis)) info$bridge$basis else spec$type
      rows[[length(rows) + 1L]] <- data.frame(
        fold = k, bridge = j,
        basis_candidate = scalar(cv$selected$basis_candidate_ids, j, NA_integer_),
        basis_name = scalar(cv$selected$basis_candidate_names, j, NA_character_),
        bridge_family = scalar(family, default = NA_character_),
        bridge_columns = scalar(info$bridge$dimension, default = NA_integer_),
        instrument_columns = scalar(info$instrument$dimension, default = NA_integer_),
        bridge_multiplier = scalar(cv$selected$bridge_multipliers, j),
        bridge_penalty = scalar(cv$penalties$bridge, j),
        correction_multiplier = scalar(cv$selected$correction_multiplier),
        correction_penalty = scalar(cv$penalties$correction),
        bridge_loss = scalar(object$settings$cv_control$bridge_loss, default = "moment"),
        status = object$diagnostics$folds$status[k], stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @export
coef.measurement_bridge_ate <- function(object, ...) object$coefficients
#' @export
vcov.measurement_bridge_ate <- function(object, ...) object$vcov
#' @export
nobs.measurement_bridge_ate <- function(object, ...) object$n
#' @export
confint.measurement_bridge_ate <- function(object, parm, level = object$conf_level, ...) {
  if (!missing(parm) && !all(parm %in% c(1, "ATE"))) stop("Only the ATE coefficient is available.")
  .mb_scalar(level, "level", 0, 1)
  if (level <= 0 || level >= 1) stop("level must be strictly between zero and one.")
  q <- stats::qnorm((1 + level) / 2)
  matrix(object$estimate + c(-1, 1) * q * object$se, 1L,
    dimnames = list("ATE", paste0(format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), "%")))
}
#' @export
summary.measurement_bridge_ate <- function(object, ...) {
  z <- if (object$se > 0) object$estimate / object$se else NA_real_
  out <- list(call = object$call, coefficients = matrix(c(object$estimate, object$se, z,
    2 * stats::pnorm(-abs(z))), 1L, dimnames = list("ATE", c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))),
    conf_int = object$conf_int, n = object$n, benchmark = object$benchmark,
    variance_ratio = object$variance_ratio, folds = object$diagnostics$folds,
    inference = object$inference, population_model = object$population_model)
  class(out) <- "summary.measurement_bridge_ate"
  out
}
#' @export
print.measurement_bridge_ate <- function(x, digits = 4L, ...) {
  cat(if (identical(x$settings$first_stage, "linear"))
    "Joint measurement-bridge ATE (affine bridge model)\n" else
    "Joint measurement-bridge ATE (full L2 model)\n")
  cat("Estimate:", format(x$estimate, digits = digits), " SE:", format(x$se, digits = digits),
      " ", 100 * x$conf_level, "% CI: [", format(x$conf_int[1], digits = digits), ", ",
      format(x$conf_int[2], digits = digits), "]\n", sep = "")
  cat("Observations:", x$n, " Outer folds:", x$settings$n_folds, "\n")
  cat("Benchmark SE:", format(x$benchmark$se, digits = digits),
      " Variance ratio:", format(x$variance_ratio, digits = digits), "\n")
  if (any(x$diagnostics$folds$status == "benchmark_fallback")) cat("Benchmark fallbacks occurred; see diagnostics$folds.\n")
  invisible(x)
}
#' @export
print.summary.measurement_bridge_ate <- function(x, digits = 4L, ...) {
  cat("Joint measurement-bridge ATE (full L2 model)\n")
  stats::printCoefmat(x$coefficients, digits = digits)
  cat("Observations:", x$n, " Variance ratio to benchmark:", format(x$variance_ratio, digits = digits), "\n")
  print(x$folds, row.names = FALSE)
  invisible(x)
}
