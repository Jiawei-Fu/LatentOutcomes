# Arm-specific covariate regressions for the covariate bridge extension.
# Loaded by measurement_bridge_covariate.R. All dictionaries, transforms,
# singular directions, tuning decisions, and fits use the supplied rows only.

#' Controls for arm-specific outcome and projection regressions
#'
#' Built-in learners use training-fitted tensor bases and ridge regularization.
#' All tuning is confined to the indicated training rows.
#' @param n_folds Number of inner cross-validation folds.
#' @param basis_grid Named list of covariate basis specifications. Defaults to
#'   constant, linear, and bounded natural spline bases with dimensions 3 and 4.
#'   Use `list(type = "constant")` for an intercept-only candidate.
#' @param penalty_grid Nonnegative ridge multipliers. The intercept is unpenalized.
#' @param penalty_power Divide the multiplier by the arm-specific training size
#'   raised to this positive power.
#' @param learner Optional list with `fit = function(X, y)` and
#'   `predict = function(object, X)`. The response `y` is a numeric matrix.
#'   Prediction must return an aligned numeric matrix (or a vector for a single
#'   response). Projection learners must support multiple responses. Any custom
#'   tuning must use only the supplied training rows. Cannot combine with a grid.
#' @return A validated list for outcome or projection regression controls.
#' @export
measurement_bridge_regression_control <- function(
    n_folds = 3L, basis_grid = NULL,
    penalty_grid = c(0, 0.01, 0.1, 1), penalty_power = 0.5,
    learner = NULL) {
  .mb_scalar(n_folds, "Regression n_folds", 2, integer = TRUE)
  if (!is.numeric(penalty_grid) || !length(penalty_grid) ||
      anyNA(penalty_grid) || any(!is.finite(penalty_grid)) ||
      any(penalty_grid < 0) || anyDuplicated(penalty_grid))
    stop("Regression penalty_grid must contain distinct finite nonnegative multipliers.")
  .mb_scalar(penalty_power, "Regression penalty_power", 0)
  if (penalty_power <= 0) stop("Regression penalty_power must be positive.")
  if (!is.null(learner)) {
    if (!is.list(learner) || !identical(sort(names(learner)), c("fit", "predict")) ||
        !is.function(learner$fit) || !is.function(learner$predict))
      stop("Regression learner must be a list with fit and predict functions.")
    if (!is.null(basis_grid))
      stop("Regression basis_grid cannot be combined with a custom learner.")
  }
  if (is.null(basis_grid) && is.null(learner)) basis_grid <- list(
    constant = list(type = "constant"),
    linear = list(type = "poly", degree = 1L),
    bounded3 = list(type = "bounded_ns", df = 3L),
    bounded4 = list(type = "bounded_ns", df = 4L))
  if (!is.null(basis_grid)) {
    .mb_cv_named_list(basis_grid, "Regression basis_grid", nonempty = TRUE)
    for (nm in names(basis_grid)) {
      spec <- basis_grid[[nm]]
      if (is.character(spec) && length(spec) == 1L) spec <- list(type = spec)
      .mb_cv_named_list(spec, paste0("Regression basis_grid$", nm))
      if (identical(spec$type, "constant")) {
        if (!identical(names(spec), "type"))
          stop("The constant regression basis accepts only type = 'constant'.")
      } else {
        .mb_basis_spec(spec, instrument = TRUE)
        if (!is.null(spec$variable_types))
          stop("Declare regression variable types through covariate_types, not basis_grid.")
        .mbx_regression_check_spec(spec)
        if (!is.null(spec$by_variable))
          spec$by_variable <- lapply(spec$by_variable, .mb_basis_spec)
      }
      basis_grid[[nm]] <- spec
    }
  }
  list(n_folds = as.integer(n_folds), basis_grid = basis_grid,
       penalty_grid = as.numeric(penalty_grid), penalty_power = penalty_power,
       learner = learner)
}

# Validate dimension/type errors before they can be mistaken for CV failures.
.mbx_regression_check_spec <- function(spec) {
  if (!is.null(spec$type) && !spec$type %in%
      c("poly", "bounded_ns", "ns", "categorical", "indicator", "indicators"))
    stop("Unsupported regression basis type.")
  for (nm in intersect(c("df", "degree"), names(spec))) {
    value <- spec[[nm]]
    if (!is.function(value))
      .mb_basis_integer(value, 2L, paste0("Regression ", nm), if (nm == "degree") 0 else 1)
  }
  family <- if (is.null(spec$type)) "bounded_ns" else spec$type
  if (family %in% c("bounded_ns", "ns")) {
    if (!is.null(spec$degree)) stop("Regression spline bases use df, not degree.")
    if (!is.null(spec$df) && !is.function(spec$df) && spec$df < 2)
      stop("Regression spline df must be at least 2.")
  }
  if (family == "poly" && !is.null(spec$df) && !is.null(spec$degree) &&
      !is.function(spec$df) && !is.function(spec$degree) && spec$df != spec$degree + 1)
    stop("Regression polynomial df must equal degree + 1.")
  if (family %in% c("categorical", "indicator", "indicators") &&
      (!is.null(spec$df) || !is.null(spec$degree)))
    stop("Regression categorical bases do not accept df or degree.")
  if (!is.null(spec$by_variable)) {
    .mb_cv_named_list(spec$by_variable, "Regression by_variable")
    for (x in spec$by_variable) {
      x <- .mb_basis_spec(x)
      .mbx_regression_check_spec(x)
    }
  }
  invisible(NULL)
}

.mbx_regression_with_seed <- function(seed, expression) {
  if (is.null(seed)) return(force(expression))
  seed <- .mb_seed(seed)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  force(expression)
}

.mbx_regression_input <- function(X, y, Z, rows, x_types, settings, control) {
  if (!is.data.frame(X) || !nrow(X) ||
      (ncol(X) && (is.null(names(X)) || anyNA(names(X)) ||
                  any(!nzchar(names(X))) || anyDuplicated(names(X)))))
    stop("Regression X must be a data.frame with uniquely named columns.")
  n <- nrow(X)
  if (is.null(x_types) && !ncol(X)) x_types <- setNames(character(), character())
  if (!is.character(x_types) || length(x_types) != ncol(X) ||
      (length(x_types) && (is.null(names(x_types)) || anyNA(names(x_types)) ||
       anyDuplicated(names(x_types)) || !setequal(names(x_types), names(X)))) ||
      anyNA(x_types) || any(!x_types %in% c("continuous", "categorical")))
    stop("Regression x_types must name every covariate exactly once.")
  x_types <- x_types[names(X)]
  for (nm in names(X)) {
    if (x_types[[nm]] == "continuous") .mb_continuous_values(X[[nm]])
    else .mb_category_labels(X[[nm]])
  }
  if (!is.numeric(rows) || !length(rows) || anyNA(rows) ||
      any(!is.finite(rows)) || any(rows != floor(rows)) ||
      any(rows < 1 | rows > n) || anyDuplicated(rows))
    stop("Regression rows must be distinct valid observation indices.")
  rows <- as.integer(rows)
  if ((!is.numeric(Z) && !is.logical(Z)) || length(Z) != n ||
      anyNA(Z) || any(!Z %in% c(0, 1)))
    stop("Regression treatment must contain one 0/1 value per row.")
  if (is.numeric(y) && is.null(dim(y))) y <- matrix(y, ncol = 1L)
  if (!is.matrix(y) || !is.numeric(y) || nrow(y) != n ||
      !ncol(y) || any(!is.finite(y[rows, , drop = FALSE])))
    stop("Regression response must be a numeric matrix or vector, finite on training rows.")
  if (is.null(colnames(y))) colnames(y) <- paste0("response", seq_len(ncol(y)))
  if (anyNA(colnames(y)) || any(!nzchar(colnames(y))) || anyDuplicated(colnames(y)))
    stop("Regression response names must be nonmissing and unique.")
  if (any(tabulate(as.integer(Z[rows]) + 1L, nbins = 2L) == 0L))
    stop("Regression training rows must contain both treatment arms.")
  settings <- .mb_control(settings, measurement_bridge_regression_control,
                          "regression_control")
  .mb_basis_control(control)
  .mb_solver_tolerances(control$rank_tol, control$max_condition)
  for (spec in settings$basis_grid) {
    if (identical(spec$type, "constant")) next
    if (length(setdiff(names(spec$by_variable), names(X))))
      stop("Unknown covariate in regression basis by_variable.")
    common <- spec[intersect(names(spec), c("type", "df", "degree"))]
    for (nm in names(X)) {
      if (x_types[[nm]] == "continuous") {
        override <- spec$by_variable[[nm]]
        local <- if (is.null(override)) common else .mb_basis_merge_spec(common, override)
        if (!is.null(local$type) && !local$type %in% c("poly", "ns", "bounded_ns"))
          stop("Continuous regression covariates require continuous basis specifications.")
        .mbx_regression_check_spec(local)
      } else if (!is.null(spec$by_variable[[nm]])) {
        local <- spec$by_variable[[nm]]
        if ((!is.null(local$type) && !local$type %in% c("categorical", "indicator", "indicators")) ||
            !is.null(local$df) || !is.null(local$degree))
          stop("Categorical regression covariates require their full indicator basis.")
      }
    }
  }
  list(X = X, y = y, Z = as.integer(Z), rows = rows,
       x_types = x_types, settings = settings)
}

.mbx_regression_basis_fit <- function(X, x_types, spec, control) {
  if (!ncol(X) || identical(spec$type, "constant"))
    return(list(X = matrix(1, nrow(X), 1L, dimnames = list(NULL, "constant")),
                info = list(kind = "regression_constant", variables = names(X),
                            dimension = 1L, training_n = nrow(X))))
  .mb_instrument_fit(X, x_types, spec = spec, control = control)
}

.mbx_regression_basis_predict <- function(basis, X) {
  if (identical(basis$info$kind, "regression_constant"))
    return(matrix(1, nrow(X), 1L, dimnames = list(NULL, "constant")))
  .mb_instrument_predict(basis, X)
}

.mbx_regression_prediction_matrix <- function(value, n, q, names) {
  if (q == 1L && is.numeric(value) && is.null(dim(value))) value <- matrix(value, ncol = 1L)
  if (!is.matrix(value) || !is.numeric(value) ||
      !identical(dim(value), c(as.integer(n), as.integer(q))) || any(!is.finite(value)))
    stop("Regression predictions must be a finite numeric matrix with one row per observation and one column per response.")
  colnames(value) <- names
  value
}

.mbx_regression_model_fit <- function(X, y, x_types, spec, multiplier,
                                     settings, control, seed) {
  if (!is.null(settings$learner)) {
    model <- .mbx_regression_with_seed(seed, settings$learner$fit(X, y))
    return(list(kind = "custom", object = model, learner = settings$learner,
                response_names = colnames(y), n_response = ncol(y),
                variables = names(X), training_n = nrow(X), dimension = NA_integer_,
                rank = NA_integer_, penalty = NA_real_, prediction_seed = seed))
  }
  basis <- .mbx_regression_basis_fit(X, x_types, spec, control)
  B <- basis$X
  center <- colMeans(B)
  y_mean <- colMeans(y)
  B_centered <- sweep(B, 2L, center)
  y_centered <- sweep(y, 2L, y_mean)
  penalty <- multiplier / nrow(X)^settings$penalty_power
  # Centering removes the intercept direction. SVD gives an orthonormal
  # parameterization of observed directions without arbitrary column deletion.
  # Unlike a bridge identification problem, redundant regression coordinates
  # do not invalidate fitted means; their coefficients are set to zero.
  sv <- svd(B_centered, nu = 0L, nv = min(dim(B_centered)))
  retained <- if (length(sv$d) && max(sv$d) > 0)
    which(sv$d > control$rank_tol * max(sv$d)) else integer()
  coefficient <- matrix(0, ncol(B), ncol(y))
  solved <- NULL
  if (length(retained)) {
    rotation <- sv$v[, retained, drop = FALSE]
    design <- B_centered %*% rotation
    normal <- crossprod(design) / nrow(X) + diag(penalty, length(retained))
    rhs <- crossprod(design, y_centered) / nrow(X)
    solved <- .mb_solver_spd(normal, rhs, "Covariate regression normal system",
                             control$rank_tol, control$max_condition)
    coefficient <- rotation %*% solved$solution
  }
  list(kind = "basis", basis = basis, coefficient = coefficient,
       center = center, intercept = y_mean,
       response_names = colnames(y), n_response = ncol(y), variables = names(X),
       training_n = nrow(X), dimension = ncol(B), rank = length(retained) + 1L,
       penalty = penalty, diagnostics = if (is.null(solved))
         list(condition = 1, relative_normal_residual = 0) else solved[c("condition", "relative_normal_residual")])
}

.mbx_regression_model_predict <- function(model, X) {
  if (!is.data.frame(X) || length(names(X)) != length(model$variables) ||
      !setequal(names(X), model$variables))
    stop("Prediction covariates must match the fitted regression columns.")
  X <- X[, model$variables, drop = FALSE]
  if (identical(model$kind, "custom")) {
    value <- .mbx_regression_with_seed(model$prediction_seed,
                                       model$learner$predict(model$object, X))
  } else {
    B <- .mbx_regression_basis_predict(model$basis, X)
    value <- sweep(sweep(B, 2L, model$center) %*% model$coefficient,
                   2L, model$intercept, "+")
  }
  .mbx_regression_prediction_matrix(value, nrow(X), model$n_response, model$response_names)
}

.mbx_multi_regression_fit <- function(X, y, Z, rows, x_types, settings,
                                      control, seed, tune = TRUE, selected = NULL, cluster = NULL) {
  if (!is.logical(tune) || length(tune) != 1L || is.na(tune))
    stop("Regression tune must be TRUE or FALSE.")
  seed <- .mb_seed(seed)
  input <- .mbx_regression_input(X, y, Z, rows, x_types, settings, control)
  X <- input$X; y <- input$y; Z <- input$Z; rows <- input$rows
  x_types <- input$x_types; settings <- input$settings
  custom <- !is.null(settings$learner)
  if (custom) {
    grid <- list(custom = list(type = "custom"))
    multipliers <- 0
  } else {
    grid <- settings$basis_grid
    multipliers <- settings$penalty_grid
  }
  candidates <- expand.grid(basis_index = seq_along(grid),
                             penalty_index = seq_along(multipliers), KEEP.OUT.ATTRS = FALSE)
  candidates$basis_name <- names(grid)[candidates$basis_index]
  candidates$multiplier <- multipliers[candidates$penalty_index]
  if (!is.null(selected)) {
    if (!is.data.frame(selected) || !all(c("arm", "basis_name", "multiplier") %in% names(selected)) ||
        nrow(selected) != 2L || !setequal(selected$arm, 0:1) ||
        any(!selected$basis_name %in% names(grid)) ||
        any(!is.finite(selected$multiplier)) || any(selected$multiplier < 0))
      stop("Selected regression settings must contain one valid basis/multiplier row for each arm.")
  }
  models <- setNames(vector("list", 2L), c("mu0", "mu1"))
  chosen <- records <- summaries <- vector("list", 2L)
  fold_records <- setNames(vector("list", 2L), c("mu0", "mu1"))
  for (arm in 0:1) {
    ai <- arm + 1L
    arm_rows <- rows[Z[rows] == arm]
    arm_seed <- .mb_seed(seed, 100000L * ai)
    do_cv <- tune && is.null(selected) && !custom && nrow(candidates) > 1L
    if (do_cv) {
      if (length(arm_rows) < settings$n_folds)
        stop("Each arm needs at least regression_control$n_folds observations for regression CV.")
      folds <- .nsi_folds(length(arm_rows), settings$n_folds, arm_seed,
        cluster = cluster[arm_rows])
      fold_records[[ai]] <- data.frame(row = arm_rows, fold = folds)
      arm_records <- vector("list", nrow(candidates) * settings$n_folds)
      at <- 0L
      for (k in seq_len(settings$n_folds)) {
        tr <- arm_rows[folds != k]; va <- arm_rows[folds == k]
        for (c in seq_len(nrow(candidates))) {
          at <- at + 1L
          config <- candidates[c, ]
          warnings <- character()
          result <- tryCatch(withCallingHandlers({
            model <- .mbx_regression_model_fit(X[tr, , drop = FALSE], y[tr, , drop = FALSE],
              x_types, grid[[config$basis_index]], config$multiplier, settings, control,
              .mb_seed(arm_seed, 1000L * k + c))
            prediction <- .mbx_regression_model_predict(model, X[va, , drop = FALSE])
            loss <- mean(rowSums((prediction - y[va, , drop = FALSE])^2))
            if (!is.finite(loss)) stop("Regression validation loss is nonfinite.")
            list(loss = loss, dimension = model$dimension, rank = model$rank)
          }, warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
          }), error = function(e) e)
          failed <- inherits(result, "error")
          arm_records[[at]] <- data.frame(arm = arm, fold = k, candidate = c,
            basis_name = config$basis_name, multiplier = config$multiplier,
            penalty = config$multiplier / length(tr)^settings$penalty_power,
            n_train = length(tr), n_valid = length(va),
            loss = if (failed) NA_real_ else result$loss,
            dimension = if (failed) NA_integer_ else result$dimension,
            rank = if (failed) NA_integer_ else result$rank,
            status = if (failed) "error" else "ok",
            message = if (failed) conditionMessage(result) else "",
            warnings = paste(unique(warnings), collapse = " | "), stringsAsFactors = FALSE)
        }
      }
      rec <- do.call(rbind, arm_records)
      summary <- do.call(rbind, lapply(seq_len(nrow(candidates)), function(c) {
        rr <- rec[rec$candidate == c, ]
        valid <- nrow(rr) == settings$n_folds && all(rr$status == "ok") && all(is.finite(rr$loss))
        data.frame(arm = arm, candidate = c, basis_name = candidates$basis_name[c],
          multiplier = candidates$multiplier[c], valid = valid,
          loss = if (valid) stats::weighted.mean(rr$loss, rr$n_valid) else Inf,
          failed_folds = sum(rr$status != "ok"), stringsAsFactors = FALSE)
      }))
      records[[ai]] <- rec; summaries[[ai]] <- summary
      if (!any(summary$valid))
        .mb_cv_error(paste0("No regression candidate succeeded in every inner fold for arm ", arm, "."),
                      list(records = rec, summary = summary, folds = fold_records[[ai]]))
      pick <- which.min(summary$loss)
      config <- candidates[pick, ]
      cv_loss <- summary$loss[pick]
    } else {
      if (is.null(selected)) config <- candidates[1L, ] else {
        ss <- selected[selected$arm == arm, ]
        config <- data.frame(basis_index = match(ss$basis_name, names(grid)),
          basis_name = ss$basis_name, multiplier = ss$multiplier, stringsAsFactors = FALSE)
      }
      cv_loss <- NA_real_
    }
    model <- .mbx_regression_model_fit(X[arm_rows, , drop = FALSE], y[arm_rows, , drop = FALSE],
      x_types, grid[[config$basis_index]], config$multiplier, settings, control,
      .mb_seed(arm_seed, 90000L))
    model$training_indices <- arm_rows
    models[[ai]] <- model
    chosen[[ai]] <- data.frame(arm = arm, basis_name = config$basis_name,
      multiplier = config$multiplier, penalty = model$penalty, n_train = length(arm_rows),
      dimension = model$dimension, rank = model$rank, cv_loss = cv_loss,
      selection = if (!is.null(selected)) "reused" else if (do_cv) "cv" else "fixed",
      stringsAsFactors = FALSE)
  }
  list(models = models, selected = do.call(rbind, chosen),
       cv = list(records = if (all(vapply(records, is.null, logical(1L)))) data.frame() else do.call(rbind, records),
                 summary = if (all(vapply(summaries, is.null, logical(1L)))) data.frame() else do.call(rbind, summaries),
                 folds = fold_records),
       training_indices = rows, response_names = colnames(y), n_response = ncol(y),
       variables = names(X), x_types = x_types, settings = settings,
       custom_learner = custom)
}

.mbx_multi_regression_predict <- function(fit, X) {
  if (!is.list(fit) || length(fit$models) != 2L || is.null(fit$n_response))
    stop("Invalid fitted arm-regression object.")
  if (!is.data.frame(X)) stop("Regression prediction X must be a data.frame.")
  out <- array(0, dim = c(nrow(X), fit$n_response, 2L),
               dimnames = list(NULL, fit$response_names, c("mu0", "mu1")))
  for (a in seq_len(2L)) out[, , a] <- .mbx_regression_model_predict(fit$models[[a]], X)
  out
}

.mbx_regression_fit <- function(X, y, Z, rows, x_types, settings,
                                control, seed, tune = TRUE, selected = NULL, cluster = NULL) {
  if ((!is.null(dim(y)) && (!is.matrix(y) || ncol(y) != 1L)) ||
      (!is.numeric(y))) stop("Scalar arm regressions require a numeric vector or one-column matrix.")
  .mbx_multi_regression_fit(X, y, Z, rows, x_types, settings, control, seed,
                            tune = tune, selected = selected, cluster = cluster)
}

.mbx_regression_predict <- function(fit, X) {
  if (!identical(fit$n_response, 1L)) stop("Use the multi-response prediction helper for multiple responses.")
  out <- .mbx_multi_regression_predict(fit, X)
  matrix(out, nrow = nrow(X), ncol = 2L, dimnames = list(NULL, c("mu0", "mu1")))
}
