# Training-only stagewise CV. Loaded by measurement_bridge.R.

#' Training-only cross-validation settings
#'
#' Configure nested bridge and joint correction selection.
#'
#' @param n_folds Number of inner folds.
#' @param bridge_grid Distinct nonnegative bridge-penalty multipliers. Saturated
#'   categorical bridges always use zero bridge penalty.
#' @param correction_grid Distinct nonnegative joint-penalty multipliers.
#' @param include_zero Include an explicit zero-correction candidate.
#' @param validation_ridge Positive prespecified ridge for the shared validation metric.
#' @param basis_grid Optional named list of configurations, each with
#'   `bridge_basis` and/or `instrument_basis`; see [measurement_bridge_basis_grid()].
#' @param validation_instrument_basis Shared, training-fitted validation critic.
#'   Required with a basis grid or U-statistic loss; prevents comparing candidates
#'   using different sets of tested moments.
#' @param bridge_loss `"moment"` uses a squared validation moment;
#'   `"u_statistic"` removes its diagonal sampling-noise term. Negative U-statistic
#'   losses are retained. Tuning losses do not estimate selected-model performance.
#' @return A validated list accepted as `cv_control`.
#' @details Multipliers are divided by the actual training size raised to
#'   `control$penalty_power`. Selection occurs within each outer training fold.
#'   A candidate must succeed on every inner fold. Exact ties favor input order.
#'   Prediction-time support failures are errors, not tuning decisions.
#' @export
measurement_bridge_cv_control <- function(
    n_folds = 3L, bridge_grid = c(0, 0.01, 0.1, 1),
    correction_grid = c(0, 0.01, 0.1, 1), include_zero = TRUE,
    validation_ridge = 1e-8, basis_grid = NULL,
    validation_instrument_basis = NULL,
    bridge_loss = c("moment", "u_statistic")) {
  .mb_scalar(n_folds, "CV n_folds", 2, integer = TRUE)
  for (nm in c("bridge_grid", "correction_grid")) {
    x <- get(nm)
    if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0) || anyDuplicated(x))
      stop(nm, " must be distinct finite nonnegative multipliers.")
  }
  if (!is.logical(include_zero) || length(include_zero) != 1L || is.na(include_zero))
    stop("include_zero must be TRUE or FALSE.")
  .mb_scalar(validation_ridge, "validation_ridge", .Machine$double.eps)
  bridge_loss <- match.arg(bridge_loss)
  .mb_cv_check_grid(basis_grid)
  if ((!is.null(basis_grid) || bridge_loss == "u_statistic") &&
      is.null(validation_instrument_basis))
    stop("An explicit validation_instrument_basis is required for basis selection or u_statistic loss.")
  if (!is.null(validation_instrument_basis)) {
    .mb_cv_named_list(validation_instrument_basis, "validation_instrument_basis")
    .mb_cv_no_type_changes(validation_instrument_basis, "validation_instrument_basis")
  }
  list(n_folds = as.integer(n_folds), bridge_grid = bridge_grid,
       correction_grid = correction_grid, include_zero = include_zero,
       validation_ridge = validation_ridge, basis_grid = basis_grid,
       validation_instrument_basis = validation_instrument_basis,
       bridge_loss = bridge_loss)
}

#' Construct a grid of bridge and instrument bases
#'
#' Build a Cartesian grid of continuous basis dimensions. Categorical bridges
#' retain their full category indicators in every candidate.
#'
#' @param bridge_df,instrument_df Vectors of integer basis dimensions, including
#'   the constant direction. Tensor products and categorical interactions increase
#'   the actual instrument dimension.
#' @param bridge_type,instrument_type Basis families: `"bounded_ns"`, `"ns"`,
#'   or `"poly"`.
#' @param include_linear Add a degree-one polynomial candidate.
#' @return A named list for `basis_grid` in a CV control object.
#' @export
measurement_bridge_basis_grid <- function(
    bridge_df = c(3L, 4L, 6L), instrument_df = c(4L, 6L, 8L),
    bridge_type = "bounded_ns", instrument_type = "bounded_ns",
    include_linear = FALSE) {
  for (nm in c("bridge_type", "instrument_type")) {
    x <- get(nm)
    if (!is.character(x) || length(x) != 1L || is.na(x) ||
        !x %in% c("bounded_ns", "ns", "poly"))
      stop(nm, " must be 'bounded_ns', 'ns', or 'poly'.")
  }
  for (nm in c("bridge_df", "instrument_df")) {
    x <- get(nm); family <- if (nm == "bridge_df") bridge_type else instrument_type
    minimum <- if (family == "poly") 1 else 2
    if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) ||
        any(x < minimum) || any(x != floor(x)) || anyDuplicated(x))
      stop(nm, " must contain distinct finite integer dimensions >= ", minimum, ".")
  }
  if (!is.logical(include_linear) || length(include_linear) != 1L || is.na(include_linear))
    stop("include_linear must be TRUE or FALSE.")
  grid <- expand.grid(bridge_df = bridge_df, instrument_df = instrument_df)
  out <- lapply(seq_len(nrow(grid)), function(i) list(
    bridge_basis = list(type = bridge_type, df = as.integer(grid$bridge_df[i])),
    instrument_basis = list(type = instrument_type, df = as.integer(grid$instrument_df[i]))))
  names(out) <- paste0(bridge_type, "_p", grid$bridge_df, "__", instrument_type, "_b", grid$instrument_df)
  if (include_linear) out$linear <- list(
    bridge_basis = list(type = "poly", degree = 1L),
    instrument_basis = list(type = "poly", degree = 1L))
  out
}

.mb_cv_named_list <- function(x, label, nonempty = FALSE) {
  if (!is.list(x) || (nonempty && !length(x)) || (length(x) &&
      (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop(label, " must be ", if (nonempty) "a nonempty" else "a", " named list.")
  invisible(NULL)
}

.mb_cv_no_type_changes <- function(x, label) {
  if (!is.list(x)) return(invisible(NULL))
  if ("variable_types" %in% names(x))
    stop(label, " must not contain variable_types; declare types in the top-level instrument_basis.")
  for (v in x) if (is.list(v)) .mb_cv_no_type_changes(v, label)
  invisible(NULL)
}

.mb_cv_check_grid <- function(grid) {
  if (is.null(grid)) return(invisible(NULL))
  .mb_cv_named_list(grid, "basis_grid", TRUE)
  for (name in names(grid)) {
    x <- grid[[name]]
    .mb_cv_named_list(x, paste0("basis_grid$", name), TRUE)
    if (length(setdiff(names(x), c("bridge_basis", "instrument_basis"))))
      stop("Each basis_grid configuration may contain only bridge_basis and instrument_basis.")
    for (field in names(x)) if (!is.null(x[[field]])) {
      .mb_cv_named_list(x[[field]], paste0("basis_grid$", name, "$", field))
      .mb_cv_no_type_changes(x[[field]], paste0("basis_grid$", name, "$", field))
    }
  }
  invisible(NULL)
}

.mb_cv_spec_top <- function(spec, d, instrument = FALSE) {
  if (is.null(spec)) return(invisible(NULL))
  .mb_cv_named_list(spec, "CV basis specification")
  fields <- if (instrument) c("type", "df", "degree", "by_variable", "by_bridge", "variable_types") else
    c("type", "df", "degree")
  if (length(spec) && !any(names(spec) %in% fields)) {
    if (length(setdiff(names(spec), d$auxiliary)))
      stop("Unknown auxiliary name in CV basis specification: ", paste(setdiff(names(spec), d$auxiliary), collapse = ", "))
    for (x in spec) if (!is.null(x)) .mb_cv_named_list(x, "Per-auxiliary CV basis specification")
  } else if (length(setdiff(names(spec), fields)))
    stop("Unknown CV basis setting(s): ", paste(setdiff(names(spec), fields), collapse = ", "))
  invisible(NULL)
}

.mb_cv_resolve_bridge <- function(d, spec, control, common_continuous = FALSE) {
  .mb_cv_spec_top(spec, d)
  common <- !is.null(spec) && length(spec) && any(names(spec) %in% c("type", "df", "degree"))
  family <- if (common && is.null(spec$type)) "bounded_ns" else if (common) spec$type else NULL
  skip_categories <- common_continuous && common && family %in% c("bounded_ns", "ns", "poly")
  if (common) {
    .mb_basis_spec(spec)
    # Check common continuous options even when every auxiliary is categorical.
    if (skip_categories) {
      if (family != "poly" && !is.null(spec$degree)) stop("Spline degree is fixed; use df.")
      if (!is.null(spec$df) && !is.function(spec$df))
        .mb_scalar(spec$df, "basis df", if (family == "poly") 1 else 2, control$max_basis, TRUE)
      if (!is.null(spec$degree) && !is.function(spec$degree))
        .mb_scalar(spec$degree, "polynomial degree", 0, control$max_basis - 1, TRUE)
      if (family == "poly" && is.numeric(spec$df) && is.numeric(spec$degree) && spec$df != spec$degree + 1)
        stop("Polynomial df must equal degree + 1.")
    }
  }
  stats::setNames(lapply(d$auxiliary, function(j) {
    default <- if (d$types[[j]] == "categorical") list(type = "categorical") else list(type = "bounded_ns", df = 4L)
    if (skip_categories && d$types[[j]] == "categorical") default else .mb_spec(spec, j, default)
  }), d$auxiliary)
}

.mb_cv_resolve_instrument <- function(d, spec) {
  .mb_check_basis_names(spec, d, TRUE)
  .mb_cv_spec_top(spec, d, TRUE)
  stats::setNames(lapply(d$auxiliary, function(j)
    .mb_spec(spec, j, list(type = "bounded_ns", df = 5L), TRUE)), d$auxiliary)
}

.mb_cv_configurations <- function(d, bridge_basis, instrument_basis, control, settings) {
  grid <- settings$basis_grid
  if (is.null(grid)) grid <- list(base = list(bridge_basis = NULL, instrument_basis = NULL))
  stats::setNames(lapply(grid, function(x) {
    p <- if (is.null(x$bridge_basis)) bridge_basis else x$bridge_basis
    b <- if (is.null(x$instrument_basis)) instrument_basis else x$instrument_basis
    list(bridge_basis = .mb_cv_resolve_bridge(d, p, control, !is.null(x$bridge_basis)),
         instrument_basis = .mb_cv_resolve_instrument(d, b))
  }), names(grid))
}

# Called before the outer fold loop so malformed candidate settings never
# become numerical-fit failures that can silently invoke benchmark fallback.
.mb_check_cv_specs <- function(d, bridge_basis, instrument_basis, control, settings) {
  .mb_cv_check_grid(settings$basis_grid)
  if (is.null(settings$basis_grid) && is.null(settings$validation_instrument_basis) &&
      settings$bridge_loss == "moment") return(invisible(NULL))
  if (is.null(settings$validation_instrument_basis))
    stop("An explicit validation_instrument_basis is required for basis selection or u_statistic loss.")
  .mb_cv_no_type_changes(settings$validation_instrument_basis, "validation_instrument_basis")
  configs <- .mb_cv_configurations(d, bridge_basis, instrument_basis, control, settings)
  grid <- settings$basis_grid
  if (is.null(grid)) grid <- list(base = list())
  for (i in seq_along(configs)) {
    raw_b <- if (is.null(grid[[i]]$instrument_basis)) instrument_basis else grid[[i]]$instrument_basis
    .mb_check_specs(d, configs[[i]]$bridge_basis, raw_b, control)
    .mb_check_specs(d, configs[[i]]$bridge_basis, configs[[i]]$instrument_basis, control)
  }
  critic <- .mb_cv_resolve_instrument(d, settings$validation_instrument_basis)
  .mb_check_specs(d, .mb_cv_resolve_bridge(d, bridge_basis, control), settings$validation_instrument_basis, control)
  .mb_check_specs(d, .mb_cv_resolve_bridge(d, bridge_basis, control), critic, control)
  invisible(NULL)
}

# The whitening Gram is fitted on the inner training sample. Conditional on
# that sample, the U statistic estimates the squared population moment norm.
# Negative U statistics are valid and must not be truncated at zero.
.mb_cv_moment_loss <- function(B, residual, chol, loss = c("moment", "u_statistic")) {
  loss <- match.arg(loss)
  if (!is.matrix(B) || !is.numeric(B) || !is.numeric(residual) || nrow(B) != length(residual) ||
      !nrow(B) || any(!is.finite(B)) || any(!is.finite(residual)) || !is.matrix(chol) ||
      !is.numeric(chol) || !identical(dim(chol), c(ncol(B), ncol(B))) || any(!is.finite(chol)))
    stop("Invalid validation moment inputs.")
  n <- nrow(B)
  if (loss == "u_statistic" && n < 2L) stop("u_statistic loss needs at least two inner validation observations.")
  transformed <- t(forwardsolve(t(chol), t(B))) * residual
  sums <- colSums(transformed)
  diagonal <- sum(transformed^2)
  moment <- sum((sums / n)^2)
  value <- if (loss == "moment") moment else (sum(sums^2) - diagonal) / (n * (n - 1))
  if (any(!is.finite(c(value, moment, diagonal)))) stop("Nonfinite bridge validation loss.")
  list(value = value, moment_loss = moment, diagonal_sum = diagonal, n_valid = n)
}

.mb_cv_error <- function(message, cv) {
  stop(structure(list(message = message, call = NULL, cv = cv),
                 class = c("measurement_bridge_cv_error", "error", "condition")))
}

.mb_cv_pick <- function(records, candidates, n_folds) {
  tab <- do.call(rbind, lapply(seq_along(candidates), function(i) {
    z <- records[records$candidate == i, , drop = FALSE]
    valid <- nrow(z) == n_folds && all(z$status == "ok") && all(is.finite(z$loss))
    data.frame(candidate = i, multiplier = candidates[i], valid = valid,
      loss = if (valid) stats::weighted.mean(z$loss, z$n_valid) else Inf,
      failed_folds = sum(z$status != "ok"), stringsAsFactors = FALSE)
  }))
  list(index = if (any(tab$valid)) which.min(tab$loss) else NA_integer_, summary = tab)
}

.mb_tune <- function(d, rows, assignment_prob, bridge_basis, instrument_basis,
                     control, settings, seed) {
  if (!is.null(settings$basis_grid) || !is.null(settings$validation_instrument_basis) ||
      identical(settings$bridge_loss, "u_statistic"))
    return(.mb_tune_basis(d, rows, assignment_prob, bridge_basis, instrument_basis,
                          control, settings, seed))
  folds <- .mb_folds(length(rows), settings$n_folds, seed)
  K <- max(folds); J <- length(d$auxiliary)
  cache <- vector("list", K)
  records <- list(); summaries <- list(); record_index <- 0L
  selected <- setNames(numeric(J), d$auxiliary)
  chosen_index <- setNames(integer(J), d$auxiliary)
  grids <- setNames(lapply(d$auxiliary, function(j)
    if (d$types[[j]] == "categorical") 0 else settings$bridge_grid), d$auxiliary)
  add_record <- function(stage, bridge, candidate, multiplier, k, nt, nv, ans) {
    failed <- inherits(ans, "error")
    record_index <<- record_index + 1L
    records[[record_index]] <<- data.frame(stage = stage, bridge = bridge,
      candidate = candidate, multiplier = multiplier, inner_fold = k,
      n_train = nt, n_valid = nv, loss = if (failed) NA_real_ else as.numeric(ans),
      centered_variance = if (!failed && !is.null(attr(ans, "centered_variance"))) attr(ans, "centered_variance") else NA_real_,
      mean_correction = if (!failed && !is.null(attr(ans, "mean_correction"))) attr(ans, "mean_correction") else NA_real_,
      status = if (failed) "failed" else "ok",
      error = if (failed) conditionMessage(ans) else "", stringsAsFactors = FALSE)
  }
  partial <- function() list(results = if (length(records)) do.call(rbind, records) else data.frame(),
    summary = summaries, inner_fold_id = folds, outer_train_indices = rows,
    selected = list(bridge_multipliers = selected))
  for (k in seq_len(K)) {
    tr <- rows[folds != k]; va <- rows[folds == k]
    initial <- tryCatch({
      mu <- .mb_mu(d, tr)
      prepared <- .mb_prepare(d, tr, bridge_basis, instrument_basis, control)
      list(mu = mu, prepared = prepared)
    }, error = function(e) e)
    cache[[k]] <- list(train = tr, valid = va, initial = initial,
      bridge_fits = setNames(vector("list", J), d$auxiliary),
      validation = setNames(vector("list", J), d$auxiliary))
    for (j in d$auxiliary) {
      candidates <- grids[[j]]
      val <- if (inherits(initial, "error")) initial else tryCatch({
        x <- initial$prepared[[j]]
        P <- .mb_basis_predict(x$p_basis, d$Y[[j]][va])
        B <- .mb_instrument_predict(x$b_basis, d$W[[j]][va, , drop = FALSE])
        G <- crossprod(B) / length(va) + diag(settings$validation_ridge, ncol(B))
        list(P = P, B = B, chol = chol(G))
      }, error = function(e) e)
      cache[[k]]$validation[[j]] <- val
      models <- vector("list", length(candidates))
      for (l in seq_along(candidates)) {
        ans <- tryCatch({
          if (inherits(initial, "error")) stop(initial)
          if (inherits(val, "error")) stop(val)
          x <- initial$prepared[[j]]
          x$fit <- .mb_bridge_fit(x$y_ref, x$p_basis$X, x$b_basis$X,
            penalty = candidates[l] / length(tr)^control$penalty_power,
            critic_penalty = control$critic_penalty, rank_tol = control$rank_tol,
            max_condition = control$max_condition)
          x$y_ref <- NULL
          models[[l]] <- x
          residual <- d$Y[[1L]][va] - drop(val$P %*% x$fit$theta)
          moment <- drop(crossprod(val$B, residual) / length(va))
          transformed <- forwardsolve(t(val$chol), moment)
          loss <- sum(transformed^2)
          if (!is.finite(loss)) stop("Nonfinite bridge validation loss.")
          loss
        }, error = function(e) e)
        add_record("bridge", j, l, candidates[l], k, length(tr), length(va), ans)
      }
      cache[[k]]$bridge_fits[[j]] <- models
    }
  }
  for (j in d$auxiliary) {
    table <- do.call(rbind, records)
    pick <- .mb_cv_pick(table[table$stage == "bridge" & table$bridge == j, ], grids[[j]], K)
    summaries[[j]] <- pick$summary
    if (is.na(pick$index)) {
      errors <- unique(table$error[table$bridge == j & table$status == "failed"])
      .mb_cv_error(paste0("No valid bridge CV candidate for ", j, ": ", paste(errors, collapse = " | ")), partial())
    }
    chosen_index[[j]] <- pick$index
    selected[[j]] <- grids[[j]][pick$index]
  }
  candidates <- c(settings$correction_grid, if (settings$include_zero) Inf)
  for (k in seq_len(K)) {
    x <- cache[[k]]; tr <- x$train; va <- x$valid
    mu <- x$initial$mu
    a_tr <- d$Z[tr] / assignment_prob - (1 - d$Z[tr]) / (1 - assignment_prob)
    a_va <- d$Z[va] / assignment_prob - (1 - d$Z[va]) / (1 - assignment_prob)
    psi_tr <- a_tr * (d$Y[[1L]][tr] - mu[d$Z[tr] + 1L])
    psi_va <- a_va * (d$Y[[1L]][va] - mu[d$Z[va] + 1L])
    bridges <- setNames(lapply(d$auxiliary, function(j) x$bridge_fits[[j]][[chosen_index[[j]]]]), d$auxiliary)
    for (l in seq_along(candidates)) {
      ans <- tryCatch({
        score <- psi_va
        if (is.finite(candidates[l])) {
          joint <- .mb_joint(bridges, psi_tr, candidates[l] / length(tr)^control$penalty_power, control)
          for (j in d$auxiliary) {
            val <- x$validation[[j]]
            u <- d$Y[[1L]][va] - drop(val$P %*% bridges[[j]]$fit$theta)
            score <- score + drop(val$B %*% joint$beta[[j]]) * u
          }
        }
        loss <- mean(score^2)
        if (!is.finite(loss)) stop("Nonfinite correction validation loss.")
        structure(loss, centered_variance = mean((score - mean(score))^2),
                  mean_correction = mean(score - psi_va))
      }, error = function(e) e)
      add_record("correction", "joint", l, candidates[l], k, length(tr), length(va), ans)
    }
  }
  table <- do.call(rbind, records)
  pick <- .mb_cv_pick(table[table$stage == "correction", ], candidates, K)
  summaries$joint <- pick$summary
  if (is.na(pick$index)) .mb_cv_error("No valid joint correction CV candidate.", partial())
  multiplier <- candidates[pick$index]
  list(results = table, summary = summaries,
       selected = list(bridge_multipliers = selected, correction_multiplier = multiplier,
                       zero_correction = is.infinite(multiplier)),
       penalties = list(bridge = selected / length(rows)^control$penalty_power,
                        correction = multiplier / length(rows)^control$penalty_power),
       inner_fold_id = folds, outer_train_indices = rows,
       training_indices = lapply(cache, function(x) x$train),
       validation_indices = lapply(cache, function(x) x$valid),
       basis_metadata = lapply(cache, function(x) lapply(x$initial$prepared,
         function(b) list(bridge = b$p_basis$info, instrument = b$b_basis$info))),
       validation_ridge = settings$validation_ridge)
}

# Joint selection of each bridge's representation and regularization. All
# representations use the same inner folds and a common, training-fitted critic.
# After bridge selection, correction tuning keeps the original score-MSE loss.
.mb_tune_basis <- function(d, rows, assignment_prob, bridge_basis, instrument_basis,
                           control, settings, seed) {
  folds <- .mb_folds(length(rows), settings$n_folds, seed)
  K <- max(folds); J <- length(d$auxiliary)
  configs <- .mb_cv_configurations(d, bridge_basis, instrument_basis, control, settings)
  critic_specs <- .mb_cv_resolve_instrument(d, settings$validation_instrument_basis)
  candidate_tables <- stats::setNames(lapply(d$auxiliary, function(j) {
    grid <- if (d$types[[j]] == "categorical") 0 else settings$bridge_grid
    tab <- expand.grid(multiplier_index = seq_along(grid), basis_candidate = seq_along(configs))
    tab$candidate <- seq_len(nrow(tab)); tab$multiplier <- grid[tab$multiplier_index]
    tab$basis_name <- names(configs)[tab$basis_candidate]
    tab$bridge_basis_spec <- I(lapply(tab$basis_candidate, function(i) configs[[i]]$bridge_basis[[j]]))
    tab$instrument_basis_spec <- I(lapply(tab$basis_candidate, function(i) configs[[i]]$instrument_basis[[j]]))
    tab
  }), d$auxiliary)
  records <- list(); summaries <- list(); cache <- vector("list", K)
  validation_metadata <- candidate_metadata <- vector("list", K)
  selected <- stats::setNames(rep(NA_real_, J), d$auxiliary)
  chosen_index <- chosen_config <- stats::setNames(rep(NA_integer_, J), d$auxiliary)
  selected_specs <- list(bridge_basis = stats::setNames(vector("list", J), d$auxiliary),
                         instrument_basis = stats::setNames(vector("list", J), d$auxiliary))

  add_record <- function(stage, j, candidate, multiplier, k, nt, nv, ans,
                         configuration = NA_integer_, p_spec = NULL, b_spec = NULL,
                         dimensions = c(NA_integer_, NA_integer_, NA_integer_)) {
    failed <- inherits(ans, "error")
    rec <- data.frame(stage = stage, bridge = j, candidate = candidate,
      multiplier = multiplier, basis_candidate = configuration,
      basis_name = if (is.na(configuration)) NA_character_ else names(configs)[configuration],
      inner_fold = k, n_train = nt, n_valid = nv,
      bridge_dimension = as.integer(dimensions[1L]), instrument_dimension = as.integer(dimensions[2L]),
      validation_dimension = as.integer(dimensions[3L]),
      loss = if (failed) NA_real_ else ans$value,
      loss_type = if (stage == "bridge") settings$bridge_loss else "score_mse",
      moment_loss = if (!failed && !is.null(ans$moment_loss)) ans$moment_loss else NA_real_,
      diagonal_sum = if (!failed && !is.null(ans$diagonal_sum)) ans$diagonal_sum else NA_real_,
      centered_variance = if (!failed && !is.null(ans$centered_variance)) ans$centered_variance else NA_real_,
      mean_correction = if (!failed && !is.null(ans$mean_correction)) ans$mean_correction else NA_real_,
      status = if (failed) "failed" else "ok",
      error = if (failed) conditionMessage(ans) else "", stringsAsFactors = FALSE)
    rec$bridge_basis_spec <- I(list(p_spec)); rec$instrument_basis_spec <- I(list(b_spec))
    records[[length(records) + 1L]] <<- rec
  }
  selected_info <- function() list(bridge_multipliers = selected,
    bridge_candidate_ids = chosen_index, basis_candidate_ids = chosen_config,
    basis_candidate_names = stats::setNames(names(configs)[chosen_config], d$auxiliary))
  partial <- function() list(results = if (length(records)) do.call(rbind, records) else data.frame(),
    summary = summaries, selected = selected_info(), selected_basis = selected_specs,
    candidates = candidate_tables, configurations = configs,
    inner_fold_id = folds, outer_train_indices = rows,
    training_indices = lapply(seq_len(K), function(k) rows[folds != k]),
    validation_indices = lapply(seq_len(K), function(k) rows[folds == k]),
    candidate_basis_metadata = candidate_metadata, validation_metadata = validation_metadata,
    validation_instrument_basis = critic_specs, validation_ridge = settings$validation_ridge,
    bridge_loss = settings$bridge_loss)

  for (k in seq_len(K)) {
    tr <- rows[folds != k]; va <- rows[folds == k]
    mu <- tryCatch(.mb_mu(d, tr), error = identity)
    cache[[k]] <- list(train = tr, valid = va, mu = mu,
      bridge_fits = stats::setNames(vector("list", J), d$auxiliary),
      validation = stats::setNames(vector("list", J), d$auxiliary))
    validation_metadata[[k]] <- candidate_metadata[[k]] <- stats::setNames(vector("list", J), d$auxiliary)
    for (j in d$auxiliary) {
      critic_basis <- NULL; gram <- training_gram <- NULL
      val <- tryCatch({
        if (inherits(mu, "error")) stop(mu)
        bs <- critic_specs[[j]]
        if (!is.null(bs$by_variable)) bs$by_variable <- bs$by_variable[intersect(names(bs$by_variable), names(d$W[[j]]))]
        critic_basis <- .mb_instrument_fit(d$W[[j]][tr, , drop = FALSE], d$w_types[[j]], bs,
          support = control$support$instruments[[j]], control = control)
        training_gram <- crossprod(critic_basis$X) / length(tr)
        gram <- training_gram + diag(settings$validation_ridge, ncol(critic_basis$X))
        R <- chol(gram)
        # Prediction uses only the already frozen training basis.
        V <- .mb_instrument_predict(critic_basis, d$W[[j]][va, , drop = FALSE])
        if (settings$bridge_loss == "u_statistic" && length(va) < 2L)
          stop("u_statistic loss needs at least two inner validation observations.")
        list(B = V, chol = R)
      }, error = identity)
      validation_metadata[[k]][[j]] <- list(
        basis = if (is.null(critic_basis)) NULL else critic_basis$info,
        gram = gram, training_gram = training_gram, spec = critic_specs[[j]],
        training_indices = tr, validation_indices = va, n_train = length(tr), n_valid = length(va),
        dimension = if (is.null(critic_basis)) NA_integer_ else ncol(critic_basis$X),
        validation_ridge = settings$validation_ridge,
        status = if (inherits(val, "error")) "failed" else "ok",
        error = if (inherits(val, "error")) conditionMessage(val) else "")
      tab <- candidate_tables[[j]]
      models <- predictions <- vector("list", nrow(tab))
      prepared <- config_predictions <- vector("list", length(configs))
      candidate_metadata[[k]][[j]] <- stats::setNames(vector("list", length(configs)), names(configs))
      one_d <- d; one_d$auxiliary <- j
      for (c in seq_along(configs)) {
        pp <- tryCatch(.mb_prepare(one_d, tr, configs[[c]]$bridge_basis,
          configs[[c]]$instrument_basis, control)[[j]], error = identity)
        prepared[[c]] <- pp
        prediction <- if (inherits(pp, "error")) pp else tryCatch(list(
          P = .mb_basis_predict(pp$p_basis, d$Y[[j]][va]),
          B = .mb_instrument_predict(pp$b_basis, d$W[[j]][va, , drop = FALSE])), error = identity)
        config_predictions[[c]] <- prediction
        candidate_metadata[[k]][[j]][[c]] <- list(
          basis_candidate = c, basis_name = names(configs)[c],
          bridge_spec = configs[[c]]$bridge_basis[[j]], instrument_spec = configs[[c]]$instrument_basis[[j]],
          bridge = if (inherits(pp, "error")) NULL else pp$p_basis$info,
          instrument = if (inherits(pp, "error")) NULL else pp$b_basis$info,
          training_indices = tr, validation_indices = va,
          status = if (inherits(prediction, "error")) "failed" else "ok",
          error = if (inherits(prediction, "error")) conditionMessage(prediction) else "")
      }
      for (l in seq_len(nrow(tab))) {
        c <- tab$basis_candidate[l]; pp <- prepared[[c]]; pv <- config_predictions[[c]]
        dimensions <- c(if (inherits(pp, "error")) NA_integer_ else ncol(pp$p_basis$X),
          if (inherits(pp, "error")) NA_integer_ else ncol(pp$b_basis$X),
          if (is.null(critic_basis)) NA_integer_ else ncol(critic_basis$X))
        ans <- tryCatch({
          if (inherits(val, "error")) stop(val)
          if (inherits(pp, "error")) stop(pp)
          if (inherits(pv, "error")) stop(pv)
          x <- pp
          x$fit <- .mb_bridge_fit(x$y_ref, x$p_basis$X, x$b_basis$X,
            penalty = tab$multiplier[l] / length(tr)^control$penalty_power,
            critic_penalty = control$critic_penalty, rank_tol = control$rank_tol,
            max_condition = control$max_condition)
          x$y_ref <- NULL
          residual <- d$Y[[1L]][va] - drop(pv$P %*% x$fit$theta)
          loss <- .mb_cv_moment_loss(val$B, residual, val$chol, settings$bridge_loss)
          models[[l]] <- x; predictions[[l]] <- pv
          loss
        }, error = identity)
        add_record("bridge", j, l, tab$multiplier[l], k, length(tr), length(va), ans,
          configuration = c, p_spec = configs[[c]]$bridge_basis[[j]],
          b_spec = configs[[c]]$instrument_basis[[j]], dimensions = dimensions)
      }
      cache[[k]]$bridge_fits[[j]] <- models
      cache[[k]]$validation[[j]] <- predictions
    }
  }
  table <- do.call(rbind, records)
  for (j in d$auxiliary) {
    tab <- candidate_tables[[j]]
    pick <- .mb_cv_pick(table[table$stage == "bridge" & table$bridge == j, ], tab$multiplier, K)
    pick$summary$basis_candidate <- tab$basis_candidate
    pick$summary$basis_name <- tab$basis_name
    pick$summary$bridge_basis_spec <- tab$bridge_basis_spec
    pick$summary$instrument_basis_spec <- tab$instrument_basis_spec
    summaries[[j]] <- pick$summary
    if (is.na(pick$index)) {
      errors <- unique(table$error[table$stage == "bridge" & table$bridge == j & table$status == "failed"])
      .mb_cv_error(paste0("No valid bridge/basis CV candidate for ", j, ": ", paste(errors, collapse = " | ")), partial())
    }
    chosen_index[[j]] <- pick$index
    chosen_config[[j]] <- tab$basis_candidate[pick$index]
    selected[[j]] <- tab$multiplier[pick$index]
    selected_specs$bridge_basis[[j]] <- configs[[chosen_config[[j]]]]$bridge_basis[[j]]
    selected_specs$instrument_basis[[j]] <- configs[[chosen_config[[j]]]]$instrument_basis[[j]]
  }
  multipliers <- c(settings$correction_grid, if (settings$include_zero) Inf)
  for (k in seq_len(K)) {
    x <- cache[[k]]; tr <- x$train; va <- x$valid; mu <- x$mu
    a_tr <- d$Z[tr] / assignment_prob - (1 - d$Z[tr]) / (1 - assignment_prob)
    a_va <- d$Z[va] / assignment_prob - (1 - d$Z[va]) / (1 - assignment_prob)
    psi_tr <- a_tr * (d$Y[[1L]][tr] - mu[d$Z[tr] + 1L])
    psi_va <- a_va * (d$Y[[1L]][va] - mu[d$Z[va] + 1L])
    bridges <- stats::setNames(lapply(d$auxiliary, function(j) x$bridge_fits[[j]][[chosen_index[[j]]]]), d$auxiliary)
    for (l in seq_along(multipliers)) {
      ans <- tryCatch({
        score <- psi_va
        if (is.finite(multipliers[l])) {
          joint <- .mb_joint(bridges, psi_tr, multipliers[l] / length(tr)^control$penalty_power, control)
          for (j in d$auxiliary) {
            val <- x$validation[[j]][[chosen_index[[j]]]]
            residual <- d$Y[[1L]][va] - drop(val$P %*% bridges[[j]]$fit$theta)
            score <- score + drop(val$B %*% joint$beta[[j]]) * residual
          }
        }
        value <- mean(score^2)
        if (!is.finite(value)) stop("Nonfinite correction validation loss.")
        list(value = value, centered_variance = mean((score - mean(score))^2),
             mean_correction = mean(score - psi_va))
      }, error = identity)
      add_record("correction", "joint", l, multipliers[l], k, length(tr), length(va), ans)
    }
  }
  table <- do.call(rbind, records)
  pick <- .mb_cv_pick(table[table$stage == "correction", ], multipliers, K)
  summaries$joint <- pick$summary
  if (is.na(pick$index)) .mb_cv_error("No valid joint correction CV candidate.", partial())
  multiplier <- multipliers[pick$index]
  out <- partial()
  out$selected$correction_multiplier <- multiplier
  out$selected$zero_correction <- is.infinite(multiplier)
  out$penalties <- list(bridge = selected / length(rows)^control$penalty_power,
                       correction = multiplier / length(rows)^control$penalty_power)
  out$basis_metadata <- lapply(cache, function(x) stats::setNames(lapply(d$auxiliary, function(j) {
    b <- x$bridge_fits[[j]][[chosen_index[[j]]]]
    list(bridge = b$p_basis$info, instrument = b$b_basis$info)
  }), d$auxiliary))
  out
}
