# Training-only bridge and correction fits for the covariate extension.
# Loaded by measurement_bridge_covariate.R; no existing estimator is modified.

.mbx_calibration_frame <- function(d, j, rows) {
  out <- d$X[rows, , drop = FALSE]
  # Input validation reserves measurement names, so this cannot overwrite X.
  out[[j]] <- d$Y[[j]][rows]
  out[, c(j, names(d$X)), drop = FALSE]
}

.mbx_prepare <- function(d, rows, bridge_basis, instrument_basis, control,
                         calibration_basis = NULL) {
  if (identical(d$calibration, "common"))
    return(.mb_prepare(d, rows, bridge_basis, instrument_basis, control))
  out <- stats::setNames(lapply(d$auxiliary, function(j) {
    ps <- .mb_spec(bridge_basis, j, if (d$types[[j]] == "categorical")
      list(type = "categorical") else list(type = "bounded_ns", df = 4L))
    cs <- if (is.null(calibration_basis)) list(type = "bounded_ns", df = 3L) else calibration_basis
    if (is.null(cs$by_variable)) cs$by_variable <- list()
    cs$by_variable[[j]] <- ps
    # Unlike common calibration, the allowable bridge perturbations include X.
    # The same fitted tensor P is used in the fit and in M = P'B/n.
    frame <- .mbx_calibration_frame(d, j, rows)
    types <- c(stats::setNames(d$types[[j]], j), d$x_types)
    if (d$types[[j]] == "categorical" && !is.null(control$support$levels[[j]]))
      .mb_basis_fit(d$Y[[j]][rows], "categorical", ps,
        levels = control$support$levels[[j]], control = control)
    p <- .mb_instrument_fit(frame, types, cs, control = control)
    bs <- .mb_spec(instrument_basis, j, list(type = "bounded_ns", df = 5L), TRUE)
    if (!is.null(bs$by_variable))
      bs$by_variable <- bs$by_variable[intersect(names(bs$by_variable), names(d$W[[j]]))]
    b <- .mb_instrument_fit(d$W[[j]][rows, , drop = FALSE], d$w_types[[j]], bs,
      support = control$support$instruments[[j]], control = control)
    list(p_basis = p, b_basis = b, diagnostic_basis = NULL,
      calibration = "covariate_dependent", type = d$types[[j]],
      y_ref = d$Y[[1L]][rows], name = j)
  }), d$auxiliary)
  out
}

.mbx_predict_bridge <- function(bridge, d, rows) {
  j <- bridge$name
  P <- if (identical(bridge$calibration, "covariate_dependent"))
    .mb_instrument_predict(bridge$p_basis, .mbx_calibration_frame(d, j, rows)) else
    .mb_basis_predict(bridge$p_basis, d$Y[[j]][rows])
  B <- .mb_instrument_predict(bridge$b_basis, d$W[[j]][rows, , drop = FALSE])
  list(P = P, B = B)
}

.mbx_benchmark <- function(regression, d, rows) {
  mu <- .mbx_regression_predict(regression, d$X[rows, , drop = FALSE])
  e <- .nsi_probabilities(regression, d, rows)
  a <- d$Z[rows] / e - (1 - d$Z[rows]) / (1 - e)
  residual <- a * (d$Y[[1L]][rows] - mu[cbind(seq_along(rows), d$Z[rows] + 1L)])
  delta <- mu[, 2L] - mu[, 1L]
  list(mu = mu, e = e, residual = residual, delta = delta, contribution = delta + residual)
}

# Unlike the conditional-bridge model, projected old bridge residuals need not
# be orthogonal to Delta(X). Fit their weights to the full centered benchmark.
.mbx_objective_target <- function(benchmark, mode, center = NULL) {
  if (identical(mode, "conditional")) return(benchmark$residual)
  if (is.null(center)) center <- mean(benchmark$contribution)
  benchmark$contribution - center
}

.mbx_projection_predict <- function(projection, X) {
  out <- .mbx_multi_regression_predict(projection$regression, X)
  q <- length(projection$response_names)
  matrix(out[, , 2L] - out[, , 1L], nrow(X), q,
    dimnames = list(NULL, projection$response_names))
}

.mbx_projection_fit <- function(bridges, d, rows, regression, regression_settings,
                                control, seed) {
  H <- lapply(bridges, function(x) x$b_basis$X * x$fit$residual)
  dims <- vapply(H, ncol, integer(1L))
  offsets <- c(0L, cumsum(dims))
  columns <- stats::setNames(lapply(seq_along(H), function(j)
    seq.int(offsets[j] + 1L, offsets[j + 1L])), names(H))
  response <- do.call(cbind, H)
  colnames(response) <- paste0("projection_", seq_len(ncol(response)))
  # Projection features can depend on X even when Y1 does not. Select their
  # regression configurations independently, using only these training rows.
  # The multivariate prediction loss chooses one configuration per arm and
  # every H column receives its own coefficients.
  settings <- if (is.null(d$projection_settings)) regression_settings else d$projection_settings
  fit <- tryCatch(.mbx_multi_regression_fit(d$X[rows, , drop = FALSE], response,
    d$Z[rows], seq_along(rows), d$x_types, settings, control,
    seed = seed, tune = d$regression_tune, cluster = d$cluster[rows]), error = function(e) {
      if (!is.null(e$cv)) {
        # An all-candidate-failure payload contains one arm's fold table.
        if (is.data.frame(e$cv$folds) && "row" %in% names(e$cv$folds))
          e$cv$folds$row <- rows[e$cv$folds$row]
        e$cv$training_indices <- rows
      }
      stop(e)
    })
  # Record global observation indices even though the multivariate responses
  # are allocated only for this training sample.
  fit$training_indices <- rows[fit$training_indices]
  fit$models <- lapply(fit$models, function(model) {
    model$training_indices <- rows[model$training_indices]
    model
  })
  fit$cv$folds <- lapply(fit$cv$folds, function(folds) {
    if (!is.null(folds)) folds$row <- rows[folds$row]
    folds
  })
  ans <- list(regression = fit, columns = columns,
    response_names = colnames(response), training_indices = rows,
    configuration_source = if (isTRUE(d$regression_tune))
      "independent training-only projection regression tuning" else "fixed projection regression settings")
  D <- .mbx_projection_predict(ans, d$X[rows, , drop = FALSE])
  features <- stats::setNames(lapply(names(H), function(j)
    H[[j]] - D[, columns[[j]], drop = FALSE] * (d$Z[rows] - .nsi_probabilities(regression, d, rows))), names(H))
  list(projection = ans, features = features)
}

# Restricted joint least squares for Q_e(H), retaining cross-bridge covariance
# and the original squared-weight penalty. Using Q_e(B) for the penalty, or
# imposing a different M after projection, would solve a different program.
.mbx_joint_projected <- function(bridges, features, target, lambda, control) {
  n <- length(target); labels <- names(bridges)
  if (!n || any(!is.finite(target))) stop("Invalid projected correction target.")
  lambda <- .mb_solver_scalar(lambda, "lambda")
  if (!identical(names(features), labels)) stop("Projected feature names must match bridges.")
  Bs <- lapply(bridges, function(x) x$b_basis$X)
  Ms <- lapply(bridges, function(x) x$fit$M)
  null <- lapply(Ms, .mb_null_space, rank_tol = control$rank_tol)
  Ns <- lapply(null, `[[`, "basis")
  dims <- vapply(Ns, ncol, integer(1L)); rdim <- sum(dims)
  beta <- lapply(Bs, function(B) stats::setNames(rep(0, ncol(B)), colnames(B)))
  weight_values <- matrix(0, n, length(labels), dimnames = list(NULL, labels))
  reduced <- vector("list", length(labels))
  for (j in seq_along(labels)) {
    .mb_solver_matrix(features[[j]], paste0("Projected features for ", labels[j]), n)
    if (ncol(features[[j]]) != ncol(Bs[[j]])) stop("Projected feature dimension mismatch.")
    .mb_solver_full_rank(Bs[[j]] / sqrt(n), "Projected correction instrument design",
      control$rank_tol, control$max_condition)
    reduced[[j]] <- features[[j]] %*% Ns[[j]]
  }
  normal <- list(rank = 0L, eigenvalues = numeric(), condition = 1,
    normal_residual = 0, relative_normal_residual = 0)
  correction <- rep(0, n)
  if (rdim) {
    design <- do.call(cbind, reduced)
    A <- crossprod(design) / n
    G <- matrix(0, rdim, rdim)
    offsets <- c(0L, cumsum(dims))
    for (j in seq_along(labels)) if (dims[j]) {
      at <- seq.int(offsets[j] + 1L, offsets[j + 1L])
      BN <- Bs[[j]] %*% Ns[[j]]
      G[at, at] <- crossprod(BN) / n
    }
    normal <- .mb_solver_spd(A + lambda * G, -crossprod(design, target) / n,
      "Projected joint correction normal system", control$rank_tol, control$max_condition)
    for (j in seq_along(labels)) if (dims[j]) {
      at <- seq.int(offsets[j] + 1L, offsets[j + 1L])
      beta[[j]][] <- drop(Ns[[j]] %*% normal$solution[at])
      weight_values[, j] <- drop(Bs[[j]] %*% beta[[j]])
      correction <- correction + drop(features[[j]] %*% beta[[j]])
    }
  }
  balance <- lapply(seq_along(labels), function(j) drop(Ms[[j]] %*% beta[[j]]))
  names(balance) <- labels
  balance_max <- vapply(balance, function(x) max(abs(x), 0), numeric(1L))
  balance_relative <- stats::setNames(vapply(seq_along(labels), function(j) {
    scale <- max(rowSums(abs(Ms[[j]])), 0) * max(abs(beta[[j]]), 0)
    balance_max[j] / max(scale, .Machine$double.xmin)
  }, numeric(1L)), labels)
  if (any(balance_relative > max(100 * .Machine$double.eps, 10 * control$rank_tol)))
    stop("Projected correction failed its checked null-constraint residual.")
  penalty_norm <- mean(rowSums(weight_values^2))
  completed <- mean((target + correction)^2)
  list(beta = beta, correction = correction, weight_values = weight_values,
    diagnostics = list(n = n, null_dimensions = dims, null_dimension = rdim,
      constraint_ranks = vapply(null, `[[`, numeric(1L), "rank"),
      constraint_singular_values = lapply(null, `[[`, "singular_values"),
      constraint_residuals = balance, constraint_residual_max = balance_max,
      relative_constraint_residual = balance_relative,
      normal_rank = normal$rank, normal_eigenvalues = normal$eigenvalues,
      normal_condition = normal$condition, normal_residual = normal$normal_residual,
      relative_normal_residual = normal$relative_normal_residual,
      benchmark_second_moment = mean(target^2), completed_second_moment = completed,
      weight_penalty_norm = penalty_norm, penalized_objective = completed + lambda * penalty_norm,
      correction_mean = mean(correction), correction_second_moment = mean(correction^2),
      weight_rms = sqrt(colMeans(weight_values^2)),
      weight_max_abs = if (length(labels)) apply(abs(weight_values), 2L, max) else numeric(),
      lambda = lambda, rank_tol = control$rank_tol, max_condition = control$max_condition,
      rank_reduction = FALSE, projected = TRUE))
}

.mbx_fit_core <- function(d, rows, bridge_basis, instrument_basis, control,
                          penalties, regression = NULL, regression_settings,
                          seed, calibration_basis = NULL) {
  if (is.null(regression)) regression <- .nsi_regression_fit(d, rows, regression_settings, control, seed)
  bm <- .mbx_benchmark(regression, d, rows)
  ans <- list(regression = regression, mu_fit = regression, bridges = NULL, joint = NULL,
    projection = NULL, training_indices = rows, penalties = penalties, mode = d$mode,
    calibration = d$calibration, benchmark_center = mean(bm$contribution),
    zero_correction = !length(d$auxiliary) || is.infinite(penalties$correction))
  if (ans$zero_correction) return(ans)
  prepared <- .mbx_prepare(d, rows, bridge_basis, instrument_basis, control, calibration_basis)
  ans$bridges <- .mb_fit_prepared(prepared, penalties$bridge, control)
  target <- .mbx_objective_target(bm, d$mode, ans$benchmark_center)
  if (identical(d$mode, "adjustment_only")) {
    projected <- .mbx_projection_fit(ans$bridges, d, rows, regression,
      regression_settings, control, .mb_seed(seed, 7919L))
    ans$projection <- projected$projection
    ans$joint <- .mbx_joint_projected(ans$bridges, projected$features, target,
      penalties$correction, control)
  } else ans$joint <- .mb_joint(ans$bridges, target, penalties$correction, control)
  ans
}

.mbx_evaluate_core <- function(core, d, rows) {
  J <- length(d$auxiliary); n <- length(rows)
  raw <- weights <- projected <- matrix(0, n, J, dimnames = list(NULL, d$auxiliary))
  adjustment <- matrix(0, n, J, dimnames = list(NULL, d$auxiliary))
  diagnostics <- stats::setNames(vector("list", J), d$auxiliary)
  bm <- .mbx_benchmark(core$regression, d, rows)
  if (!isTRUE(core$zero_correction)) {
    D <- if (is.null(core$projection)) NULL else
      .mbx_projection_predict(core$projection, d$X[rows, , drop = FALSE])
    for (j in d$auxiliary) {
      x <- core$bridges[[j]]; pv <- .mbx_predict_bridge(x, d, rows)
      u <- d$Y[[1L]][rows] - drop(pv$P %*% x$fit$theta)
      v <- drop(pv$B %*% core$joint$beta[[j]])
      raw[, j] <- u * v; weights[, j] <- v
      if (!is.null(D)) adjustment[, j] <- (d$Z[rows] - bm$e) *
        drop(D[, core$projection$columns[[j]], drop = FALSE] %*% core$joint$beta[[j]])
      projected[, j] <- raw[, j] - adjustment[, j]
      F <- if (is.null(x$diagnostic_basis) ||
               identical(x$diagnostic_basis$info$kind, "formula")) pv$P else
        .mb_basis_predict(x$diagnostic_basis, d$Y[[j]][rows])
      diagnostics[[j]] <- list(bridge_moments = drop(crossprod(pv$B, u) / n),
        balance = drop(crossprod(pv$P, v) / n), enriched_balance = drop(crossprod(F, v) / n),
        weight_rms = sqrt(mean(v^2)), weight_max = max(abs(v)),
        correction_mean = mean(projected[, j]), raw_correction_mean = mean(raw[, j]),
        projection_adjustment_mean = mean(adjustment[, j]),
        category_means = if (x$type == "categorical") tapply(v, as.character(d$Y[[j]][rows]), mean) else NULL)
    }
  }
  if (any(!is.finite(projected)) || any(!is.finite(weights)))
    stop("Nonfinite covariate evaluation contribution.")
  list(corrections = projected, raw_corrections = raw, weights = weights,
    projection_adjustment = adjustment, diagnostics = diagnostics,
    benchmark = bm, contribution = bm$contribution + rowSums(projected))
}

# Stagewise nested tuning: every bridge, critic, regression, and projection is
# fitted exclusively on an inner training sample. Bridge selection precedes
# joint correction selection; the same selected bridge fits are reused for all
# correction penalties. A candidate must succeed on every inner fold.
.mbx_tune <- function(d, rows, bridge_basis, instrument_basis, control,
                      regression_settings, settings, seed,
                      calibration_basis = NULL, bridge_only = FALSE) {
  folds <- .nsi_folds(length(rows), settings$n_folds, seed, cluster = d$cluster[rows])
  K <- max(folds); J <- length(d$auxiliary)
  if (!J) stop("Bridge CV requires at least one auxiliary measurement.")
  configs <- .mb_cv_configurations(d, bridge_basis, instrument_basis, control, settings)
  critic_specs <- .mb_cv_resolve_instrument(d,
    if (is.null(settings$validation_instrument_basis)) instrument_basis else
      settings$validation_instrument_basis)
  candidate_tables <- stats::setNames(lapply(d$auxiliary, function(j) {
    exact_categories <- d$types[[j]] == "categorical" &&
      (identical(d$calibration, "common") || all(d$x_types == "categorical"))
    grid <- if (exact_categories) 0 else settings$bridge_grid
    tab <- expand.grid(multiplier_index = seq_along(grid), basis_candidate = seq_along(configs))
    tab$candidate <- seq_len(nrow(tab)); tab$multiplier <- grid[tab$multiplier_index]
    tab$basis_name <- names(configs)[tab$basis_candidate]
    tab$bridge_basis_spec <- I(lapply(tab$basis_candidate, function(i) configs[[i]]$bridge_basis[[j]]))
    tab$instrument_basis_spec <- I(lapply(tab$basis_candidate, function(i) configs[[i]]$instrument_basis[[j]]))
    tab
  }), d$auxiliary)
  records <- list(); summaries <- list(); cache <- vector("list", K)
  validation_metadata <- candidate_metadata <- regression_metadata <- projection_metadata <- vector("list", K)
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
      loss_type = if (stage == "bridge") settings$bridge_loss else if (identical(d$mode, "conditional"))
        "residual_score_mse" else "full_centered_score_mse",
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
    regression_metadata = regression_metadata, projection_metadata = projection_metadata,
    validation_instrument_basis = critic_specs, validation_ridge = settings$validation_ridge,
    bridge_loss = settings$bridge_loss,
    validation_independence = if (is.null(d$cluster)) "rows" else "clusters",
    mode = d$mode, calibration = d$calibration,
    calibration_basis = calibration_basis,
    inner_models = if (isTRUE(control$keep_fits)) cache else NULL)

  for (k in seq_len(K)) {
    tr <- rows[folds != k]; va <- rows[folds == k]
    regression <- if (bridge_only) NULL else tryCatch(.nsi_regression_fit(d, tr, regression_settings, control,
      .mb_seed(seed, k * 104729L)), error = identity)
    benchmark <- if (bridge_only) NULL else tryCatch({
      if (inherits(regression, "error")) stop(regression)
      list(train = .mbx_benchmark(regression, d, tr), valid = .mbx_benchmark(regression, d, va))
    }, error = identity)
    regression_metadata[[k]] <- list(training_indices = tr, validation_indices = va,
      selected = if (inherits(regression, "error")) NULL else regression$selected,
      cv = regression$cv, propensity = regression$propensity,
      status = if (inherits(benchmark, "error")) "failed" else "ok",
      error = if (inherits(benchmark, "error")) conditionMessage(benchmark) else "")
    cache[[k]] <- list(train = tr, valid = va, regression = regression, benchmark = benchmark,
      bridge_fits = stats::setNames(vector("list", J), d$auxiliary),
      validation = stats::setNames(vector("list", J), d$auxiliary))
    validation_metadata[[k]] <- candidate_metadata[[k]] <- stats::setNames(vector("list", J), d$auxiliary)
    for (j in d$auxiliary) {
      critic_basis <- NULL; gram <- training_gram <- NULL
      val <- tryCatch({
        bs <- critic_specs[[j]]
        if (!is.null(bs$by_variable))
          bs$by_variable <- bs$by_variable[intersect(names(bs$by_variable), names(d$W[[j]]))]
        critic_basis <- .mb_instrument_fit(d$W[[j]][tr, , drop = FALSE], d$w_types[[j]], bs,
          support = control$support$instruments[[j]], control = control)
        training_gram <- crossprod(critic_basis$X) / length(tr)
        gram <- training_gram + diag(settings$validation_ridge, ncol(critic_basis$X))
        list(B = .mb_instrument_predict(critic_basis, d$W[[j]][va, , drop = FALSE]),
          chol = chol(gram))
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
      for (cc in seq_along(configs)) {
        pp <- tryCatch(.mbx_prepare(one_d, tr, configs[[cc]]$bridge_basis,
          configs[[cc]]$instrument_basis, control, calibration_basis)[[j]], error = identity)
        prepared[[cc]] <- pp
        prediction <- if (inherits(pp, "error")) pp else
          tryCatch(.mbx_predict_bridge(pp, d, va), error = identity)
        config_predictions[[cc]] <- prediction
        candidate_metadata[[k]][[j]][[cc]] <- list(
          basis_candidate = cc, basis_name = names(configs)[cc],
          bridge_spec = configs[[cc]]$bridge_basis[[j]],
          instrument_spec = configs[[cc]]$instrument_basis[[j]],
          bridge = if (inherits(pp, "error")) NULL else pp$p_basis$info,
          instrument = if (inherits(pp, "error")) NULL else pp$b_basis$info,
          training_indices = tr, validation_indices = va,
          status = if (inherits(prediction, "error")) "failed" else "ok",
          error = if (inherits(prediction, "error")) conditionMessage(prediction) else "")
      }
      for (l in seq_len(nrow(tab))) {
        cc <- tab$basis_candidate[l]; pp <- prepared[[cc]]; pv <- config_predictions[[cc]]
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
          loss <- .nsi_moment_loss(val$B, residual, val$chol, settings$bridge_loss,
            cluster = d$cluster[va])
          models[[l]] <- x; predictions[[l]] <- pv
          loss
        }, error = identity)
        add_record("bridge", j, l, tab$multiplier[l], k, length(tr), length(va), ans,
          configuration = cc, p_spec = configs[[cc]]$bridge_basis[[j]],
          b_spec = configs[[cc]]$instrument_basis[[j]], dimensions = dimensions)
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
      .mb_cv_error(paste0("No valid covariate bridge CV candidate for ", j, ": ",
        paste(errors, collapse = " | ")), partial())
    }
    chosen_index[[j]] <- pick$index; chosen_config[[j]] <- tab$basis_candidate[pick$index]
    selected[[j]] <- tab$multiplier[pick$index]
    selected_specs$bridge_basis[[j]] <- configs[[chosen_config[[j]]]]$bridge_basis[[j]]
    selected_specs$instrument_basis[[j]] <- configs[[chosen_config[[j]]]]$instrument_basis[[j]]
  }
  if (bridge_only) {
    out <- partial()
    out$penalties <- list(bridge = selected / length(rows)^control$penalty_power)
    out$stage <- "bridge_only"
    return(out)
  }
  multipliers <- c(settings$correction_grid, if (settings$include_zero) Inf)
  for (k in seq_len(K)) {
    x <- cache[[k]]; tr <- x$train; va <- x$valid
    bridges <- stats::setNames(lapply(d$auxiliary,
      function(j) x$bridge_fits[[j]][[chosen_index[[j]]]]), d$auxiliary)
    projected <- if (identical(d$mode, "adjustment_only")) tryCatch({
      if (inherits(x$regression, "error")) stop(x$regression)
      .mbx_projection_fit(bridges, d, tr, x$regression, regression_settings,
        control, .mb_seed(seed, k * 104729L + 7919L))
    }, error = identity) else NULL
    cache[[k]]$selected_bridges <- bridges
    cache[[k]]$projection <- if (inherits(projected, "error")) projected else projected$projection
    if (identical(d$mode, "adjustment_only")) projection_metadata[[k]] <- list(
      training_indices = tr, validation_indices = va,
      selected = if (inherits(projected, "error")) NULL else projected$projection$regression$selected,
      configuration_source = if (inherits(projected, "error")) NULL else projected$projection$configuration_source,
      cv = if (inherits(projected, "error")) projected$cv else projected$projection$regression$cv,
      status = if (inherits(projected, "error")) "failed" else "ok",
      error = if (inherits(projected, "error")) conditionMessage(projected) else "")
    for (l in seq_along(multipliers)) {
      ans <- tryCatch({
        if (inherits(x$benchmark, "error")) stop(x$benchmark)
        center <- mean(x$benchmark$train$contribution)
        target_train <- .mbx_objective_target(x$benchmark$train, d$mode, center)
        target_valid <- .mbx_objective_target(x$benchmark$valid, d$mode, center)
        score <- target_valid
        if (is.finite(multipliers[l])) {
          if (inherits(projected, "error")) stop(projected)
          lambda <- multipliers[l] / length(tr)^control$penalty_power
          joint <- if (is.null(projected)) .mb_joint(bridges, target_train, lambda, control) else
            .mbx_joint_projected(bridges, projected$features, target_train, lambda, control)
          D <- if (is.null(projected)) NULL else
            .mbx_projection_predict(projected$projection, d$X[va, , drop = FALSE])
          for (j in d$auxiliary) {
            val <- x$validation[[j]][[chosen_index[[j]]]]
            residual <- d$Y[[1L]][va] - drop(val$P %*% bridges[[j]]$fit$theta)
            correction <- drop(val$B %*% joint$beta[[j]]) * residual
            if (!is.null(D)) correction <- correction - (d$Z[va] - x$benchmark$valid$e) *
              drop(D[, projected$projection$columns[[j]], drop = FALSE] %*% joint$beta[[j]])
            score <- score + correction
          }
        }
        value <- mean(score^2)
        if (!is.finite(value)) stop("Nonfinite covariate correction validation loss.")
        list(value = value, centered_variance = mean((score - mean(score))^2),
          mean_correction = mean(score - target_valid))
      }, error = identity)
      add_record("correction", "joint", l, multipliers[l], k, length(tr), length(va), ans)
    }
  }
  table <- do.call(rbind, records)
  pick <- .mb_cv_pick(table[table$stage == "correction", ], multipliers, K)
  summaries$joint <- pick$summary
  if (is.na(pick$index)) .mb_cv_error("No valid covariate joint correction CV candidate.", partial())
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
