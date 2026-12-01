.cvt_checks <- character()
.cvt_results <- list()
.cvt_check <- function(condition, label) {
  if (!isTRUE(condition)) stop("Covariate check failed: ", label, call. = FALSE)
  .cvt_checks <<- c(.cvt_checks, label)
  invisible(TRUE)
}
.cvt_close <- function(actual, expected, label, tolerance = 1e-8) {
  .cvt_check(isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
    tolerance = tolerance, check.attributes = FALSE)), label)
}
.cvt_error <- function(expr, pattern, label) {
  ans <- tryCatch({ force(expr); NULL }, error = identity)
  .cvt_check(inherits(ans, "error") && grepl(pattern, conditionMessage(ans),
    ignore.case = TRUE), label)
}
.cvt_repeat_population <- function(pop, denominator, folds = 3L) {
  counts <- round(pop$probability * denominator)
  stopifnot(all(abs(counts / denominator - pop$probability) < 1e-12),
    sum(counts) == denominator, all(counts > 0))
  block <- pop[rep(seq_len(nrow(pop)), counts), , drop = FALSE]
  ans <- block[rep(seq_len(nrow(block)), folds), , drop = FALSE]
  ans$fold <- rep(seq_len(folds), each = nrow(block))
  rownames(ans) <- NULL
  ans
}
.cvt_indicators <- function(frame) {
  group <- do.call(paste, c(lapply(frame, as.character), sep = "|"))
  levels <- unique(group)
  out <- matrix(0, nrow(frame), length(levels))
  out[cbind(seq_len(nrow(frame)), match(group, levels))] <- 1
  out
}
.cvt_null <- function(M, tolerance = 1e-10) {
  s <- svd(M, nu = 0L, nv = ncol(M))
  rank <- sum(s$d > max(s$d) * tolerance)
  if (rank == ncol(M)) matrix(0, ncol(M), 0L) else
    s$v[, seq.int(rank + 1L, ncol(M)), drop = FALSE]
}
.cvt_blockdiag <- function(matrices) {
  result <- matrix(0, sum(vapply(matrices, nrow, integer(1L))),
    sum(vapply(matrices, ncol, integer(1L))))
  r <- c <- 0L
  for (m in matrices) {
    if (nrow(m) && ncol(m)) result[r + seq_len(nrow(m)), c + seq_len(ncol(m))] <- m
    r <- r + nrow(m); c <- c + ncol(m)
  }
  result
}
# Independent population solution: uses cell probabilities and base-R QR/SVD,
# never the implementation's bridge or joint fitting helpers.
.cvt_oracle <- function(pop, auxiliaries, conditioning, mu0, mu1,
                        propensity = rep(.5, nrow(pop)),
                        calibration = "common", projected = FALSE) {
  probability <- pop$probability
  z <- pop$Z
  a <- z / propensity - (1 - z) / (1 - propensity)
  target <- sum(probability * (mu1 - mu0))
  benchmark <- mu1 - mu0 + a * (pop$Y1 - ifelse(z == 1L, mu1, mu0))
  B <- lapply(conditioning, function(vars) .cvt_indicators(pop[vars]))
  P <- lapply(auxiliaries, function(j) .cvt_indicators(pop[
    if (calibration == "common") j else c(j, "X")]))
  M <- Map(function(p, b) crossprod(p, b * probability), P, B)
  N <- .cvt_blockdiag(lapply(M, .cvt_null))
  H <- do.call(cbind, Map(function(b, j) b * (pop$Y1 - pop[[j]]), B, auxiliaries))
  projected_H <- H
  if (projected) {
    difference <- matrix(0, nrow(pop), ncol(H))
    for (x in unique(pop$X)) {
      in_x <- pop$X == x
      i0 <- in_x & z == 0L; i1 <- in_x & z == 1L
      means0 <- colSums(H[i0, , drop = FALSE] * probability[i0]) / sum(probability[i0])
      means1 <- colSums(H[i1, , drop = FALSE] * probability[i1]) / sum(probability[i1])
      difference[in_x, ] <- matrix(means1 - means0, sum(in_x), ncol(H), byrow = TRUE)
    }
    projected_H <- H - difference * (z - propensity)
  }
  reduced <- projected_H %*% N
  fit_target <- if (projected) benchmark - target else
    a * (pop$Y1 - ifelse(z == 1L, mu1, mu0))
  gamma <- -solve(crossprod(reduced, reduced * probability),
    crossprod(reduced, fit_target * probability))
  beta <- drop(N %*% gamma)
  contribution <- benchmark + drop(projected_H %*% beta)
  list(estimate = sum(probability * contribution),
    variance = sum(probability * (contribution - target)^2),
    contribution = contribution, benchmark = benchmark,
    beta = beta, null_dimensions = vapply(M, function(m) ncol(.cvt_null(m)), integer(1L)),
    H = H, projected_H = projected_H, N = N, probability = probability)
}

.cvt_fixed_control <- measurement_bridge_control(bridge_penalty = 0,
  correction_penalty = 0, keep_fits = TRUE, failure_action = "error")
.cvt_cells <- measurement_bridge_regression_control(
  basis_grid = list(cells = list(type = "poly", degree = 1L)), penalty_grid = 0)
.cvt_constant <- measurement_bridge_regression_control(
  basis_grid = list(constant = list(type = "constant")), penalty_grid = 0)

message("Covariates: exact appendix example, population integration")
.cvt_pop <- expand.grid(X = c(-1, 1), S = c(-1, 1), Y1 = c(-1, 1),
  Y2 = c(-1, 1), Y3 = c(-1, 1))
.cvt_pop$probability <- vapply(seq_len(nrow(.cvt_pop)), function(i) {
  r <- .cvt_pop[i, ]
  sum(vapply(c(-.5, .5), function(eta) .25 *
    (.5 + sign(eta) * (r$X / 8 + r$S / 4)) *
    prod((1 + unlist(r[c("Y1", "Y2", "Y3")]) * eta) / 2), numeric(1L)))
}, numeric(1L))
.cvt_pop$Z <- (.cvt_pop$S + 1) / 2
.cvt_dat <- .cvt_repeat_population(.cvt_pop, 1024L)
.cvt_dat$X <- factor(.cvt_dat$X)
.cvt_args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = .5, covariates = "X", data = .cvt_dat,
  instruments = list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2")),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  fold_id = .cvt_dat$fold, cross_validate = FALSE,
  regression_control = .cvt_cells, control = .cvt_fixed_control)
.cvt_fit <- do.call(measurement_bridge_covariate_ate, .cvt_args)
.cvt_close(.cvt_fit$estimate, .5, "appendix target")
.cvt_close(.cvt_fit$benchmark$asymptotic_variance, 59 / 16, "appendix adjusted benchmark bound")
.cvt_close(.cvt_fit$asymptotic_variance, 3889 / 1392, "appendix joint efficiency bound")
.cvt_close(.cvt_fit$se^2, (3889 / 1392) / nrow(.cvt_dat), "appendix standard error")
.cvt_x <- as.numeric(as.character(.cvt_dat$X))
for (.cvt_j in c("Y2", "Y3")) {
  .cvt_other <- setdiff(c("Y2", "Y3"), .cvt_j)
  .cvt_weight <- (211 * .cvt_dat[[.cvt_other]] - 278 * .cvt_dat$S +
    134 * .cvt_x - 64 * .cvt_x * .cvt_dat$S * .cvt_dat[[.cvt_other]]) / 783
  .cvt_close(.cvt_fit$weights[, .cvt_j], .cvt_weight,
    paste("appendix optimal weight", .cvt_j))
}
.cvt_close(.cvt_fit$contributions, .cvt_fit$benchmark_contributions +
  rowSums(.cvt_fit$corrections), "conditional full contribution reconstruction")
.cvt_results$appendix <- c(estimate = .cvt_fit$estimate,
  asymptotic_variance = .cvt_fit$asymptotic_variance,
  expected_variance = 3889 / 1392)

message("Covariates: common versus covariate-dependent calibration")
.cvt_dep_args <- .cvt_args
.cvt_dep_args$calibration <- "covariate_dependent"
.cvt_dep_fit <- do.call(measurement_bridge_covariate_ate, .cvt_dep_args)
.cvt_dep_oracle <- .cvt_oracle(.cvt_pop, c("Y2", "Y3"),
  list(c("Z", "X", "Y3"), c("Z", "X", "Y2")),
  .cvt_pop$X / 8 - .25, .cvt_pop$X / 8 + .25, calibration = "covariate_dependent")
.cvt_close(.cvt_dep_fit$asymptotic_variance, .cvt_dep_oracle$variance,
  "covariate-dependent calibration independent solution")
.cvt_check(.cvt_dep_fit$asymptotic_variance > .cvt_fit$asymptotic_variance,
  "common calibration retains additional information")
.cvt_check(identical(unname(.cvt_dep_oracle$null_dimensions), c(4L, 4L)),
  "covariate-dependent oracle null dimensions")
for (.cvt_k in seq_along(.cvt_fit$fold_fits)) for (.cvt_j in c("Y2", "Y3")) {
  .cvt_M_common <- .cvt_fit$fold_fits[[.cvt_k]]$bridges[[.cvt_j]]$fit$M
  .cvt_M_dependent <- .cvt_dep_fit$fold_fits[[.cvt_k]]$bridges[[.cvt_j]]$fit$M
  .cvt_check(identical(dim(.cvt_M_common), c(2L, 8L)) &&
    ncol(.cvt_null(.cvt_M_common)) == 6L,
    paste("fitted common calibration tests only Yj, fold", .cvt_k, .cvt_j))
  .cvt_check(identical(dim(.cvt_M_dependent), c(4L, 8L)) &&
    ncol(.cvt_null(.cvt_M_dependent)) == 4L,
    paste("fitted dependent calibration tests Yj and X, fold", .cvt_k, .cvt_j))
}
.cvt_results$dependent_calibration <- c(estimate = .cvt_dep_fit$estimate,
  asymptotic_variance = .cvt_dep_fit$asymptotic_variance,
  expected_variance = .cvt_dep_oracle$variance)
.cvt_changed_scale <- .cvt_dat
.cvt_changed_scale$Y1 <- .cvt_changed_scale$Y1 + as.numeric(as.character(.cvt_changed_scale$X))
.cvt_changed_args <- .cvt_dep_args
.cvt_changed_args$data <- .cvt_changed_scale
.cvt_changed_fit <- do.call(measurement_bridge_covariate_ate, .cvt_changed_args)
.cvt_close(.cvt_changed_fit$contributions, .cvt_dep_fit$contributions,
  "covariate-dependent calibration recovers phi(Yj,X)=Yj+X")
.cvt_close(.cvt_changed_fit$weights, .cvt_dep_fit$weights,
  "covariate-dependent calibration preserves true bridge residuals")

message("Covariates: heterogeneous effects and known nonconstant assignment")
.cvt_het_pop <- expand.grid(X = c(-1, 1), Z = 0:1, E = c(-1, 1))
.cvt_het_pop$e <- ifelse(.cvt_het_pop$X == -1, .25, .75)
.cvt_het_pop$probability <- .25 * ifelse(.cvt_het_pop$Z == 1L,
  .cvt_het_pop$e, 1 - .cvt_het_pop$e)
.cvt_het_pop$Y1 <- with(.cvt_het_pop, 1 + 2 * X + Z * (.5 + X) + E)
.cvt_het <- .cvt_repeat_population(.cvt_het_pop, 16L)
.cvt_het$X <- factor(.cvt_het$X)
.cvt_het_args <- list(outcomes = "Y1", treatment = "Z", assignment_prob = "e",
  covariates = "X", data = .cvt_het, instruments = list(),
  fold_id = .cvt_het$fold, cross_validate = FALSE,
  regression_control = .cvt_cells, control = .cvt_fixed_control)
.cvt_het_fit <- do.call(measurement_bridge_covariate_ate, .cvt_het_args)
.cvt_close(.cvt_het_fit$estimate, .5, "known-e population average target")
.cvt_close(.cvt_het_fit$asymptotic_variance, 19 / 3,
  "heterogeneous contrast variance retained")
.cvt_expected <- with(.cvt_het, .5 + as.numeric(as.character(X)) +
  (Z / e - (1 - Z) / (1 - e)) * E)
.cvt_close(.cvt_het_fit$contributions, .cvt_expected, "known-e individual augmented score")
.cvt_het_args$assignment_prob <- .cvt_het$e
.cvt_het_vector <- do.call(measurement_bridge_covariate_ate, .cvt_het_args)
.cvt_close(.cvt_het_vector$contributions, .cvt_expected, "known-e vector interface")
.cvt_het_args$assignment_prob <- function(X) ifelse(as.character(X$X) == "-1", .25, .75)
.cvt_het_function <- do.call(measurement_bridge_covariate_ate, .cvt_het_args)
.cvt_close(.cvt_het_function$contributions, .cvt_expected, "known-e function interface")
.cvt_het_args$regression_control <- .cvt_constant
.cvt_misspecified <- do.call(measurement_bridge_covariate_ate, .cvt_het_args)
.cvt_close(.cvt_misspecified$estimate, .5, "known-e exact cancellation with misspecified arm regression")
.cvt_results$known_propensity <- c(estimate = .cvt_het_fit$estimate,
  asymptotic_variance = .cvt_het_fit$asymptotic_variance, expected_variance = 19 / 3)
.cvt_e_pop <- .cvt_pop
.cvt_e_pop$e <- ifelse(.cvt_e_pop$X == -1, .25, .75)
.cvt_e_pop$probability <- .cvt_e_pop$probability *
  2 * ifelse(.cvt_e_pop$Z == 1L, .cvt_e_pop$e, 1 - .cvt_e_pop$e)
.cvt_e_dat <- .cvt_repeat_population(.cvt_e_pop, 2048L)
.cvt_e_dat$X <- factor(.cvt_e_dat$X)
.cvt_e_args <- .cvt_args
.cvt_e_args$data <- .cvt_e_dat
.cvt_e_args$fold_id <- .cvt_e_dat$fold
.cvt_e_args$assignment_prob <- "e"
.cvt_e_fit <- do.call(measurement_bridge_covariate_ate, .cvt_e_args)
.cvt_e_oracle <- .cvt_oracle(.cvt_e_pop, c("Y2", "Y3"),
  list(c("Z", "X", "Y3"), c("Z", "X", "Y2")),
  .cvt_e_pop$X / 8 - .25, .cvt_e_pop$X / 8 + .25, propensity = .cvt_e_pop$e)
.cvt_close(.cvt_e_fit$estimate, .5, "known-e joint bridge target")
.cvt_close(.cvt_e_fit$asymptotic_variance, .cvt_e_oracle$variance,
  "known-e joint fitting independent population solution")
.cvt_results$known_propensity_with_bridges <- c(estimate = .cvt_e_fit$estimate,
  asymptotic_variance = .cvt_e_fit$asymptotic_variance,
  expected_variance = .cvt_e_oracle$variance)

message("Covariates: adjustment-only projection with heterogeneous effects")
# Old moments hold, but adding X would invalidate the common bridge: u=X(1+.5Z)+E.
# The projected residual can correlate with Delta(X), so using a residual-only
# weight-fitting target here gives the wrong answer.
.cvt_adj_pop <- expand.grid(X = c(-1, 1), S = c(-1, 1), A = c(-1, 1),
  Y2 = c(-1, 1), E = c(-.5, .5))
.cvt_adj_pop$Z <- (.cvt_adj_pop$S + 1) / 2
.cvt_adj_pop$probability <- with(.cvt_adj_pop,
  (1 + Y2 * (.2 * S + .2 * A)) / 32)
.cvt_adj_pop$Y1 <- with(.cvt_adj_pop, Y2 + X * (1 + .5 * Z) + E)
.cvt_adj <- .cvt_repeat_population(.cvt_adj_pop, 160L)
.cvt_adj$X <- factor(.cvt_adj$X)
.cvt_adj$A <- factor(.cvt_adj$A)
.cvt_adj_args <- list(outcomes = c("Y1", "Y2"), treatment = "Z", assignment_prob = .5,
  covariates = "X", data = .cvt_adj, instruments = list(Y2 = c("Z", "A")),
  measurement_types = c(Y2 = "categorical"), bridge_mode = "adjustment_only",
  fold_id = .cvt_adj$fold, cross_validate = FALSE,
  regression_control = .cvt_cells, control = .cvt_fixed_control)
.cvt_adj_fit <- do.call(measurement_bridge_covariate_ate, .cvt_adj_args)
.cvt_adj_oracle <- .cvt_oracle(.cvt_adj_pop, "Y2", list(c("Z", "A")),
  -.2 + .cvt_adj_pop$X, .2 + 1.5 * .cvt_adj_pop$X, projected = TRUE)
.cvt_close(.cvt_adj_fit$estimate, .4, "adjustment-only population target")
.cvt_close(.cvt_adj_fit$asymptotic_variance, .cvt_adj_oracle$variance,
  "adjustment-only projected independent joint solution")
.cvt_check(any(abs(.cvt_adj_fit$projection_adjustment) > 1e-8),
  "adjustment-only projection is active")
.cvt_close(.cvt_adj_fit$corrections,
  .cvt_adj_fit$raw_corrections - .cvt_adj_fit$projection_adjustment,
  "adjustment-only projected correction reconstruction")
.cvt_close(.cvt_adj_fit$contributions,
  .cvt_adj_fit$benchmark_contributions + rowSums(.cvt_adj_fit$corrections),
  "adjustment-only full contribution reconstruction")
.cvt_results$adjustment_only <- c(estimate = .cvt_adj_fit$estimate,
  asymptotic_variance = .cvt_adj_fit$asymptotic_variance,
  expected_variance = .cvt_adj_oracle$variance)

message("Covariates: projection complexity is selected for residual features")
.cvt_proj_args <- .cvt_adj_args
.cvt_proj_args$cross_validate <- TRUE
.cvt_proj_args$seed <- 8503L
.cvt_proj_args$control <- measurement_bridge_control(keep_fits = TRUE, failure_action = "error")
.cvt_proj_args$regression_control <- .cvt_constant
.cvt_proj_args$projection_control <- measurement_bridge_regression_control(n_folds = 2L,
  basis_grid = list(constant = list(type = "constant"), cells = list(type = "poly", degree = 1L)),
  penalty_grid = 0)
.cvt_proj_args$cv_control <- measurement_bridge_covariate_cv_control(n_folds = 2L,
  bridge_grid = 0, correction_grid = 0, include_zero = FALSE,
  bridge_loss = "moment", validation_instrument_basis = list(type = "poly", degree = 1L))
.cvt_proj_fit <- do.call(measurement_bridge_covariate_ate, .cvt_proj_args)
.cvt_proj_oracle <- .cvt_oracle(.cvt_adj_pop, "Y2", list(c("Z", "A")),
  rep(-.2, nrow(.cvt_adj_pop)), rep(.2, nrow(.cvt_adj_pop)), projected = TRUE)
.cvt_close(.cvt_proj_fit$asymptotic_variance, .cvt_proj_oracle$variance,
  "projection-specific CV recovers independent population solution")
for (.cvt_k in seq_along(.cvt_proj_fit$fold_fits)) {
  .cvt_fold_fit <- .cvt_proj_fit$fold_fits[[.cvt_k]]
  .cvt_projection <- .cvt_fold_fit$core$projection
  .cvt_check(all(.cvt_fold_fit$regression$selected$basis_name == "constant") &&
    all(.cvt_projection$regression$selected$basis_name == "cells"),
    paste("projection chooses richer X model than benchmark, fold", .cvt_k))
  .cvt_check(setequal(.cvt_projection$training_indices, .cvt_fold_fit$train_indices) &&
    setequal(.cvt_projection$regression$training_indices, .cvt_fold_fit$train_indices),
    paste("projection training rows are global and exclude evaluation, fold", .cvt_k))
  for (.cvt_arm_cv in .cvt_projection$regression$cv$folds) {
    .cvt_check(all(.cvt_arm_cv$row %in% .cvt_fold_fit$train_indices),
      paste("projection CV rows exclude outer evaluation, fold", .cvt_k))
  }
}
.cvt_results$independent_projection_tuning <- c(estimate = .cvt_proj_fit$estimate,
  asymptotic_variance = .cvt_proj_fit$asymptotic_variance,
  expected_variance = .cvt_proj_oracle$variance)

message("Covariates: no-X reduction and assumption declarations")
.cvt_none_args <- .cvt_args
.cvt_none_args$covariates <- NULL
.cvt_none_args$instruments <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))
.cvt_none_fit <- do.call(measurement_bridge_covariate_ate, .cvt_none_args)
.cvt_old_args <- .cvt_none_args
.cvt_old_args$covariates <- .cvt_old_args$regression_control <- NULL
.cvt_old_fit <- do.call(measurement_bridge_ate, .cvt_old_args)
.cvt_close(.cvt_none_fit$contributions, .cvt_old_fit$contributions,
  "no-X reduction to original estimator")
.cvt_bad <- .cvt_args
.cvt_bad$instruments <- .cvt_none_args$instruments
.cvt_error(do.call(measurement_bridge_covariate_ate, .cvt_bad), "covariate|contain|X",
  "conditional model rejects missing covariates in W")
.cvt_bad <- .cvt_adj_args
.cvt_bad$calibration <- "covariate_dependent"
.cvt_error(do.call(measurement_bridge_covariate_ate, .cvt_bad), "conditional|calibration|adjustment",
  "unsupported calibration and bridge-mode combination rejected")
.cvt_bad <- .cvt_het_args
.cvt_bad$assignment_prob <- rep(1, nrow(.cvt_het))
.cvt_error(do.call(measurement_bridge_covariate_ate, .cvt_bad), "probability|assignment|between|propensity",
  "invalid known propensity rejected")

message("Covariates: training-only fitting and nested tuning")
set.seed(8501)
.cvt_cont <- data.frame(X = rnorm(360L), Z = rbinom(360L, 1L, .5))
.cvt_eta <- with(.cvt_cont, .7 * X + Z * (.5 + .25 * X) + rnorm(360L, sd = .6))
.cvt_cont$Y1 <- .cvt_eta + rnorm(360L, sd = .5)
.cvt_cont$Y2 <- .cvt_eta + rnorm(360L, sd = .5)
.cvt_cont$Y3 <- .cvt_eta + rnorm(360L, sd = .5)
.cvt_cont$fold <- rep(1:3, length.out = nrow(.cvt_cont))
.cvt_cont_args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = .5, covariates = "X", data = .cvt_cont,
  instruments = list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2")),
  fold_id = .cvt_cont$fold, cross_validate = TRUE, seed = 8502,
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L),
  regression_control = measurement_bridge_regression_control(n_folds = 2L,
    basis_grid = list(constant = list(type = "constant"), linear = list(type = "poly", degree = 1L)),
    penalty_grid = c(0, .1)),
  cv_control = measurement_bridge_covariate_cv_control(n_folds = 2L,
    bridge_grid = c(0, .1), correction_grid = c(.1, 10), include_zero = TRUE,
    bridge_loss = "moment", validation_instrument_basis = list(type = "poly", degree = 1L)),
  control = measurement_bridge_control(keep_fits = TRUE, failure_action = "error"))
.cvt_cont_fit <- do.call(measurement_bridge_covariate_ate, .cvt_cont_args)
.cvt_perturb <- .cvt_cont
.cvt_eval <- .cvt_cont$fold == 1L
.cvt_perturb$Y1[.cvt_eval] <- .cvt_perturb$Y1[.cvt_eval] + 1.25
.cvt_perturb$Y2[.cvt_eval] <- 1.03 * .cvt_perturb$Y2[.cvt_eval]
.cvt_perturb$X[.cvt_eval] <- .cvt_perturb$X[.cvt_eval] + .2
.cvt_perturb_args <- .cvt_cont_args
.cvt_perturb_args$data <- .cvt_perturb
.cvt_perturb_fit <- do.call(measurement_bridge_covariate_ate, .cvt_perturb_args)
.cvt_check(isTRUE(all.equal(.cvt_cont_fit$fold_fits[[1L]],
  .cvt_perturb_fit$fold_fits[[1L]], check.attributes = TRUE)),
  "outer heldout outcomes and X cannot change training fit")
.cvt_check(isTRUE(all.equal(.cvt_cont_fit$cv[[1L]],
  .cvt_perturb_fit$cv[[1L]], check.attributes = TRUE)),
  "outer heldout outcomes and X cannot change tuning")
.cvt_check(!isTRUE(all.equal(.cvt_cont_fit$contributions[.cvt_eval],
  .cvt_perturb_fit$contributions[.cvt_eval])), "heldout perturbation changes evaluation only")
.cvt_close(.cvt_cont_fit$asymptotic_variance,
  mean((.cvt_cont_fit$contributions - mean(.cvt_cont_fit$contributions))^2),
  "continuous fit full-score variance reconstruction")

message("Covariates: installed-package portability and saved fit")
.cvt_saved <- tempfile(fileext = ".rds")
saveRDS(.cvt_fit, .cvt_saved)
.cvt_close(readRDS(.cvt_saved)$contributions, .cvt_fit$contributions, "RDS replay")
.cvt_close(confint(readRDS(.cvt_saved)), confint(.cvt_fit), "RDS interval replay")
unlink(.cvt_saved)
.cvt_oldwd <- getwd()
tryCatch({
  setwd(tempdir())
  .cvt_installed <- do.call(LatentOutcomes::measurement_bridge_covariate_ate, .cvt_args)
  .cvt_close(.cvt_installed$contributions, .cvt_fit$contributions,
    "covariate estimator works outside project working directory")
}, finally = setwd(.cvt_oldwd))
message(length(.cvt_checks), " covariate-extension checks passed.")
