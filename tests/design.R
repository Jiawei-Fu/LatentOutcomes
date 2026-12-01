# Independent checks of design extensions in the installed namespace.
library(LatentOutcomes)
ns <- asNamespace("LatentOutcomes")
internal <- function(name) get(name, envir = ns, inherits = FALSE)
close <- function(x, y, tolerance = 1e-10) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
}
expect_error <- function(expr, pattern) {
  value <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(value, "error"), grepl(pattern, conditionMessage(value)))
}
set.seed(761)
n <- 600L
X <- rnorm(n); Z <- rbinom(n, 1, plogis(.35 * X))
eta <- .4 * Z + X + rnorm(n)
dat <- data.frame(Y1 = eta + rnorm(n), Y2 = eta + rnorm(n),
  Y3 = eta + rnorm(n), Z = Z, X = X, id = rep(seq_len(200L), each = 3L))

# Ordinary IID fits reduce exactly to the audited main engine.
raw <- measurement_bridge_ate("Y1", "Z", .5, list(), data = dat,
  n_folds = 3, seed = 21, cross_validate = FALSE)
wrapped <- estlatent_nsi("Y1", "Z", .5, list(), data = dat,
  n_folds = 3, seed = 21, cross_validate = FALSE)
close(coef(wrapped), coef(raw)); close(vcov(wrapped), vcov(raw))
close(confint(wrapped), confint(raw))

# Grouped folds, independent CR0/CR1 formula, and t intervals/p-values.
arguments <- list(outcomes = "Y1", treatment = "Z", assignment_prob = .5,
  instruments = list(), covariates = "X", data = dat, cluster = "id",
  n_folds = 3L, seed = 22L, cross_validate = FALSE)
set.seed(762); rng_before <- .Random.seed
fit <- do.call(estlatent_nsi, arguments)
stopifnot(identical(rng_before, .Random.seed))
stopifnot(all(vapply(split(fit$fold_id, dat$id), function(f) length(unique(f)), integer(1)) == 1L))
scores <- fit$contributions - mean(fit$contributions)
cluster_sums <- as.numeric(tapply(scores, dat$id, sum))
expected_var <- 200 / 199 * sum(cluster_sums^2) / n^2
close(vcov(fit)[1, 1], expected_var)
close(unname(confint(fit)), matrix(fit$estimate + c(-1, 1) * qt(.975, 199) * sqrt(expected_var), nrow = 1))
close(summary(fit)$coefficients[1, 4], 2 * pt(-abs(fit$estimate / fit$se), 199))
cr0 <- do.call(estlatent_nsi, c(arguments, list(small_sample = FALSE)))
close(vcov(cr0)[1, 1], expected_var * 199 / 200)
expect_error(do.call(estlatent_nsi, c(arguments, list(fold_id = rep(1:3, length.out = n)))), "split")
expect_error(estlatent_nsi("Y1", "Z", .5, list(), data = dat, cluster = rep(1, n)), "two")
expect_error(estlatent_nsi("Y1", "Z", .5, list(), data = dat,
  propensity_control = nsi_propensity_control()), "requires")

expect_error(estlatent_nsi("Y1", "Z", "estimate", list(), data = dat,
  bridge_mode = "adjustment_only"), "conditional")

# Intercept-only logistic regression has a known exact probability solution.
intercept <- estlatent_nsi("Y1", "Z", "estimate", list(), data = dat,
  n_folds = 3, seed = 23, cross_validate = FALSE)
for (k in unique(intercept$fold_id)) {
  va <- intercept$fold_id == k
  close(intercept$propensity_predictions[va], rep(mean(dat$Z[!va]), sum(va)))
}

# All bridge and nuisance tuning levels use grouped training-only folds.
basis <- list(type = "poly", degree = 1L)
arguments <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = "estimate", instruments = list(Y2 = c("Z", "X", "Y3"),
  Y3 = c("Z", "X", "Y2")), covariates = "X", data = dat, cluster = "id",
  n_folds = 3L, seed = 24L, bridge_basis = basis, instrument_basis = basis,
  control = measurement_bridge_control(failure_action = "error", keep_fits = TRUE),
  cv_control = measurement_bridge_covariate_cv_control(bridge_grid = 0,
    correction_grid = c(.1, 1), validation_instrument_basis = basis),
  regression_control = measurement_bridge_regression_control(
    basis_grid = list(linear = basis), penalty_grid = c(0, .1)),
  propensity_control = nsi_propensity_control(penalty_grid = c(.1, 1)))
fit <- do.call(estlatent_nsi, arguments)
check_grouped <- function(table, allowed) {
  if (is.null(table)) return(invisible(NULL))
  stopifnot(all(table$row %in% allowed))
  groups <- dat$id[table$row]
  stopifnot(all(vapply(split(table$fold, groups), function(x) length(unique(x)), integer(1)) == 1L))
}
for (k in seq_along(fit$fold_fits)) {
  outer <- fit$fold_fits[[k]]; allowed <- outer$train_indices
  check_grouped(fit$propensity_fits[[k]]$cv$folds, allowed)
  for (table in fit$regression_cv[[k]]$folds) check_grouped(table, allowed)
  tuning <- fit$cv[[k]]
  stopifnot(identical(tuning$validation_independence, "clusters"))
  for (l in seq_along(tuning$training_indices)) {
    tr <- tuning$training_indices[[l]]; va <- tuning$validation_indices[[l]]
    stopifnot(!length(intersect(dat$id[tr], dat$id[va])), all(c(tr, va) %in% allowed))
    inner <- tuning$regression_metadata[[l]]
    check_grouped(inner$propensity$cv$folds, tr)
    stopifnot(setequal(inner$propensity$training_indices, tr))
    for (table in inner$cv$folds) check_grouped(table, tr)
  }
}

# Changing the outer evaluation outcomes cannot change its trained nuisances.
changed <- dat
heldout <- which(fit$fold_id == 1L)
changed$Y1[heldout] <- changed$Y1[heldout] + 100
changed$Y2[heldout] <- changed$Y2[heldout] - 50
arguments$data <- changed; arguments$fold_id <- fit$fold_id
refit <- do.call(estlatent_nsi, arguments)
close(refit$fold_fits[[1]]$regression, fit$fold_fits[[1]]$regression)
close(refit$propensity_fits[[1]], fit$propensity_fits[[1]])
close(refit$cv[[1]], fit$cv[[1]])

# Known-probability adjustment-only mode projects corrections and keeps projection
# learner tuning separate, with intact clusters at both nesting levels.
projection_args <- arguments
projection_args$data <- dat
projection_args$assignment_prob <- .5
projection_args$propensity_control <- NULL
projection_args$fold_id <- NULL
projection_args$bridge_mode <- "adjustment_only"
projection_args$instruments <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))
projection_args$projection_control <- measurement_bridge_regression_control(
  basis_grid = list(linear = basis), penalty_grid = c(0, .1))
projected <- do.call(estlatent_nsi, projection_args)
close(projected$corrections, projected$raw_corrections - projected$projection_adjustment)
close(projected$contributions, projected$benchmark_contributions + rowSums(projected$corrections))
for (k in seq_along(projected$fold_fits)) {
  tr <- projected$fold_fits[[k]]$train_indices
  for (table in projected$projection_cv[[k]]$folds) check_grouped(table, tr)
  tuning <- projected$cv[[k]]
  for (l in seq_along(tuning$projection_metadata)) {
    meta <- tuning$projection_metadata[[l]]
    for (table in meta$cv$folds) check_grouped(table, meta$training_indices)
  }
}

# Cross-cluster U-statistic equals an explicit independent-pairs computation.
B <- cbind(1, c(-1, 0, 2, 3)); residual <- c(2, -1, 1, 3)
clusters <- c("a", "a", "b", "c"); R <- chol(diag(2))
loss <- internal(".nsi_moment_loss")(B, residual, R, "u_statistic", clusters)
q <- B * residual; numerator <- denominator <- 0
for (i in 1:4) for (j in 1:4) if (clusters[i] != clusters[j]) {
  numerator <- numerator + sum(q[i, ] * q[j, ]); denominator <- denominator + 1
}
close(loss$value, numerator / denominator)
expect_error(internal(".nsi_moment_loss")(B, residual, R, "u_statistic", rep("a", 4)), "two")

# Serialized fits retain the design-aware methods outside the source workspace.
path <- tempfile(fileext = ".rds"); saveRDS(fit, path); restored <- readRDS(path); unlink(path)
close(coef(restored), coef(fit)); close(vcov(restored), vcov(fit)); close(confint(restored), confint(fit))
cat("Design extensions: all algebra, nesting, isolation and portability checks passed.\n")

# Unnamed or repeated support fields must not silently change the category dictionary.
for (invalid_support in list(list(list(Y2 = 0:4)),
    list(levels = list(Y2 = 0:4), levels = list(Y2 = 0:2)))) {
  err <- tryCatch(nsi_control(support = invalid_support), error = identity)
  stopifnot(inherits(err, "error"), grepl("support", conditionMessage(err)))
}
