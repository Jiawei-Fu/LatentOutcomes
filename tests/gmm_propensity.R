# Independently reconstructed estimated-propensity GMM scores and standard errors.
library(LatentOutcomes)
helper <- if (file.exists('helpers/gmm_propensity_reference.R'))
  'helpers/gmm_propensity_reference.R' else
  if (file.exists('LatentOutcomes/tests/helpers/gmm_propensity_reference.R'))
    'LatentOutcomes/tests/helpers/gmm_propensity_reference.R' else
      'tests/helpers/gmm_propensity_reference.R'
source(helper)
gp_close <- function(a, b, tol = 2e-7)
  stopifnot(isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE)))
gp_error <- function(expr, pattern) {
  result <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(result, 'error'), grepl(pattern, conditionMessage(result)))
}
gp_args <- function(dat) list(outcomes = c('Y1', 'Y2', 'Y3'), treatment = 'Z',
  assignment_prob = 'estimate', covariates = 'X',
  instruments = list(Y2 = c('Z', 'X', 'Y3'), Y3 = c('Z', 'X', 'Y2')),
  data = dat, bridge_basis = list(type = 'poly', degree = 1L), n_folds = 3L, seed = 194L,
  cross_validate = FALSE,
  instrument_basis = list(type = 'poly', degree = 2L,
    by_variable = list(X = list(type = 'poly', degree = 1L))),
  propensity_control = nsi_propensity_control(penalty_grid = .01,
    tolerance = 1e-11), control = list(keep_fits = TRUE, bridge_penalty = 0))
gp_compare <- function(fit, reference) {
  gp_close(fit$estimate, reference$estimate)
  gp_close(fit$se, reference$se)
  gp_close(fit$score_matrix, reference$scores)
  gp_close(fit$moment_covariance, reference$covariance)
  gp_close(fit$gmm_weights, reference$weights)
  gp_close(fit$propensity_predictions, reference$probability)
  gp_close(fit$representer_predictions, reference$representers)
  gp_close(fit$bridge_predictions, reference$bridges)
  gp_close(vcov(fit)[1L, 1L], reference$variance)
  gp_close(fit$influence, fit$contributions - fit$estimate)
  gp_close(sum(fit$gmm_weights), 1)
}

dat <- gp_generate(1200L, effect = .3, seed = 294001L)
args <- gp_args(dat)
fit <- do.call(estlatent_gmm, args)
reference <- gp_reference(dat, fit$fold_id)
gp_compare(fit, reference)
stopifnot(isTRUE(fit$settings$estimated_propensity),
  length(fit$propensity_fits) == max(fit$fold_id),
  all(fit$propensity_predictions > 0 & fit$propensity_predictions < 1))
for (k in seq_along(fit$propensity_fits)) {
  stopifnot(identical(sort(fit$propensity_fits[[k]]$training_indices),
    which(fit$fold_id != k)))
  # The representer target must use predictions from this training model,
  # not the OOF predictions produced by other outer models.
  tr <- which(fit$fold_id != k)
  e <- reference$models[[k]]$logistic$probability[tr]
  a <- dat$Z[tr] / e - (1 - dat$Z[tr]) / (1 - e)
  for (j in c('Y2', 'Y3')) {
    P <- fit$fold_fits[[k]]$bridges[[j]]$p_basis$X
    gp_close(fit$fold_fits[[k]]$representers[[j]]$target, drop(crossprod(P, a) / length(tr)))
  }
}

# Efficient and identity pooling, and the same data with oracle probabilities.
identity_args <- args; identity_args$gmm_weight <- 'identity'
identity_fit <- do.call(estlatent_gmm, identity_args)
gp_compare(identity_fit, gp_reference(dat, identity_fit$fold_id, weight = 'identity'))
oracle_args <- args; oracle_args$assignment_prob <- dat$e
oracle_args$propensity_control <- NULL
oracle <- do.call(estlatent_gmm, oracle_args)
gp_compare(oracle, gp_reference(dat, oracle$fold_id, known_probability = dat$e))
stopifnot(!isTRUE(oracle$settings$estimated_propensity))

# Unequal clusters: reconstruct all score covariances and CR1 t intervals.
cluster_args <- args
cluster_args$cluster <- rep(seq_len(251L), length.out = nrow(dat))
cluster_args$fold_id <- (cluster_args$cluster - 1L) %% 3L + 1L
cluster_fit <- do.call(estlatent_gmm, cluster_args)
gp_compare(cluster_fit, gp_reference(dat, cluster_fit$fold_id,
  cluster = cluster_args$cluster))
gp_close(confint(cluster_fit)[1L, ], cluster_fit$estimate + c(-1, 1) *
  qt(.975, 250) * cluster_fit$se)
cluster_args$small_sample <- FALSE
cluster0 <- do.call(estlatent_gmm, cluster_args)
gp_compare(cluster0, gp_reference(dat, cluster0$fold_id,
  cluster = cluster_args$cluster, small_sample = FALSE))
gp_close(cluster_fit$se / cluster0$se, sqrt(251 / 250))

# Nonparametric categorical bridge and binary categorical propensity covariate.
cat_data <- simulate_nsi(1200L, effect = .06, seed = 294002L)
cat_args <- gp_args(cat_data)
cat_args$bridge_basis <- NULL; cat_args$instrument_basis <- NULL
cat_args$measurement_types <- c(Y2 = 'categorical', Y3 = 'categorical')
cat_args$covariate_types <- c(X = 'categorical')
cat_fit <- do.call(estlatent_gmm, cat_args)
gp_compare(cat_fit, gp_reference(cat_data, cat_fit$fold_id,
  categorical = TRUE, x_categorical = TRUE))
dependent <- cat_args; dependent$calibration <- 'covariate_dependent'
dependent_fit <- do.call(estlatent_gmm, dependent)
gp_compare(dependent_fit, gp_reference(cat_data, dependent_fit$fold_id,
  categorical = TRUE, x_categorical = TRUE, calibration = 'covariate_dependent'))

# Continuous nonparametric polynomial span, independent of the centered basis.
polynomial <- args; polynomial$first_stage <- 'nonparametric'
polynomial$bridge_basis <- list(type = 'poly', degree = 2L)
polynomial$control$bridge_penalty <- 0
polynomial_fit <- do.call(estlatent_gmm, polynomial)
gp_compare(polynomial_fit, gp_reference(dat, polynomial_fit$fold_id, degree = 2L))

# Nested propensity tuning uses only outer training observations. Changing an
# evaluation fold's Z, X and all outcomes cannot change that fold's model.
cv_args <- args; cv_args$cross_validate <- TRUE; cv_args$control$bridge_penalty <- NULL
cv_args$cv_control <- gmm_cv_control(n_folds = 2L, bridge_grid = 0,
  validation_instrument_basis = args$instrument_basis)
cv_args$regression_control <- nsi_regression_control(n_folds = 2L,
  basis_grid = list(linear = list(type = 'poly', degree = 1L)), penalty_grid = 0)
cv_args$propensity_control <- nsi_propensity_control(n_folds = 2L,
  penalty_grid = c(.01, 1), tolerance = 1e-11)
cv_fit <- do.call(estlatent_gmm, cv_args)
changed <- dat; held <- which(cv_fit$fold_id == 1L)
changed$Z[held] <- 1 - changed$Z[held]
changed$X[held] <- changed$X[held] + .07
for (j in c('Y1', 'Y2', 'Y3')) changed[[j]][held] <- changed[[j]][held] + .1
cv_args$data <- changed; cv_args$fold_id <- cv_fit$fold_id
changed_fit <- do.call(estlatent_gmm, cv_args)
stopifnot(identical(cv_fit$fold_fits[[1L]], changed_fit$fold_fits[[1L]]),
  identical(cv_fit$propensity_fits[[1L]], changed_fit$propensity_fits[[1L]]),
  identical(cv_fit$cv[[1L]], changed_fit$cv[[1L]]))
for (k in seq_along(cv_fit$propensity_fits)) {
  pf <- cv_fit$propensity_fits[[k]]
  stopifnot(length(intersect(pf$cv$folds$row, which(cv_fit$fold_id == k))) == 0L,
    all(pf$cv$records$status == 'ok'), is.finite(pf$selected$multiplier))
}
# Inner propensity tuning must also keep each cluster intact.
cc <- cv_args; cc$data <- dat; cc$cluster <- cluster_args$cluster
cc$fold_id <- cluster_args$fold_id
cc_fit <- do.call(estlatent_gmm, cc)
for (pf in cc_fit$propensity_fits) {
  ii <- pf$cv$folds$row; ff <- pf$cv$folds$fold
  stopifnot(all(vapply(split(ff, cc$cluster[ii]), function(x)
    length(unique(x)), integer(1)) == 1L))
}

# Benchmark-only estimated propensities reduce to independent AIPW algebra;
# an intercept-only propensity without covariates is the training treated share.
one <- args; one$outcomes <- 'Y1'; one$instruments <- list()
one_fit <- do.call(estlatent_gmm, one)
one_ref <- gp_reference(dat, one_fit$fold_id, auxiliaries = character())
gp_close(one_fit$estimate, one_ref$estimate); gp_close(one_fit$se, one_ref$se)
one$covariates <- NULL
one0 <- do.call(estlatent_gmm, one)
gp_close(one0$propensity_predictions,
  vapply(seq_len(nrow(dat)), function(i) mean(dat$Z[one0$fold_id != one0$fold_id[i]]), numeric(1)))

# Configuration and public methods retain explicit assumptions and RNG state.
bad <- args; bad$assignment_prob <- .5
gp_error(do.call(estlatent_gmm, bad), 'propensity_control')
bad <- args; bad$instruments <- list(Y2 = c('Z', 'Y3'), Y3 = c('Z', 'Y2'))
gp_error(do.call(estlatent_gmm, bad), 'every covariate')
set.seed(294003L); rng <- .Random.seed; before <- serialize(fit, NULL)
s <- summary(fit)
stopifnot(identical(rng, .Random.seed), identical(before, serialize(fit, NULL)),
  any(grepl('estimated', capture.output(print(s)), ignore.case = TRUE)))
gp_close(s$coefficients[1L, 1L], fit$estimate)
gp_close(s$coefficients[1L, 2L], fit$se)
gp_close(s$coefficients[1L, 4L], 2 * pnorm(-abs(fit$estimate / fit$se)))
cat('Estimated-propensity GMM tests passed: independent logistic/IV/GMM scores, estimates, SEs, clusters and isolation.\n')
