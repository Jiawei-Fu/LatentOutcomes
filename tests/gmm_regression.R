# Independent raw-coordinate checks of the regression estimand and sandwich.
library(LatentOutcomes)
reg_close <- function(x, y, tolerance = 2e-8) stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y),
  tolerance = tolerance, check.attributes = FALSE)))
reg_error <- function(expr, pattern) {
  value <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(value, "error"), grepl(pattern, conditionMessage(value)))
}
reg_cov <- function(x, cluster = NULL) {
  x <- sweep(x, 2L, colMeans(x), "-")
  if (!is.null(cluster)) x <- rowsum(x, cluster, reorder = FALSE)
  crossprod(x)
}
reg_reference <- function(dat, folds, weight = "efficient", cluster = NULL,
                          sem_parameters = NULL, small_sample = TRUE) {
  D <- model.matrix(~ Z + X1 + X2, dat); n <- nrow(D); p <- ncol(D)
  Q <- crossprod(D) / n; Qi <- solve(Q); h0 <- D * dat$Y1
  delta <- matrix(0, n, 2L * p)
  phi <- matrix(NA_real_, n, 2L, dimnames = list(NULL, c("Y2", "Y3")))
  qout <- vector("list", 2L)
  for (j in 1:2) {
    outcome <- c("Y2", "Y3")[j]; other <- c("Y3", "Y2")[j]
    P <- cbind(1, dat[[outcome]])
    B <- model.matrix(as.formula(paste("~ Z * X1 * X2 *", other)), dat)
    q <- matrix(NA_real_, n, p)
    for (k in sort(unique(folds))) {
      tr <- which(folds != k); va <- which(folds == k)
      G <- crossprod(B[tr, , drop = FALSE]) / length(tr)
      C <- crossprod(B[tr, , drop = FALSE], P[tr, , drop = FALSE]) / length(tr)
      GiC <- solve(G, C); normal <- crossprod(C, GiC)
      theta <- if (is.null(sem_parameters)) solve(normal,
        crossprod(GiC, crossprod(B[tr, , drop = FALSE], dat$Y1[tr]) / length(tr))) else {
          fitted <- sem_parameters[[k]]
          c(fitted$intercepts["Y1"] - fitted$intercepts[outcome] / fitted$loadings[outcome],
            1 / fitted$loadings[outcome])
        }
      target <- crossprod(P[tr, , drop = FALSE], D[tr, , drop = FALSE]) / length(tr)
      q[va, ] <- B[va, , drop = FALSE] %*% GiC %*% solve(normal, target)
      q[va, 1L] <- 1
      phi[va, j] <- drop(P[va, , drop = FALSE] %*% theta)
    }
    delta[, (j - 1L) * p + seq_len(p)] <- (q - D) * (dat$Y1 - phi[, j])
    qout[[j]] <- q
  }
  beta0 <- drop(Qi %*% colMeans(h0))
  g0 <- h0 - D * drop(D %*% beta0)
  # On this design the six non-intercept contrasts have full rank.
  active <- c(2:4, 6:8); dc <- delta[, active, drop = FALSE]
  Bcoef <- matrix(0, p, ncol(delta))
  if (weight == "efficient") {
    omega <- reg_cov(cbind(g0, dc), cluster) / n
    Bcoef[, active] <- t(solve(omega[5:10, 5:10], omega[5:10, 1:4]))
    # A direct optimal GMM calculation on the reduced stacked moments must
    # agree with the control-variate implementation and use all covariances.
    A <- rbind(Q, matrix(0, 6L, p)); h <- c(colMeans(h0), colMeans(dc))
    direct <- solve(crossprod(A, solve(omega, A)), crossprod(A, solve(omega, h)))
  } else {
    Bcoef[, 1:4] <- Bcoef[, 5:8] <- -diag(p) / 3
    direct <- Qi %*% (colMeans(h0) + rowSums(matrix(colMeans(delta), p, 2L)) / 3)
  }
  numerator <- h0 - delta %*% t(Bcoef)
  beta <- drop(Qi %*% colMeans(numerator))
  influence <- (numerator - D * drop(D %*% beta)) %*% Qi
  factor <- if (is.null(cluster) || !small_sample) 1 else
    length(unique(cluster)) / (length(unique(cluster)) - 1L)
  V <- factor * reg_cov(influence, cluster) / n^2
  reg_close(beta, direct)
  list(coefficients = beta, vcov = V, influence = influence,
    bridges = phi, representers = qout)
}

set.seed(82071)
n <- 900L
Z <- rbinom(n, 1, .5); X1 <- rnorm(n); X2 <- rnorm(n)
eta <- .25 + .4 * Z + .6 * X1 - .3 * X2 + rnorm(n)
dat <- data.frame(Y1 = eta + rnorm(n), Y2 = 2 + 1.3 * eta + rnorm(n),
  Y3 = -1 + .8 * eta + rnorm(n), Z = Z, X1 = X1, X2 = X2)
args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  instruments = list(Y2 = c("Z", "X1", "X2", "Y3"),
    Y3 = c("Z", "X1", "X2", "Y2")), covariates = c("X1", "X2"),
  data = dat, mod = eta ~ Z + X1 + X2,
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L),
  n_folds = 3L, cross_validate = FALSE, seed = 819L,
  control = list(bridge_penalty = 0, keep_fits = TRUE))
fit <- do.call(estlatent_gmm, args)
automatic <- args
automatic$instruments <- NULL
auto_fit <- do.call(estlatent_gmm, automatic)
reg_close(coef(auto_fit), coef(fit))
reg_close(vcov(auto_fit), vcov(fit))
stopifnot(identical(auto_fit$settings$instrument_names, args$instruments),
  identical(auto_fit$settings$assignment_source, "not_used_for_regression"))
ref <- reg_reference(dat, fit$fold_id)
reg_close(coef(fit), ref$coefficients); reg_close(vcov(fit), ref$vcov)
reg_close(fit$influence, ref$influence)
reg_close(fit$bridge_predictions, ref$bridges)
for (j in 1:2) reg_close(fit$representer_predictions[[j]], ref$representers[[j]])
stopifnot(inherits(fit, "estlatent_gmm_regression"), fit$contrast_rank == 6L,
  length(coef(fit)) == 4L, nobs(fit) == n)
reg_close(drop(fit$gmm_operator %*% colMeans(fit$score_matrix)), coef(fit))
reg_close(fit$gmm_operator %*% fit$jacobian, -diag(4))
reg_close(vcov(fit), fit$gmm_operator %*% fit$moment_covariance %*%
  t(fit$gmm_operator) / n)
reg_close(confint(fit, "Z"), coef(fit)["Z"] + c(-1, 1) * qnorm(.975) * fit$se["Z"])
reg_close(summary(fit)$coefficients[, "Estimate"], coef(fit))
reg_close(summary(fit)$coefficients[, "Std. Error"], fit$se)
stopifnot(any(grepl("latent outcome regression", capture.output(print(fit)), ignore.case = TRUE)))

identity_args <- args; identity_args$gmm_weight <- "identity"
identity_fit <- do.call(estlatent_gmm, identity_args)
identity_ref <- reg_reference(dat, identity_fit$fold_id, "identity")
reg_close(coef(identity_fit), identity_ref$coefficients)
reg_close(vcov(identity_fit), identity_ref$vcov)

# Unequal clusters, cluster-preserving folds, CR0/CR1 and t intervals.
cluster_args <- args
cluster_args$cluster <- rep(seq_len(197L), length.out = n)
cluster_args$fold_id <- (cluster_args$cluster - 1L) %% 3L + 1L
cluster_fit <- do.call(estlatent_gmm, cluster_args)
cluster_ref <- reg_reference(dat, cluster_fit$fold_id, cluster = cluster_args$cluster)
reg_close(coef(cluster_fit), cluster_ref$coefficients)
reg_close(vcov(cluster_fit), cluster_ref$vcov)
reg_close(confint(cluster_fit, 2), coef(cluster_fit)[2] + c(-1, 1) * qt(.975, 196) * cluster_fit$se[2])
cluster_args$small_sample <- FALSE
cr0 <- do.call(estlatent_gmm, cluster_args)
reg_close(vcov(cluster_fit), vcov(cr0) * 197 / 196)

# Benchmark-only mode is exactly OLS and the heteroskedastic HC0 covariance,
# including random-design variability (not variance of D*Y scores alone).
benchmark_args <- args; benchmark_args$outcomes <- "Y1"; benchmark_args$instruments <- list()
benchmark_args$bridge_basis <- NULL; benchmark_args$instrument_basis <- NULL
benchmark_args$control <- list()
benchmark <- do.call(estlatent_gmm, benchmark_args)
ordinary <- lm(Y1 ~ Z + X1 + X2, data = dat)
D <- model.matrix(ordinary); bread <- solve(crossprod(D))
ols_vcov <- bread %*% crossprod(D * residuals(ordinary)) %*% bread
reg_close(coef(benchmark), coef(ordinary)); reg_close(vcov(benchmark), ols_vcov)
stopifnot(benchmark$contrast_rank == 0L)

# Regressor unit changes must transform coefficients and covariance coherently.
rescaled_args <- args; rescaled_args$data$X1 <- 1e6 * dat$X1
rescaled <- do.call(estlatent_gmm, rescaled_args)
rescale <- diag(c(1, 1, 1 / 1e6, 1))
reg_close(coef(rescaled), rescale %*% coef(fit))
reg_close(vcov(rescaled), rescale %*% vcov(fit) %*% rescale)
stopifnot(rescaled$covariance_rank == fit$covariance_rank)

# R can give a factor contrast and a different observed column the same label.
collision_data <- transform(dat, X = factor(ifelse(X1 > 0, "b", "a")), Xb = X2)
collision <- estlatent_gmm("Y1", "Z", instruments = list(), data = collision_data,
  covariates = c("X", "Xb"), mod = eta ~ Z + X + Xb, n_folds = 3L, seed = 819L)
ordinary <- lm(Y1 ~ Z + X + Xb, collision_data)
raw_design <- model.matrix(ordinary)
inverse <- solve(crossprod(raw_design))
ols_se <- sqrt(diag(inverse %*% crossprod(raw_design * residuals(ordinary)) %*% inverse))
reference_ci <- outer(coef(ordinary), c(1, 1)) + outer(ols_se, qnorm(c(.025, .975)))
stopifnot(!anyDuplicated(names(coef(collision))))
reg_close(confint(collision), reference_ci)
reg_close(confint(collision, names(coef(collision))[4L]), reference_ci[4L, ])
saved <- collision
names(saved$coefficients) <- names(saved$se) <- colnames(raw_design)
reg_close(confint(saved, 4L), reference_ci[4L, ])
reg_error(confint(saved, "Xb"), "numeric indices")

# Named and one-sided formulas agree, fixed interactions and pointwise
# transforms work, while external/adaptive expressions and omitted data fail.
one <- args; one$mod <- "~ Z + X1 + X2"
reg_close(coef(do.call(estlatent_gmm, one)), coef(fit))
interaction <- args; interaction$mod <- eta ~ Z * X1 + X2 + I(X2^2)
stopifnot(length(coef(do.call(estlatent_gmm, interaction))) == 6L)
bad <- args; bad$mod <- eta ~ Z + undeclared
reg_error(do.call(estlatent_gmm, bad), "declared covariates")
bad$mod <- Y1 ~ Z + X1
reg_error(do.call(estlatent_gmm, bad), "left side")
bad$mod <- eta ~ Z + poly(X1, 2)
reg_error(do.call(estlatent_gmm, bad), "Unsupported function")
bad$mod <- eta ~ Z + X1 + I(2 * X1)
reg_error(do.call(estlatent_gmm, bad), "rank deficient")
bad$mod <- eta ~ Z + log(X1)
suppressWarnings(reg_error(do.call(estlatent_gmm, bad), "finite design"))
bad <- args; bad$assignment_prob <- .5
reg_error(do.call(estlatent_gmm, bad), "assignment_prob")
bad$assignment_prob <- "estimate"
reg_error(do.call(estlatent_gmm, bad), "assignment_prob")
reg_error(confint(fit, "missing"), "available regression")

# Exact finite-instrument representers equal D for nonconstant regressors too.
# Roundoff in q-D must not create normalized artificial GMM corrections.
finite <- data.frame(Y1 = rnorm(600), Y2 = rbinom(600, 1, .5),
  Z = rep(c(0, 1), 300))
finite$Y2[seq(1, 600, by = 5)] <- finite$Z[seq(1, 600, by = 5)]
finite_fit <- estlatent_gmm(c("Y1", "Y2"), "Z", instruments = list(Y2 = "Z"),
  data = finite, measurement_types = c(Y2 = "categorical"), mod = eta ~ Z,
  n_folds = 3L, seed = 51L, cross_validate = FALSE)
reg_close(coef(finite_fit), coef(lm(Y1 ~ Z, finite)))
stopifnot(finite_fit$contrast_rank == 0L)

# SEM bridges enter exactly the same regression moments and full sandwich.
if (requireNamespace("lavaan", quietly = TRUE)) {
  sem_args <- args; sem_args$bridge_basis <- NULL
  sem_args$control <- list(keep_fits = TRUE)
  sem_args$measurement_models <- "eta =~ 1*Y1 + Y2 + Y3"
  sem <- do.call(estlatent_gmm, sem_args)
  sem_args$instruments <- NULL
  auto_sem <- do.call(estlatent_gmm, sem_args)
  reg_close(coef(auto_sem), coef(sem))
  reg_close(vcov(auto_sem), vcov(sem))
  sem_ref <- reg_reference(dat, sem$fold_id, sem_parameters = sem$measurement_fits)
  reg_close(coef(sem), sem_ref$coefficients); reg_close(vcov(sem), sem_ref$vcov)
  reg_close(sem$bridge_predictions, sem_ref$bridges)
  stopifnot(sem$settings$first_stage == "sem", length(sem$measurement_fits) == 3L)
}

# An evaluation outcome cannot alter its own nuisance training or CV records.
changed <- args; changed$fold_id <- fit$fold_id
held <- which(fit$fold_id == 1L)
changed$data$Y1[held] <- changed$data$Y1[held] + 1
changed_fit <- do.call(estlatent_gmm, changed)
stopifnot(identical(fit$fold_fits[[1L]], changed_fit$fold_fits[[1L]]))
reg_close(fit$bridge_predictions[held, ], changed_fit$bridge_predictions[held, ])

# Regression mode also exercises the default nonparametric, nested bridge-only
# selection path and categorical covariate-dependent calibration.
categorical <- simulate_nsi(900, seed = 241)
cat_args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  instruments = list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2")),
  covariates = "X", covariate_types = c(X = "categorical"),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  data = categorical, mod = eta ~ Z + X, n_folds = 3L, seed = 55,
  cv_control = gmm_cv_control(n_folds = 2L))
categorical_fit <- do.call(estlatent_gmm, cat_args)
selected <- nsi_tuning(categorical_fit)
stopifnot(nrow(selected) == 6L, all(is.finite(selected$bridge_penalty)),
  all(is.na(selected$correction_penalty)))
stopifnot(all(is.finite(coef(categorical_fit))),
  all(vapply(categorical_fit$cv, function(x) identical(x$stage, "bridge_only"), logical(1))))
cat_args$calibration <- "covariate_dependent"
dependent <- do.call(estlatent_gmm, cat_args)
stopifnot(all(is.finite(coef(dependent))), dependent$contrast_rank <= 4L)
