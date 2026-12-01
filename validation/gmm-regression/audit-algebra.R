# Independent audit: does not call estimator solvers to form reference answers.
# Run from the package source root: Rscript validation/gmm-regression/audit-algebra.R
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1L]) else normalizePath('.')
for (file in list.files(file.path(root, 'R'), pattern = '\\.R$', full.names = TRUE)) source(file)
close <- function(x, y, tolerance = 1e-10) stopifnot(max(abs(x - y)) < tolerance)

# Saturated finite W: all representers equal the regressors, so auxiliary
# contrasts vanish. Solve roundoff must not create spurious information.
set.seed(626); n <- 1200
z <- rbinom(n, 1, .5); y2 <- rbinom(n, 1, .2 + .5 * z)
dat <- data.frame(Z = z, Y2 = y2, Y1 = .3 + .7 * y2 + rnorm(n))
fit <- estlatent_gmm(c('Y1', 'Y2'), 'Z', instruments = list(Y2 = 'Z'),
  data = dat, measurement_types = c(Y2 = 'categorical'), mod = eta ~ Z,
  cross_validate = FALSE, control = list(bridge_penalty = 0), n_folds = 3, seed = 3)
D <- model.matrix(~ Z, dat); Qi <- solve(crossprod(D))
beta <- drop(Qi %*% crossprod(D, dat$Y1))
V <- Qi %*% crossprod(D * drop(dat$Y1 - D %*% beta)) %*% Qi
close(coef(fit), beta); close(vcov(fit), V); stopifnot(fit$contrast_rank == 0L)
cat('Saturated finite instruments: benchmark OLS and HC0 verified.\n')

set.seed(8829); n <- 900
z <- rbinom(n, 1, .45); x1 <- rnorm(n); x2 <- rnorm(n)
eta <- .4 + .6 * z + .3 * x1 - .2 * x2 + rnorm(n)
dat <- data.frame(Y1 = eta + rnorm(n), Y2 = 1 + 1.5 * eta + rnorm(n),
  Y3 = -.5 + .8 * eta + rnorm(n), Z = z, X1 = x1, X2 = x2)
a <- list(outcomes = c('Y1', 'Y2', 'Y3'), treatment = 'Z',
  covariates = c('X1', 'X2'), instruments = list(Y2 = c('Z', 'X1', 'X2', 'Y3'),
    Y3 = c('Z', 'X1', 'X2', 'Y2')), data = dat, mod = eta ~ Z + X1 + X2,
  n_folds = 3, seed = 77, cross_validate = FALSE,
  bridge_basis = list(type = 'poly', degree = 1),
  instrument_basis = list(type = 'poly', degree = 1), control = list(bridge_penalty = 0))
f <- do.call(estlatent_gmm, a)
J <- do.call(rbind, rep(list(f$gram_matrix), 3L)); L <- f$gmm_operator
close(L %*% J, diag(4))
close(vcov(f), L %*% f$moment_covariance %*% t(L) / n)
cat('Full stacked-moment operator and sandwich verified.\n')
b <- a; b$data$X1 <- b$data$X1 * 10
f2 <- do.call(estlatent_gmm, b); S <- diag(c(1, 1, 10, 1))
close(coef(f), S %*% coef(f2)); close(vcov(f), S %*% vcov(f2) %*% S)
cat('Regressor unit invariance verified for estimates and covariance.\n')
c <- a; c$cluster <- rep(1:157, length.out = n)
c$fold_id <- (c$cluster - 1) %% 3 + 1
fc <- do.call(estlatent_gmm, c)
cluster_scores <- rowsum(fc$influence, c$cluster, reorder = FALSE)
close(vcov(fc), crossprod(cluster_scores) / n^2 * 157 / 156)
stopifnot(fc$df == 156L)
cat('Unequal-size cluster CR1 covariance and reference degrees of freedom verified.\n')

# Independent general matrix construction establishes the efficient-GMM
# control-variate identity without calling any package estimation helper.
set.seed(931); n <- 500
D <- cbind(1, rbinom(n, 1, .5), rnorm(n))
y <- drop(D %*% c(.3, .5, -.2)) + rnorm(n)
H <- cbind(.4 * (y - drop(D %*% c(.3, .5, -.2))) + rnorm(n), rnorm(n), rnorm(n))
Q <- crossprod(D) / n; h <- colMeans(D * y); b0 <- solve(Q, h)
g0 <- D * drop(y - D %*% b0)
Omega <- cov(cbind(g0, H)) * (n - 1) / n
B <- Omega[1:3, 4:6] %*% solve(Omega[4:6, 4:6])
b_control <- solve(Q, h - B %*% colMeans(H))
A <- rbind(Q, matrix(0, 3, 3)); m <- c(h, colMeans(H)); W <- solve(Omega)
L <- solve(t(A) %*% W %*% A, t(A) %*% W); b_stack <- L %*% m
v1 <- cov((D * drop(y - D %*% b_control) - H %*% t(B)) %*% solve(Q)) * (n - 1) / n^2
v2 <- L %*% (cov(cbind(D * drop(y - D %*% b_stack), H)) * (n - 1) / n) %*% t(L) / n
close(b_control, b_stack); close(v1, v2)
cat('General efficient control-variate and full stacked-GMM identity verified.\n')
