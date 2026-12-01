# Degree-one nonparametric sieve checks and the simplified public API.
library(LatentOutcomes)
close_linear <- function(x, y, tolerance = 1e-9) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
}
error_linear <- function(expr, pattern) {
  ans <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(ans, "error"), grepl(pattern, conditionMessage(ans)))
}
stopifnot(identical(nsi, estlatent_nsi),
  as.character(utils::packageVersion("LatentOutcomes")) >= "0.3.0")
set.seed(17632)
n <- 900L
Z <- rbinom(n, 1, .5); X <- rnorm(n)
latent <- .4 * Z + X + rnorm(n)
dat <- data.frame(Y1 = latent + rnorm(n), Y2 = 2 + .7 * latent + rnorm(n),
  Y3 = -1 + 1.2 * latent + rnorm(n), Z = Z, X = X,
  cluster = rep(seq_len(300L), each = 3L))
args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z", assignment_prob = .5,
  instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")), data = dat,
  instrument_basis = list(type = "poly", degree = 1L), cross_validate = FALSE,
  n_folds = 3L, seed = 31L,
  control = nsi_control(bridge_penalty = 0, correction_penalty = 0,
    failure_action = "error", keep_fits = TRUE))
fit <- do.call(estlatent_nsi,
  c(args, list(bridge_basis = list(type = "poly", degree = 1L))))
reference <- do.call(measurement_bridge_ate,
  c(args, list(bridge_basis = list(type = "poly", degree = 1L))))
close_linear(fit$contributions, reference$contributions)
close_linear(coef(fit), coef(reference)); close_linear(vcov(fit), vcov(reference))
stopifnot(identical(fit$settings$first_stage, "nonparametric"),
  identical(fit$population_model, "full_l2"),
  all(fit$diagnostics$folds$status == "ok"))
# Independent IV normal equations in raw [1, Yj] coordinates.
for (k in seq_along(fit$fold_fits)) {
  tr <- which(fit$fold_id != k)
  for (j in c("Y2", "Y3")) {
    bridge <- fit$fold_fits[[k]]$bridges[[j]]
    P <- cbind(1, dat[[j]][tr]); B <- bridge$b_basis$X; y <- dat$Y1[tr]
    C <- crossprod(B, P); by <- crossprod(B, y)
    theta <- solve(crossprod(C, solve(crossprod(B), C)),
      crossprod(C, solve(crossprod(B), by)))
    close_linear(drop(P %*% theta), bridge$fit$fitted)
    stopifnot(bridge$p_basis$info$degree == 1L,
      ncol(bridge$p_basis$X) == 2L)
  }
}

# A finite sieve approximation does not relax the full-L2 identification check.
set.seed(17633)
finite <- data.frame(Z = rbinom(n, 1, .5), A = factor(sample(letters[1:3], n, TRUE)))
v <- .6 * finite$Z + as.numeric(finite$A) + rnorm(n)
finite$Y1 <- v + rnorm(n); finite$Y2 <- 2 + 1.5 * v + rnorm(n)
fargs <- list(outcomes = c("Y1", "Y2"), treatment = "Z", assignment_prob = .5,
  instruments = list(Y2 = c("Z", "A")), data = finite, n_folds = 3L,
  bridge_basis = list(type = "poly", degree = 1L), seed = 32L,
  cross_validate = FALSE, control = nsi_control(failure_action = "error"))
error_linear(do.call(estlatent_nsi, fargs), "Full L2")
fargs$covariates <- "A"
error_linear(do.call(estlatent_nsi, fargs), "Full L2")
fargs$cluster <- rep(seq_len(300L), each = 3L)
error_linear(do.call(estlatent_nsi, fargs), "Full L2")
for(fun in list(measurement_bridge_ate, measurement_bridge_covariate_ate)) {
  error_linear(do.call(fun, c(args, list(first_stage = "linear"))), "unused argument")
  stopifnot(!"first_stage" %in% names(formals(fun)))
}
stopifnot(is.matrix(summary(fit)$coefficients), is.matrix(confint(fit)), nobs(fit) == n)
stopifnot(any(grepl("Nonparametric Scaled Index", capture.output(print(fit)), fixed = TRUE)))
cat("Nonparametric degree-one sieve: raw IV equations, full-L2 restrictions and simplified API passed.\n")
