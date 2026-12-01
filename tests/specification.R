# Independent algebra and interface checks for the finite-basis bridge J test.
# The reference calculations below use only elementary matrix operations, not
# the package's bridge solver, null-space solver, covariance, or test helpers.
library(LatentOutcomes)
close <- function(actual, expected, tolerance = 1e-8) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance,
                            check.attributes = FALSE)))
}
expect_error <- function(expr, pattern) {
  value <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(value, "error"), grepl(pattern, conditionMessage(value)))
}
indicators <- function(x) outer(as.character(x), unique(as.character(x)), `==`) * 1
cells <- function(d) indicators(do.call(paste, c(lapply(d, as.character), sep = "|")))
reference_gmm <- function(y, P, B, cluster = NULL) {
  n <- length(y)
  ps <- vapply(P, ncol, integer(1)); qs <- vapply(B, ncol, integer(1))
  p <- sum(ps); q <- sum(qs)
  pi <- split(seq_len(p), rep(seq_along(ps), ps))
  qi <- split(seq_len(q), rep(seq_along(qs), qs))
  C <- matrix(0, q, p); target <- numeric(q); theta0 <- numeric(p)
  for (j in seq_along(P)) {
    A <- crossprod(B[[j]], P[[j]]) / n
    h <- drop(crossprod(B[[j]], y)) / n
    W <- solve(crossprod(B[[j]]) / n)
    C[qi[[j]], pi[[j]]] <- A
    target[qi[[j]]] <- h
    theta0[pi[[j]]] <- solve(t(A) %*% W %*% A, t(A) %*% W %*% h)
  }
  moments <- function(theta) do.call(cbind, lapply(seq_along(P), function(j)
    B[[j]] * drop(y - P[[j]] %*% theta[pi[[j]]])))
  G0 <- moments(theta0)
  E0 <- G0 - matrix(colMeans(G0), n, q, byrow = TRUE)
  if (is.null(cluster)) independent <- E0 else {
    groups <- split(seq_len(n), as.character(cluster))
    independent <- t(vapply(groups, function(i) colSums(E0[i, , drop = FALSE]), numeric(q)))
  }
  Omega <- crossprod(independent) / n
  weight <- solve(Omega)
  theta <- drop(solve(t(C) %*% weight %*% C, t(C) %*% weight %*% target))
  mean_moment <- colMeans(moments(theta))
  statistic <- n * drop(t(mean_moment) %*% weight %*% mean_moment)
  list(statistic = statistic, df = q - p,
       p_value = pchisq(statistic, q - p, lower.tail = FALSE),
       initial = theta0, theta = theta, covariance = Omega, mean = mean_moment)
}
test_arguments <- function(dat) list(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z", data = dat,
  instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"))

# Finite-cell null with exact population frequencies: the identity bridges
# satisfy every conditional restriction, so the population J objective is zero.
pop <- expand.grid(S = c(-1, 1), Y1 = c(-1, 1), Y2 = c(-1, 1), Y3 = c(-1, 1))
pop$probability <- with(pop, (1 + S * (Y1 + Y2 + Y3) / 4 +
  (Y1 * Y2 + Y1 * Y3 + Y2 * Y3) / 4 + S * Y1 * Y2 * Y3 / 16) / 16)
pop$Z <- as.integer((pop$S + 1) / 2)
counts <- as.integer(round(4096 * pop$probability))
stopifnot(sum(counts) == 4096L, all(counts > 0))
exact <- pop[rep(seq_len(nrow(pop)), counts), c("Y1", "Y2", "Y3", "Z")]
null <- do.call(nsi_spec_test, test_arguments(exact))
stopifnot(null$joint$status == "ok", null$joint$df == 4L,
          null$joint$statistic < 1e-20, null$joint$p_value > .999999)
bad <- exact; bad$Y1 <- bad$Y1 + .5 * bad$Z
bad_test <- do.call(nsi_spec_test, test_arguments(bad))
stopifnot(bad_test$joint$status == "ok", bad_test$joint$p_value < 1e-6)

# Independently reconstructed joint and separate two-step GMM calculations.
dat <- simulate_nsi(800, effect = .06, seed = 960042)
args <- test_arguments(dat)
fit <- do.call(nsi_spec_test, args)
P <- lapply(dat[c("Y2", "Y3")], indicators)
B <- list(cells(dat[c("Z", "Y3")]), cells(dat[c("Z", "Y2")]))
expected <- reference_gmm(dat$Y1, P, B)
close(fit$joint$statistic, expected$statistic)
close(fit$joint$p_value, expected$p_value)
close(fit$details$joint$initial_coefficients, expected$initial)
close(fit$details$joint$coefficients, expected$theta)
close(fit$details$joint$covariance, expected$covariance)
close(fit$details$joint$moment_mean, expected$mean)
for (j in 1:2) {
  one <- reference_gmm(dat$Y1, P[j], B[j])
  close(fit$by_bridge$statistic[j], one$statistic)
  close(fit$by_bridge$p_value[j], one$p_value)
}
close(fit$by_bridge$p_value, pchisq(fit$by_bridge$statistic,
  fit$by_bridge$df, lower.tail = FALSE))
stopifnot(!"p_adjusted" %in% names(fit$by_bridge))

# Singleton clusters reduce exactly to IID. Unequal clusters agree with an
# independently constructed covariance of sums of centered moment vectors.
single <- do.call(nsi_spec_test, c(args, list(cluster = seq_len(nrow(dat)))))
close(single$joint$statistic, fit$joint$statistic)
close(single$details$joint$covariance, fit$details$joint$covariance)
cluster <- rep(seq_len(250), length.out = nrow(dat))
clustered <- do.call(nsi_spec_test, c(args, list(cluster = cluster)))
expected_cluster <- reference_gmm(dat$Y1, P, B, cluster)
close(clustered$joint$statistic, expected_cluster$statistic)
close(clustered$details$joint$covariance, expected_cluster$covariance)
stopifnot(clustered$n_clusters == 250L, clustered$covariance == "Cluster CR0")

# Coefficient dimension is removed from the reference df. Just identification
# and structurally singular joint covariance must not become p=1 or hidden ridge.
just <- nsi_spec_test(c("Y1", "Y2"), "Z", list(Y2 = "Z"), data = exact,
  measurement_types = c(Y2 = "categorical"))
stopifnot(just$joint$status == "not_testable", just$joint$df == 0L,
          is.na(just$joint$statistic), is.na(just$joint$p_value))
duplicate <- exact; duplicate$Y3 <- duplicate$Y2
singular <- do.call(nsi_spec_test, test_arguments(duplicate))
stopifnot(singular$joint$status == "not_testable", is.na(singular$joint$p_value),
          all(singular$by_bridge$status == "ok"))
zero <- dat; zero$Y1 <- 0
degenerate <- do.call(nsi_spec_test, test_arguments(zero))
stopifnot(degenerate$joint$status == "not_testable", is.na(degenerate$joint$p_value))
few <- do.call(nsi_spec_test, c(args, list(cluster = rep(1:10, length.out = nrow(dat)))))
stopifnot(few$joint$status == "not_testable", grepl("Too few", few$joint$reason))

# Row order, category labels and benchmark units cannot change a J statistic.
reverse <- dat[nrow(dat):1, ]; scaled <- dat
scaled$Y1 <- 3 * scaled$Y1 + 7
scaled$Y2 <- factor(paste0("item2_", scaled$Y2), levels = paste0("item2_", 4:0))
scaled$Y3 <- factor(paste0("item3_", scaled$Y3), levels = paste0("item3_", 0:4))
close(do.call(nsi_spec_test, test_arguments(reverse))$joint$statistic, fit$joint$statistic)
close(do.call(nsi_spec_test, test_arguments(scaled))$joint$statistic, fit$joint$statistic)

# Covariate-dependent categorical calibration: independent tensor-cell design.
dependent_args <- args
dependent_args$covariates <- "X"
dependent_args$covariate_types <- c(X = "categorical")
dependent_args$calibration <- "covariate_dependent"
dependent_args$instruments <- list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2"))
dependent <- do.call(nsi_spec_test, dependent_args)
dp <- list(cells(dat[c("Y2", "X")]), cells(dat[c("Y3", "X")]))
db <- list(cells(dat[c("Z", "X", "Y3")]), cells(dat[c("Z", "X", "Y2")]))
dep_ref <- reference_gmm(dat$Y1, dp, db)
close(dependent$joint$statistic, dep_ref$statistic)
stopifnot(dependent$joint$df == 20L)

# Continuous bases are finite polynomial spans. Missing-type/partial instrument
# specifications must inherit the documented polynomial default, never splines.
set.seed(960043)
n <- 800L; X <- rnorm(n); Z <- rbinom(n, 1, .5)
latent <- .4 * Z + .3 * X + rnorm(n)
continuous <- data.frame(Z = Z, X = X, Y1 = latent + rnorm(n),
  Y2 = latent + rnorm(n), Y3 = latent + rnorm(n))
cont <- test_arguments(continuous)
cont$measurement_types <- c(Y2 = "continuous", Y3 = "continuous")
cont$bridge_basis <- list(type = "poly", degree = 1L)
cont$instrument_basis <- list(type = "poly", degree = 2L)
poly <- do.call(nsi_spec_test, cont)
pp <- list(cbind(1, continuous$Y2), cbind(1, continuous$Y3))
poly_b <- function(v) cbind((Z == 0) * cbind(1, v, v^2), (Z == 1) * cbind(1, v, v^2))
pb <- list(poly_b(continuous$Y3), poly_b(continuous$Y2))
poly_ref <- reference_gmm(continuous$Y1, pp, pb)
close(poly$joint$statistic, poly_ref$statistic)
omitted <- cont; omitted$instrument_basis <- list(df = 3L)
omitted_fit <- do.call(nsi_spec_test, omitted)
close(omitted_fit$joint$statistic, poly$joint$statistic)
stopifnot(all(vapply(omitted_fit$basis_metadata, function(z)
  all(vapply(z$instrument$continuous_basis, function(b) b$basis == "poly", logical(1))), logical(1))))
partial <- cont
partial$instrument_basis <- list(by_bridge = list(Y2 = list(df = 3L)))
explicit <- cont
explicit$instrument_basis <- list(type = "poly", degree = 1L,
  by_bridge = list(Y2 = list(type = "poly", degree = 2L)))
close(do.call(nsi_spec_test, partial)$joint$statistic,
      do.call(nsi_spec_test, explicit)$joint$statistic)
partial$instrument_basis <- list(by_variable = list(Y3 = list(df = 3L)))
close(do.call(nsi_spec_test, partial)$joint$statistic,
      do.call(nsi_spec_test, explicit)$joint$statistic)
per_bridge <- cont
per_bridge$bridge_basis <- list(Y2 = list(type = "poly", degree = 1L),
                              Y3 = list(type = "poly", degree = 1L))
close(do.call(nsi_spec_test, per_bridge)$joint$statistic, poly$joint$statistic)
cont_scaled <- continuous
cont_scaled$Y2 <- 4 * cont_scaled$Y2 - 5
cont_scaled$Y3 <- -.25 * cont_scaled$Y3 + 2
scaled_args <- cont; scaled_args$data <- cont_scaled
close(do.call(nsi_spec_test, scaled_args)$joint$statistic, poly$joint$statistic)

# Partial calibration basis also inherits the fixed polynomial dictionary.
dep_cont <- cont
dep_cont$calibration <- "covariate_dependent"; dep_cont$covariates <- "X"
dep_cont$instruments <- list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2"))
dep_cont$calibration_basis <- list(df = 2L)
dep_omitted <- do.call(nsi_spec_test, dep_cont)
dep_cont$calibration_basis <- list(type = "poly", degree = 1L)
dep_explicit <- do.call(nsi_spec_test, dep_cont)
close(dep_omitted$joint$statistic, dep_explicit$joint$statistic)
stopifnot(dep_omitted$joint$status == "ok")

# Finite instruments can identify a specified polynomial bridge even though they
# cannot identify an unrestricted continuous bridge in the ordinary NSI method.
finite <- continuous
finite$H <- factor(rep(0:1, length.out = n))
finite$Y1 <- finite$Y1 + as.numeric(finite$H)
finite$Y2 <- finite$Y2 + as.numeric(finite$H)
finite_args <- list(outcomes = c("Y1", "Y2"), treatment = "Z",
  instruments = list(Y2 = c("Z", "H")), data = finite,
  bridge_basis = list(type = "poly", degree = 1L))
finite_test <- do.call(nsi_spec_test, finite_args)
stopifnot(finite_test$joint$status == "ok", finite_test$joint$df == 2L)
expect_error(do.call(estlatent_nsi, c(finite_args, list(assignment_prob = .5))), "Full L2")

# Invalid/adaptive specifications are explicit errors rather than approximate
# chi-square p-values or failed-fit fallbacks.
bad_args <- cont; bad_args$bridge_basis <- list(type = "ns", df = 3L)
expect_error(do.call(nsi_spec_test, bad_args), "polynomial and categorical")
bad_args <- cont; bad_args$instrument_basis <- list(type = "bounded_ns", df = 4L)
expect_error(do.call(nsi_spec_test, bad_args), "polynomial and categorical")
bad_args <- cont; bad_args$bridge_basis <- list(type = "poly", degree = function(n) 1L)
expect_error(do.call(nsi_spec_test, bad_args), "fixed basis dimensions")
bad_args <- cont; bad_args$instrument_basis <- list(by_variable = list(Y3 = list(df = function(n) 3L)))
expect_error(do.call(nsi_spec_test, bad_args), "fixed basis dimensions")
bad_args <- cont; bad_args$bridge_basis <- NULL
expect_error(do.call(nsi_spec_test, bad_args), "explicitly prespecified")
expect_error(nsi_spec_test("Y1", "Z", list(), data = dat), "At least one")
missing <- dat; missing$Y2[1L] <- NA
expect_error(do.call(nsi_spec_test, test_arguments(missing)), "missing|finite")

# S3 printing and summary objects retain the formal test results after saving.
stopifnot(inherits(summary(fit), "summary.nsi_spec_test"))
printed <- capture.output(summary(fit))
stopifnot(any(grepl("Joint overidentification", printed)),
  any(grepl("unadjusted p-values", printed)),
  !any(grepl("p_adjusted", printed)))
# Saved objects and saved summaries from older releases still print only their
# original raw p-values, preserving the object and all underlying test results.
old <- fit; old$p_adjust <- "holm"
old$by_bridge$p_adjusted <- rep(1, nrow(old$by_bridge))
old_bytes <- serialize(old, NULL)
old_summary <- summary(old)
stopifnot(identical(old_summary$by_bridge, fit$by_bridge),
  identical(serialize(old, NULL), old_bytes))
old_summary$p_adjust <- "holm"
old_summary$by_bridge$p_adjusted <- rep(1, nrow(old_summary$by_bridge))
old_print <- capture.output(print(old_summary))
stopifnot(!any(grepl("holm|p_adjusted", old_print)),
  any(grepl("unadjusted p-values", old_print)))
file <- tempfile(fileext = ".rds"); saveRDS(fit, file)
restored <- readRDS(file); unlink(file)
close(summary(restored)$joint, summary(fit)$joint)
cat("Specification tests passed: independent GMM, covariance, null/misspecification, invariance, basis scope, and S3.\n")

# An invalid instrument dictionary must never be converted into the default J test.
for (bad_dictionary in list(list(unknown_measurement = list(degree = 2L)),
    list(by_bridge = list(unknown_measurement = list(type = "poly", degree = 2L))),
    list(degre = 1L))) {
  expect_error(do.call(nsi_spec_test, c(args, list(instrument_basis = bad_dictionary))),
    "Unknown auxiliary|by_bridge")
}

# Logical auxiliaries use categorical bridges when explicitly declared.
logical_data <- dat
logical_data$Y2 <- dat$Y2 >= 2L
logical_data$Y3 <- dat$Y3 >= 2L
logical_data$X <- as.logical(dat$X)
logical_args <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  covariates = "X", instruments = list(Y2 = c("Z", "Y3", "X"), Y3 = c("Z", "Y2", "X")),
  measurement_types = "categorical",
  data = logical_data)
factor_args <- logical_args
factor_args$data[c("Y2", "Y3", "X")] <- lapply(logical_data[c("Y2", "Y3", "X")], factor)
logical_j <- do.call(nsi_spec_test, logical_args)
factor_j <- do.call(nsi_spec_test, factor_args)
stopifnot(logical_j$joint$status == "ok")
close(logical_j$joint$statistic, factor_j$joint$statistic)
