# Exact population and matrix-algebra tests of the installed package.
.solver_close <- function(x, y, tol = 1e-9) {
  if (!isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol, check.attributes = FALSE))) {
    stop("Numerical comparison failed: ", paste(capture.output(all.equal(x, y)), collapse = "; "))
  }
}
.solver_error <- function(expr, pattern) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err)))
}

# Full right-null directions, including those lost by a thin SVD.
M <- matrix(c(1, 0, 2, 0, 0, 1, 0, 3, 2, 1), 2L, 5L)
N <- .mb_null_space(M)
stopifnot(N$rank == 2L, identical(dim(N$basis), c(5L, 3L)))
.solver_close(M %*% N$basis, matrix(0, 2L, 3L))
.solver_close(crossprod(N$basis), diag(3L))
stopifnot(ncol(.mb_null_space(diag(3L))$basis) == 0L)
.solver_close(.mb_null_space(matrix(0, 2L, 3L))$basis, diag(3L))
.solver_close(.mb_null_space(matrix(numeric(), 0L, 3L))$basis, diag(3L))
stopifnot(identical(dim(.mb_null_space(matrix(numeric(), 3L, 0L))$basis), c(0L, 0L)))

# The exact 16-cell population fixture in estimation/verify_example.py.
cells <- expand.grid(S = c(-1, 1), Y1 = c(-1, 1), Y2 = c(-1, 1), Y3 = c(-1, 1))
w <- with(cells, (1 + S * (Y1 + Y2 + Y3) / 4 +
                    (Y1 * Y2 + Y1 * Y3 + Y2 * Y3) / 4 + S * Y1 * Y2 * Y3 / 16) / 16)
stopifnot(all(w > 0), sum(w) == 1)
.solver_close(sum(w[cells$S == 1] * cells$Y1[cells$S == 1]) / sum(w[cells$S == 1]) -
                sum(w[cells$S == -1] * cells$Y1[cells$S == -1]) / sum(w[cells$S == -1]), 1 / 2)
indicators <- function(x) cbind(minus = as.numeric(x == -1), plus = as.numeric(x == 1))
cell_basis <- function(s, y) {
  support <- expand.grid(s = c(-1, 1), y = c(-1, 1))
  vapply(seq_len(nrow(support)), function(k) as.numeric(s == support$s[k] & y == support$y[k]), numeric(length(s)))
}
P2 <- indicators(cells$Y2)
P3 <- indicators(cells$Y3)
B2 <- cell_basis(cells$S, cells$Y3)
B3 <- cell_basis(cells$S, cells$Y2)
b2 <- .mb_bridge_fit(cells$Y1, P2, B2, weights = w)
b3 <- .mb_bridge_fit(cells$Y1, P3, B3, weights = w)
.solver_close(b2$theta, c(-1, 1))
.solver_close(b3$theta, c(-1, 1))
.solver_close(b2$fitted, cells$Y2)
.solver_close(b3$fitted, cells$Y3)
stopifnot(b2$diagnostics$moment_rank == 2L)

# Independent conditional-cell weighted least-squares implementation.
cell_probability <- colSums(B2 * w)
Tmat <- crossprod(B2, P2 * w) / cell_probability
gcell <- as.numeric(crossprod(B2, cells$Y1 * w)) / cell_probability
theta_cell <- solve(crossprod(Tmat, Tmat * cell_probability),
                    crossprod(Tmat, gcell * cell_probability))
.solver_close(b2$theta, theta_cell)
psi <- with(cells, 2 * S * Y1 - 1 / 2)
Bs <- list(Y2 = B2, Y3 = B3)
rs <- list(Y2 = b2$residual, Y3 = b3$residual)
Ms <- list(Y2 = b2$M, Y3 = b3$M)
joint <- .mb_joint_fit(rs, Bs, Ms, psi, weights = w)
.solver_close(joint$weight_values[, "Y2"], with(cells, (Y3 - S) / 3))
.solver_close(joint$weight_values[, "Y3"], with(cells, (Y2 - S) / 3))
.solver_close(joint$diagnostics$benchmark_second_moment, 15 / 4)
.solver_close(joint$diagnostics$completed_second_moment, 3)
.solver_close(sum(w * (psi + joint$correction)), 0)
stopifnot(joint$diagnostics$null_dimension == 4L)
stopifnot(max(joint$diagnostics$constraint_residual_max) < 1e-14)
stopifnot(joint$diagnostics$relative_normal_residual < 1e-14)
single <- .mb_joint_fit(rs[1L], Bs[1L], Ms[1L], psi, weights = w)
.solver_close(single$diagnostics$completed_second_moment, 51 / 16)
stopifnot(joint$diagnostics$completed_second_moment < single$diagnostics$completed_second_moment)

# An independent, analytically supplied feasible basis checks the full joint
# Gram matrix, including its cross-bridge covariance blocks.
H <- with(cells, cbind((Y1 - Y2) * (Y3 - S), (Y1 - Y3) * (Y2 - S),
                      (Y1 - Y2) * (S * Y3 - 1 / 4), (Y1 - Y3) * (S * Y2 - 1 / 4)))
oracle_z <- -solve(crossprod(H, H * w), crossprod(H, psi * w))
.solver_close(oracle_z, c(1 / 3, 1 / 3, 0, 0))
.solver_close(joint$correction, H %*% oracle_z)

# Invertible instrument and bridge recodings leave fitted functions unchanged,
# including the invariant function-norm penalty at positive regularization.
R2 <- matrix(c(1, .2, 0, 0, 0, 2, .1, 0, .3, 0, 1, .1, 0, .1, 0, 1.5), 4L)
R3 <- matrix(c(1, 0, .2, 0, .1, 1.2, 0, 0, 0, .1, 1.8, .2, 0, 0, .1, 1), 4L)
U <- matrix(c(1, .3, -.2, 1.5), 2L)
bc2 <- .mb_bridge_fit(cells$Y1, P2 %*% U, B2 %*% R2, penalty = .013, weights = w)
bo2 <- .mb_bridge_fit(cells$Y1, P2, B2, penalty = .013, weights = w)
.solver_close(bc2$fitted, bo2$fitted)
for (lam in c(0, .1)) {
  original <- .mb_joint_fit(rs, Bs, Ms, psi, lambda = lam, weights = w)
  recoded <- .mb_joint_fit(rs, list(Y2 = B2 %*% R2, Y3 = B3 %*% R3),
                          list(Y2 = b2$M %*% R2, Y3 = b3$M %*% R3),
                          psi, lambda = lam, weights = w)
  reordered <- .mb_joint_fit(rs[2:1], Bs[2:1], Ms[2:1], psi, lambda = lam, weights = w)
  .solver_close(original$correction, recoded$correction)
  .solver_close(original$weight_values, recoded$weight_values)
  .solver_close(original$diagnostics$penalized_objective, recoded$diagnostics$penalized_objective)
  .solver_close(original$correction, reordered$correction)
}

# Explicit critic regularization matches the independent moment formula.
rho <- .03
eta <- .02
regularized <- .mb_bridge_fit(cells$Y1, P2, B2, penalty = rho, critic_penalty = eta, weights = w)
C <- crossprod(B2, P2 * w)
g <- crossprod(B2, cells$Y1 * w)
Q <- solve(crossprod(B2, B2 * w) + diag(eta, ncol(B2)))
explicit <- solve(crossprod(C, Q %*% C) + rho * crossprod(P2, P2 * w), crossprod(C, Q %*% g))
.solver_close(regularized$theta, explicit)
stopifnot(regularized$diagnostics$critic_penalty == eta)

# Empty feasible spaces and benchmark-only inputs are well-defined.
empty <- .mb_joint_fit(list(), list(), list(), psi, weights = w)
.solver_close(empty$correction, rep(0, nrow(cells)))
stopifnot(identical(dim(empty$weight_values), c(16L, 0L)))
none <- .mb_joint_fit(list(Y2 = b2$residual), list(Y2 = P2), list(Y2 = diag(2L)), psi, weights = w)
.solver_close(none$correction, rep(0, nrow(cells)))
stopifnot(none$diagnostics$null_dimension == 0L)

# Failures are explicit; neither a bridge ridge nor a silent pseudoinverse
# turns deficient moments or unstable residual directions into identified fits.
.solver_error(.mb_bridge_fit(cells$Y1, cbind(P2, P2[, 1]), B2, penalty = 1, weights = w), "rank deficient")
.solver_error(.mb_bridge_fit(cells$Y1, P2, cbind(B2, B2[, 1]), weights = w), "rank deficient")
.solver_error(.mb_bridge_fit(cells$Y1, P2, matrix(1, 16L, 1L), penalty = 1, weights = w), "rank deficient")
.solver_error(.mb_bridge_fit(cells$Y1, P2, B2, weights = rep(-1, 16L)), "weights")
.solver_error(.mb_bridge_fit(cells$Y1, P2, B2, max_condition = 1.01, weights = w), "ill-conditioned")
.solver_error(.mb_joint_fit(list(Y2 = rep(0, 16L)), Bs[1L], Ms[1L], psi, weights = w), "singular")
zero_residual <- .mb_joint_fit(list(Y2 = rep(0, 16L)), Bs[1L], Ms[1L], psi, lambda = .1, weights = w)
.solver_close(zero_residual$correction, rep(0, 16L))
cat("Solver checks passed: exact oracle, constraints, joint covariance, recoding invariance, and explicit failures.\n")
