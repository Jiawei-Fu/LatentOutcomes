# Exact integration of the five-category design in Section 7.1 / Appendix D.1.
# Integrate the latent variable explicitly; fitting sees only observed cells.
.paper_cells <- expand.grid(Z = 0:1, X = 0:1, K = 0:4, Y2 = 0:4, Y3 = 0:4)
.paper_eta <- seq(.1, .9, by = .2)
.paper_theta <- .06
.paper_B <- .875 * diag(5L) + .025
.paper_cells$probability <- vapply(seq_len(nrow(.paper_cells)), function(i) {
  r <- .paper_cells[i, ]
  latent <- .2 + (.045 * (2 * r$X - 1) +
    .paper_theta / 2 * (r$Z - .5)) * (-2:2)
  .25 * sum(latent * stats::dbinom(r$K, 4L, .paper_eta) *
    .paper_B[, r$Y2 + 1L] * .paper_B[, r$Y3 + 1L])
}, numeric(1L))
.paper_cells$Y1 <- .paper_cells$K / 4
stopifnot(all(.paper_cells$probability > 0))
.solver_close(sum(.paper_cells$probability), 1)
.paper_indicators <- function(x, support) {
  vapply(support, function(value) as.numeric(x == value), numeric(length(x)))
}
.paper_instruments <- function(other) {
  cells <- expand.grid(Z = 0:1, X = 0:1, proxy = 0:4)
  vapply(seq_len(nrow(cells)), function(k) with(.paper_cells,
    as.numeric(Z == cells$Z[k] & X == cells$X[k] & other == cells$proxy[k])),
    numeric(nrow(.paper_cells)))
}
.paper_bridges <- lapply(c("Y2", "Y3"), function(j) {
  other <- setdiff(c("Y2", "Y3"), j)
  .mb_bridge_fit(.paper_cells$Y1,
    .paper_indicators(.paper_cells[[j]], 0:4),
    .paper_instruments(.paper_cells[[other]]), weights = .paper_cells$probability)
})
names(.paper_bridges) <- c("Y2", "Y3")
.paper_phi <- c(3, 19, 35, 51, 67) / 70
for (.paper_j in names(.paper_bridges)) {
  .solver_close(.paper_bridges[[.paper_j]]$theta, .paper_phi)
  .solver_close(.paper_bridges[[.paper_j]]$diagnostics$residual_moments, rep(0, 20L))
}
.paper_mu0 <- .5 + .09 * (2 * .paper_cells$X - 1) - .paper_theta / 2
.paper_mu1 <- .paper_mu0 + .paper_theta
.paper_psi <- with(.paper_cells, (4 * Z - 2) *
  (Y1 - ifelse(Z == 1L, .paper_mu1, .paper_mu0)))
.paper_joint <- .mb_joint_fit(
  residuals = lapply(.paper_bridges, `[[`, "residual"),
  instrument_matrices = list(Y2 = .paper_instruments(.paper_cells$Y3),
    Y3 = .paper_instruments(.paper_cells$Y2)),
  constraints = lapply(.paper_bridges, `[[`, "M"),
  psi_b = .paper_psi, weights = .paper_cells$probability)
.solver_close(sum(.paper_cells$probability *
  (.paper_theta + .paper_psi + .paper_joint$correction)), .paper_theta)
stopifnot(.paper_joint$diagnostics$completed_second_moment <
  .paper_joint$diagnostics$benchmark_second_moment,
  max(.paper_joint$diagnostics$constraint_residual_max) < 1e-10)
message("Paper design: five-category bridge values, target, balance, and efficiency gain passed.")
