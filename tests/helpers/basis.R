# Training-only basis construction and frozen prediction maps.
.mb_test_expect_error <- function(expression, pattern) {
  error <- tryCatch({force(expression); NULL}, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}

# Every observed category direction is retained. Unused factor levels do not
# import support information from observations outside the training fold.
x <- factor(c("high", "low", "middle", "low"), levels = c("low", "middle", "high", "held_out"))
fit <- .mb_basis_fit(x, "categorical")
stopifnot(ncol(fit$X) == 3L, qr(fit$X)$rank == 3L,
          identical(drop(fit$X %*% c(10, -2, 7)), c(10, -2, 7, -2)),
          identical(fit$X, .mb_basis_predict(fit$info, x)))
.mb_test_expect_error(.mb_basis_predict(fit, "held_out"), "not represented")
.mb_test_expect_error(.mb_basis_fit(x, "categorical", list(type = "poly", degree = 1)), "complete category")
.mb_test_expect_error(.mb_basis_fit(x, "categorical", levels = levels(x)), "absent")

# Basis state is frozen; one-at-a-time predictions exactly replay the mapping.
x <- seq(-3, 3, length.out = 80L)
specifications <- list(NULL, list(type = "ns", df = 4L),
                       list(type = "poly", degree = 3L),
                       list(type = "bounded_ns", df = function(n) if (n > 50) 4L else 3L))
for (spec in specifications) {
  fit <- .mb_basis_fit(x, "continuous", spec)
  stopifnot(isTRUE(all.equal(fit$X, .mb_basis_predict(fit, x), tolerance = 0)),
            nrow(.mb_basis_predict(fit, numeric())) == 0L)
  for (i in c(1L, 20L, 50L, 80L)) {
    stopifnot(isTRUE(all.equal(unname(fit$X[i, , drop = FALSE]),
                              unname(.mb_basis_predict(fit, x[i])), tolerance = 1e-14)))
  }
}
fit <- .mb_basis_fit(x, "continuous")
extremes <- .mb_basis_predict(fit, c(-1e300, 1e300))
stopifnot(all(is.finite(extremes)), max(abs(extremes)) < 100,
          identical(fit$info$Boundary.knots, c(0, 1)),
          identical(fit$info$df, 5L))

# Low-support and skewed numeric measurements retain a full-rank continuous
# spline basis. Held-out values cannot change its fitted knots or dimension.
supports <- list(rep(c(0, 1), c(198L, 2L)), rep(1:3, c(190L, 8L, 2L)),
                 c(rep(0, 490L), 1:9))
for (support in supports) {
  for (family in c("ns", "bounded_ns")) {
    support_fit <- .mb_basis_fit(support, "continuous", list(type = family, df = 4L))
    dimension <- min(4L, length(unique(support)))
    stopifnot(support_fit$info$type == "continuous", support_fit$info$basis == family,
      support_fit$info$requested_df == 4L, support_fit$info$df == dimension,
      ncol(support_fit$X) == dimension, qr(support_fit$X)$rank == dimension,
      identical(support_fit$X, .mb_basis_predict(support_fit, support)))
    frozen <- serialize(support_fit, NULL)
    probe <- c(.25, 1.5)
    predicted <- .mb_basis_predict(support_fit, probe)
    together <- .mb_basis_predict(support_fit, c(probe, -100, 100))
    stopifnot(identical(predicted, together[seq_along(probe), , drop = FALSE]),
      identical(frozen, serialize(support_fit, NULL)))
  }
}

# Tensor features preserve treatment interactions and simultaneous dependence
# on multiple continuous variables, including the cross product.
W <- expand.grid(Z = 0:1, x = c(-2, 0, 2), w = c(-1, 1))
instrument <- .mb_instrument_fit(W, c(Z = "categorical", x = "continuous", w = "continuous"),
                                 list(type = "poly", degree = 1L))
target <- with(W, Z * (1 + x + w + x * w))
stopifnot(ncol(instrument$X) == 8L, instrument$diagnostics$rank == 8L,
          max(abs(qr.resid(qr(instrument$X), target))) < 1e-12,
          identical(instrument$X, .mb_instrument_predict(instrument, W[, c("w", "Z", "x")])))
stopifnot(nrow(.mb_instrument_predict(instrument, W[FALSE, , drop = FALSE])) == 0L)

# Joint categorical cells, not additive indicators; labels containing delimiters
# do not collide because saved numeric category indices encode joint cells.
W <- data.frame(Z = c(0, 1, 0, 1), label = c("a:b", "a:b", "a", "a"))
instrument <- .mb_instrument_fit(W, c(Z = "categorical", label = "categorical"))
stopifnot(ncol(instrument$X) == 4L, identical(rowSums(instrument$X), rep(1, 4)))
partial <- .mb_instrument_fit(W[-4L, ], c(Z = "categorical", label = "categorical"))
.mb_test_expect_error(.mb_instrument_predict(partial, W[4L, , drop = FALSE]), "joint instrument cells")
.mb_test_expect_error(.mb_instrument_fit(W[-4L, ], c(Z = "categorical", label = "categorical"),
                                       support = W), "absent")
complete <- .mb_instrument_fit(W, c(Z = "categorical", label = "categorical"), support = W[4:1, ])
stopifnot(identical(unname(colSums(complete$X)), rep(1, 4)))

# Basis complexity is resolved on training data and rejected before constructing
# a tensor whose dimension exceeds the explicit limit.
W <- data.frame(Z = rep(0:1, 40), x = x)
.mb_test_expect_error(.mb_instrument_fit(W, c(Z = "categorical", x = "continuous"),
                                       control = list(max_basis = 8L)), "tensor basis")
instrument <- .mb_instrument_fit(W, c(Z = "categorical", x = "continuous"),
                                 list(df = 4L, by_variable = list(x = list(df = 3L))))
stopifnot(ncol(instrument$X) == 6L,
          instrument$info$continuous_basis$x$dimension == 3L,
          isTRUE(instrument$diagnostics$bounded))
instrument <- .mb_instrument_fit(W, c(Z = "categorical", x = "continuous"),
                                 list(df = 5L, by_variable = list(x = list(type = "poly", degree = 1L))))
stopifnot(ncol(instrument$X) == 4L,
          instrument$info$continuous_basis$x$degree == 1L)
instrument <- .mb_instrument_fit(W, c(Z = "categorical", x = "continuous"),
                                 list(type = "poly", degree = 1L,
                                      by_variable = list(x = list(type = "bounded_ns", df = 3L))))
stopifnot(ncol(instrument$X) == 6L,
          identical(instrument$info$continuous_basis$x$basis, "bounded_ns"))
cat("Basis checks passed.\n")
