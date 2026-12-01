# Small, reproducible designs with known bridge functions and targets.
# These generators use the caller's RNG; the simulation harness records seeds.

mb_categorical_population <- function() {
  tab <- expand.grid(S = c(-1, 1), Y1 = c(-1, 1),
                     Y2 = c(-1, 1), Y3 = c(-1, 1))
  tab$probability <- with(tab, (1 + S * (Y1 + Y2 + Y3) / 4 +
    (Y1 * Y2 + Y1 * Y3 + Y2 * Y3) / 4 + S * Y1 * Y2 * Y3 / 16) / 16)
  tab$Z <- as.integer((tab$S + 1) / 2)
  tab
}

mb_categorical_data <- function(n) {
  pop <- mb_categorical_population()
  out <- pop[sample.int(nrow(pop), n, replace = TRUE,
                        prob = pop$probability), c("Y1", "Y2", "Y3", "Z")]
  rownames(out) <- NULL
  attr(out, "target") <- 0.5
  out
}

mb_continuous_data <- function(n, delta = 0.5, assignment_prob = 0.5,
                               nonlinear = TRUE) {
  Z <- stats::rbinom(n, 1L, assignment_prob)
  eta <- delta * Z + stats::rnorm(n)
  X1 <- eta + stats::rnorm(n)
  X2 <- eta + stats::rnorm(n)
  X3 <- eta + stats::rnorm(n)
  out <- data.frame(Y1 = X1, Y2 = if (nonlinear) sinh(X2) else X2,
                    Y3 = if (nonlinear) X3 + X3^3 else X3, Z = Z)
  attr(out, "target") <- delta
  out
}

mb_mixed_data <- function(n, delta = 0.4) {
  Z <- stats::rbinom(n, 1L, 0.5)
  eta <- stats::runif(n, -0.5, 0.5) + delta * (Z - 0.5)
  out <- data.frame(Y1 = eta + stats::rnorm(n, sd = 0.4),
    Y2 = factor(ifelse(stats::runif(n) < (1 + eta) / 2, "yes", "no")),
    Y3 = sinh(eta + stats::rnorm(n, sd = 0.4)),
    X4 = eta + stats::rnorm(n, sd = 0.4), Z = Z)
  # phi_2(no)=-1, phi_2(yes)=1, phi_3=asinh. The continuous
  # bridge uses (Z, X4), not the finite-support categorical measurement.
  attr(out, "target") <- delta
  out
}

mb_three_category_data <- function(n) {
  Z <- stats::rbinom(n, 1L, 0.5)
  eta <- vapply(Z, function(z) sample.int(3L, 1L,
    prob = if (z == 1L) c(.2, .3, .5) else c(.5, .3, .2)), integer(1L))
  proxy <- function() vapply(eta, function(e) {
    probs <- rep(.1, 3L)
    probs[e] <- .8
    sample.int(3L, 1L, prob = probs)
  }, integer(1L))
  labels <- c("low / one", "middle:two", "high|three")
  out <- data.frame(Y1 = c(-1, 0, 2)[eta],
                    Y2 = factor(labels[proxy()], levels = rev(labels)),
                    Y3 = factor(labels[proxy()], levels = labels), Z = Z)
  attr(out, "target") <- 0.9
  out
}
