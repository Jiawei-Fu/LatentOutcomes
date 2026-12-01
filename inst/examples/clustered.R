library(LatentOutcomes)
set.seed(303)
G <- 120
id <- rep(seq_len(G), each = 4)
x <- rnorm(G)
z <- rbinom(G, 1, plogis(.2 * x))
u <- rnorm(G, sd = .4)
eta <- .5 * z[id] + .3 * x[id] + u[id] + rnorm(length(id), sd = .5)
dat <- data.frame(cluster = id, Z = z[id], X = x[id],
  Y1 = eta + rnorm(length(id)), Y2 = eta + rnorm(length(id)),
  Y3 = eta + rnorm(length(id)))
fit <- estlatent_nsi(c("Y1", "Y2", "Y3"), "Z", "estimate",
  instruments = list(Y2 = c("Z", "X", "Y3"), Y3 = c("Z", "X", "Y2")),
  data = dat, covariates = "X", cluster = "cluster",
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L),
  cross_validate = FALSE,
  control = nsi_control(bridge_penalty = 0, correction_penalty = .05,
                        failure_action = "error"), seed = 123)
summary(fit)
confint(fit)
stopifnot(fit$n_clusters == G)
