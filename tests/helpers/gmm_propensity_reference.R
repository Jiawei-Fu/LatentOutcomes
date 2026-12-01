# Independent estimated-propensity reference. No LatentOutcomes fitting,
# basis, propensity, score or covariance helper is called here.
gp_indicator <- function(x, levels = sort(unique(as.character(x))))
  outer(as.character(x), levels, `==`) * 1

gp_logistic <- function(x, z, train, categorical = FALSE,
                        multiplier = .01, power = .5) {
  if (is.null(x)) {
    probability <- rep(mean(z[train]), length(z))
    return(list(probability = probability, gradient = 0))
  }
  center <- mean(x[train])
  # Full binary indicators have centered contrast sqrt(2)*(x-E[x]).
  # A continuous degree-one basis uses training mean and sample SD.
  if (categorical) {
    stopifnot(all(x %in% c(0, 1)))
    design <- cbind(1, sqrt(2) * (x - center))
  } else design <- cbind(1, (x - center) / sd(x[train]))
  A <- design[train, , drop = FALSE]; zz <- z[train]
  lambda <- multiplier / length(train)^power
  fn <- function(b) {
    v <- drop(A %*% b)
    mean(pmax(v, 0) + log1p(exp(-abs(v))) - zz * v) + lambda * b[2]^2 / 2
  }
  gr <- function(b) drop(crossprod(A, plogis(A %*% b) - zz)) / length(zz) + c(0, lambda * b[2])
  opt <- optim(c(qlogis(mean(zz)), 0), fn, gr, method = 'BFGS',
    control = list(reltol = 1e-15, maxit = 5000L))
  stopifnot(opt$convergence == 0L, max(abs(gr(opt$par))) < 1e-7)
  list(probability = plogis(drop(design %*% opt$par)),
    coefficients = opt$par, gradient = max(abs(gr(opt$par))))
}

gp_reference <- function(dat, folds, categorical = FALSE,
    x_categorical = FALSE, include_x = TRUE, degree = 1L,
    instrument_degree = 2L, propensity_multiplier = .01,
    propensity_power = .5, cluster = NULL, small_sample = TRUE,
    weight = 'efficient', known_probability = NULL, auxiliaries = c('Y2', 'Y3'),
    calibration = 'common') {
  n <- nrow(dat); labels <- c('Y1', auxiliaries)
  S <- matrix(NA_real_, n, length(labels), dimnames = list(NULL, labels))
  pred <- numeric(n); models <- vector('list', max(folds))
  qpred <- phipred <- matrix(NA_real_, n, length(auxiliaries),
    dimnames = list(NULL, auxiliaries))
  for (k in seq_len(max(folds))) {
    tr <- which(folds != k); va <- which(folds == k)
    logistic <- if (is.null(known_probability)) gp_logistic(
      if (include_x) dat$X else NULL, dat$Z, tr,
      categorical = x_categorical, multiplier = propensity_multiplier,
      power = propensity_power) else list(probability = rep_len(known_probability, n))
    e <- logistic$probability
    pred[va] <- e[va]
    a <- dat$Z / e - (1 - dat$Z) / (1 - e)
    X <- if (include_x) cbind(1, dat$X) else matrix(1, n, 1)
    mu <- sapply(0:1, function(z) {
      rows <- tr[dat$Z[tr] == z]
      drop(X[va, , drop = FALSE] %*% solve(crossprod(X[rows, , drop = FALSE]),
        crossprod(X[rows, , drop = FALSE], dat$Y1[rows])))
    })
    base <- mu[, 2] - mu[, 1] + a[va] *
      (dat$Y1[va] - mu[cbind(seq_along(va), dat$Z[va] + 1L)])
    S[va, 1L] <- base
    models[[k]] <- list(logistic = logistic, train = tr)
    for (j in auxiliaries) {
      other <- setdiff(c('Y2', 'Y3'), j)
      if (categorical) {
        pkey <- if (calibration == 'covariate_dependent')
          paste(dat[[j]], dat$X, sep = '|') else as.character(dat[[j]])
        P <- gp_indicator(pkey, sort(unique(pkey[tr])))
        variables <- c('Z', if (include_x) 'X', other)
        key <- do.call(paste, c(lapply(dat[variables], as.character), sep = '|'))
        B <- gp_indicator(key, sort(unique(key[tr])))
      } else {
        P <- sapply(0:degree, function(d) dat[[j]]^d)
        R <- sapply(0:instrument_degree, function(d) dat[[other]]^d)
        if (include_x) R <- cbind(R, R * dat$X)
        B <- cbind(R * (dat$Z == 0), R * (dat$Z == 1))
      }
      G <- crossprod(B[tr, , drop = FALSE]) / length(tr)
      C <- crossprod(B[tr, , drop = FALSE], P[tr, , drop = FALSE]) / length(tr)
      h <- crossprod(B[tr, , drop = FALSE], dat$Y1[tr]) / length(tr)
      target <- crossprod(P[tr, , drop = FALSE], a[tr]) / length(tr)
      normal <- t(C) %*% solve(G, C)
      theta <- solve(normal, t(C) %*% solve(G, h))
      eta <- solve(G, C) %*% solve(normal, target)
      phi <- drop(P[va, , drop = FALSE] %*% theta)
      q <- drop(B[va, , drop = FALSE] %*% eta)
      S[va, j] <- base + (q - a[va]) * (dat$Y1[va] - phi)
      qpred[va, j] <- q; phipred[va, j] <- phi
    }
  }
  centered <- sweep(S, 2L, colMeans(S), '-')
  independent <- if (is.null(cluster)) centered else
    t(vapply(split(seq_len(n), as.character(cluster)), function(ii)
      colSums(centered[ii, , drop = FALSE]), numeric(ncol(centered))))
  covariance <- crossprod(independent) / n
  raw <- if (weight == 'identity' || ncol(S) == 1L) rep(1, ncol(S)) else
    drop(solve(covariance, rep(1, ncol(S))))
  weights <- raw / sum(raw)
  estimate <- sum(colMeans(S) * weights)
  correction <- if (!is.null(cluster) && small_sample)
    length(unique(cluster)) / (length(unique(cluster)) - 1) else 1
  variance <- correction * drop(t(weights) %*% covariance %*% weights) / n
  list(estimate = estimate, variance = variance, se = sqrt(variance),
    covariance = covariance, weights = weights, scores = S, probability = pred,
    models = models, representers = qpred, bridges = phipred)
}

# A correctly specified model with covariate-dependent treatment assignment and
# heterogeneous effects. The population ATE is effect because E[X]=0.
gp_generate <- function(n = 800L, effect = 0, seed = 294001L) {
  set.seed(seed)
  X <- runif(n, -1, 1)
  e <- plogis(.2 + .7 * X)
  Z <- rbinom(n, 1, e)
  latent <- .7 * X + (effect + .25 * X) * Z + rnorm(n)
  data.frame(X = X, Z = Z, Y1 = latent + rnorm(n),
    Y2 = .5 + 1.5 * latent + rnorm(n),
    Y3 = -1 + .8 * latent + rnorm(n), e = e)
}
