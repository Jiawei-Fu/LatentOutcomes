# Rscript validation/release-audit/run.R [installed library path] [--defaults]
args <- commandArgs(TRUE)
use_defaults <- '--defaults' %in% args
args <- setdiff(args, '--defaults')
if (length(args)) .libPaths(c(normalizePath(args[1L]), .libPaths()))
library(LatentOutcomes)
stopifnot(requireNamespace('lavaan', quietly = TRUE))
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
if (use_defaults) {
  here <- file.path(here, 'defaults-results')
  dir.create(here, showWarnings = FALSE)
}
poly1 <- list(type = 'poly', degree = 1L)
reps <- 128L
G <- 150L
n <- 8L * G
truth <- c('(Intercept)' = .2, Z = .3, X = -.5, 'Z:X' = .4)
wilson <- function(k, n) {
  if (!n) return(c(NA_real_, NA_real_))
  z <- qnorm(.975); p <- k/n; d <- 1 + z^2/n
  (p + z^2 / (2*n) + c(-1,1)*z*sqrt(p*(1-p)/n + z^2/(4*n*n))) / d
}
capture_fit <- function(fun, args) {
  warnings <- character()
  value <- tryCatch(withCallingHandlers(do.call(fun, args), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart('muffleWarning')
  }), error = identity)
  list(fit = value, warnings = paste(unique(warnings), collapse = ' | '),
       error = if (inherits(value, 'error')) conditionMessage(value) else '')
}
one_dataset <- function(i) {
  seed <- 9310400L + i; set.seed(seed)
  id <- rep(seq_len(G), each = 8L); x <- runif(G, -1, 1); X <- x[id]
  e <- plogis(.7*x); Z <- rbinom(G, 1, e)[id]
  eta <- .2 + .3*Z - .5*X + .4*Z*X + .65*rnorm(G)[id] + .8*rnorm(n)
  noise <- function() .4*rnorm(G)[id] + .9*rnorm(n)
  dat <- data.frame(id, Z, X, Y1 = eta + noise(), Y2 = 1 + 1.5*eta + noise(),
                    Y3 = 2 - .9*eta + noise())
  common <- list(outcomes = c('Y1','Y2','Y3'), treatment = 'Z',
    instruments = list(Y2 = c('Z','X','Y3'), Y3 = c('Z','X','Y2')), covariates = 'X',
    cluster = 'id', data = dat, n_folds = 3L, cross_validate = FALSE,
    instrument_basis = poly1, seed = 2271L)
  methods <- c('NSI-known', 'NSI-estimated', 'GMM-known', 'GMM-estimated',
               'regression-NP', 'regression-SEM')
  rows <- lapply(methods, function(method) {
    args <- common; args$bridge_basis <- poly1; args$control <- list(bridge_penalty = 0)
    if (use_defaults) args$instruments <- NULL
    regression <- startsWith(method, 'regression'); nsi <- startsWith(method, 'NSI')
    if (regression) {
      args$mod <- eta ~ Z*X
      if (method == 'regression-SEM') {
        args$bridge_basis <- NULL; args$control <- NULL
        args$measurement_models <- 'eta =~ 1*Y1 + Y2 + Y3'
      }
    } else {
      if (endsWith(method, 'estimated')) {
        if (!use_defaults) args$assignment_prob <- 'estimate'
        args$propensity_control <- nsi_propensity_control(penalty_grid = .01,
          basis_grid = list(linear = poly1))
      } else args$assignment_prob <- e[id]
      if (nsi) args$control$correction_penalty <- .02
    }
    r <- capture_fit(if (nsi) estlatent_nsi else estlatent_gmm, args)
    target <- if (regression) truth else c(ATE = .3)
    row <- data.frame(i, seed, method, term = names(target), target = unname(target),
      estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_,
      fallback_folds = NA_integer_, warnings = r$warnings, error = r$error)
    if (!nzchar(r$error)) {
      fit <- r$fit
      row$estimate <- unname(coef(fit)[names(target)])
      row$se <- unname(sqrt(diag(vcov(fit)))[names(target)])
      row$lower <- confint(fit)[names(target),1]; row$upper <- confint(fit)[names(target),2]
      row$fallback_folds <- sum(fit$diagnostics$folds$status == 'benchmark_fallback')
      stopifnot(all(is.finite(row$estimate)), all(is.finite(row$se)))
    }
    row
  })
  checks <- lapply(c('valid','violated'), function(scenario) {
    tmp <- dat
    if (scenario == 'violated') tmp$Y2 <- tmp$Y2 + 1.2*tmp$Z
    test_args <- list(outcomes=common$outcomes, treatment='Z', instruments=common$instruments,
      data=tmp, cluster='id', bridge_basis=poly1, instrument_basis=poly1)
    if (use_defaults) {
      test_args$instruments <- NULL
      test_args$covariates <- 'X'
    }
    r <- capture_fit(nsi_spec_test, test_args)
    data.frame(i, seed, scenario, p = if (!nzchar(r$error)) r$fit$joint$p_value else NA_real_,
      status = if (!nzchar(r$error)) r$fit$joint$status else 'error',
      reason = if (!nzchar(r$error)) r$fit$joint$reason else r$error, warnings = r$warnings)
  })
  list(draws=do.call(rbind, rows),tests=do.call(rbind, checks))
}
log_scope <- c(paste('Version', as.character(packageVersion('LatentOutcomes'))),
  paste('R', R.version.string), paste('lavaan', as.character(packageVersion('lavaan'))),
  paste('RNG', paste(RNGkind(),collapse=', ')), 'Datasets: 128, n=1200, G=150')
writeLines(log_scope, file.path(here, 'environment.txt'))
results <- lapply(seq_len(reps), one_dataset)
draws <- do.call(rbind, lapply(results, `[[`, 'draws')); tests <- do.call(rbind, lapply(results, `[[`, 'tests'))
write.csv(draws, file.path(here,'draws.csv'), row.names=FALSE)
write.csv(tests, file.path(here,'specification-draws.csv'), row.names=FALSE)
groups <- split(draws,list(draws$method,draws$term),drop=TRUE)
r <- do.call(rbind, lapply(groups, function(x) {
  y <- subset(x,!nzchar(error)); m <- nrow(y); sd_est <- sd(y$estimate)
  k <- sum(y$lower <= y$target & y$target <= y$upper); ci <- wilson(k,m)
  data.frame(method=x$method[1],term=x$term[1],truth=x$target[1],attempted=nrow(x),successful=m,
    bias=mean(y$estimate-y$target), bias_mcse=sd_est/sqrt(m), sd=sd_est, mean_se=mean(y$se),
    se_sd=mean(y$se)/sd_est, coverage=k/m, mc_lower=ci[1],mc_upper=ci[2],fallback_folds=sum(y$fallback_folds),
    warned=sum(nzchar(x$warnings)))
}))
write.csv(r, file.path(here,'summary.csv'), row.names=FALSE)
tab <- do.call(rbind,lapply(split(tests,tests$scenario),function(x){
  m <- sum(is.finite(x$p)); k <- sum(x$p < .05,na.rm=TRUE); ci <- wilson(k,m)
  data.frame(scenario=x$scenario[1],attempted=nrow(x),tested=m,rejected=k,rejection=k/m,mc_lower=ci[1],mc_upper=ci[2])
}))
write.csv(tab,file.path(here,'specification-summary.csv'),row.names=FALSE)
print(r, row.names=FALSE); print(tab, row.names=FALSE)
