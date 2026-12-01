# Independent bounded validation of the new regression GMM interface.
# Run from the package source root with Rscript validation/gmm-regression/run-validation.R.
# All 120 datasets, including any fit failures, are retained; no seed replacement.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1L]) else normalizePath('.')
stopifnot(file.exists(file.path(root, 'DESCRIPTION')))
for (file in list.files(file.path(root, 'R'), pattern = '\\.R$', full.names = TRUE))
  source(file)
destination <- file.path(root, 'validation', 'gmm-regression')
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
replications <- 120L
n <- 1200L
seed_base <- 2026113001L
truth <- c('(Intercept)' = 0, Z = .4, X1 = .5, X2 = -.3)
fit_records <- coefficient_records <- vector('list', 2L * replications)
index <- 0L
started <- Sys.time()
for (replication in seq_len(replications)) {
  data_seed <- seed_base + replication - 1L
  set.seed(data_seed)
  Z <- rbinom(n, 1, .5)
  X1 <- rnorm(n); X2 <- rnorm(n)
  eta <- .4 * Z + .5 * X1 - .3 * X2 + rnorm(n)
  dat <- data.frame(Y1 = eta + rnorm(n), Y2 = 1 + 2 * eta + rnorm(n),
    Y3 = 4 - eta + rnorm(n), Z = Z, X1 = X1, X2 = X2)
  common <- list(outcomes = c('Y1', 'Y2', 'Y3'), treatment = 'Z',
    covariates = c('X1', 'X2'), data = dat,
    instruments = list(Y2 = c('Z', 'X1', 'X2', 'Y3'),
      Y3 = c('Z', 'X1', 'X2', 'Y2')),
    mod = eta ~ Z + X1 + X2, n_folds = 3L, seed = 88001L,
    cross_validate = FALSE, instrument_basis = list(type = 'poly', degree = 1L))
  for (method in c('nonparametric', 'sem')) {
    index <- index + 1L
    fit_args <- common
    if (method == 'nonparametric') {
      fit_args$bridge_basis <- list(type = 'poly', degree = 1L)
      fit_args$control <- list(bridge_penalty = 0)
    } else fit_args$measurement_models <- 'eta =~ 1*Y1 + Y2 + Y3'
    fit_started <- proc.time()[['elapsed']]
    warnings <- character()
    fitted <- tryCatch(withCallingHandlers(do.call(estlatent_gmm, fit_args),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart('muffleWarning')
      }), error = identity)
    success <- !inherits(fitted, 'error')
    fit_records[[index]] <- data.frame(replication = replication,
      data_seed = data_seed, method = method, n = n, success = success,
      error = if (success) '' else conditionMessage(fitted),
      warnings = paste(warnings, collapse = ' | '),
      seconds = proc.time()[['elapsed']] - fit_started,
      contrast_rank = if (success) fitted$contrast_rank else NA_integer_)
    coefficient_records[[index]] <- data.frame(replication = replication,
      data_seed = data_seed, method = method, term = names(truth),
      truth = as.numeric(truth), success = success,
      estimate = if (success) as.numeric(coef(fitted)[names(truth)]) else NA_real_,
      se = if (success) as.numeric(sqrt(diag(vcov(fitted)))[names(truth)]) else NA_real_,
      lower = if (success) confint(fitted)[names(truth), 1L] else NA_real_,
      upper = if (success) confint(fitted)[names(truth), 2L] else NA_real_)
  }
  # Save progress and every failure rather than losing an interrupted experiment.
  utils::write.csv(do.call(rbind, fit_records[seq_len(index)]),
    file.path(destination, 'fit-results.csv'), row.names = FALSE)
  utils::write.csv(do.call(rbind, coefficient_records[seq_len(index)]),
    file.path(destination, 'coefficient-results.csv'), row.names = FALSE)
  if (replication %% 20L == 0L) cat('Completed', replication, 'of', replications,
    'paired datasets.\n')
}
fits <- do.call(rbind, fit_records)
coefficients <- do.call(rbind, coefficient_records)
summaries <- lapply(split(coefficients, interaction(coefficients$method,
  coefficients$term, drop = TRUE)), function(rows) {
  ok <- rows$success & is.finite(rows$estimate) & is.finite(rows$se)
  valid <- rows[ok, , drop = FALSE]; m <- nrow(valid)
  if (!m) return(data.frame(method = rows$method[1L], term = rows$term[1L],
    attempted = nrow(rows), successful = 0, bias = NA, bias_mcse = NA,
    empirical_sd = NA, mean_se = NA, mean_se_mcse = NA, se_sd_ratio = NA,
    coverage = NA, coverage_mcse = NA, coverage_mc_lower = NA, coverage_mc_upper = NA))
  covered <- valid$lower <= valid$truth & valid$truth <= valid$upper
  coverage <- mean(covered); z <- qnorm(.975); denominator <- 1 + z^2 / m
  center <- (coverage + z^2 / (2 * m)) / denominator
  radius <- z * sqrt(coverage * (1 - coverage) / m + z^2 / (4 * m^2)) / denominator
  empirical_sd <- sd(valid$estimate)
  data.frame(method = rows$method[1L], term = rows$term[1L],
    attempted = nrow(rows), successful = m,
    bias = mean(valid$estimate - valid$truth), bias_mcse = empirical_sd / sqrt(m),
    empirical_sd = empirical_sd, mean_se = mean(valid$se),
    mean_se_mcse = sd(valid$se) / sqrt(m),
    se_sd_ratio = mean(valid$se) / empirical_sd, coverage = coverage,
    coverage_mcse = sqrt(coverage * (1 - coverage) / m),
    coverage_mc_lower = center - radius, coverage_mc_upper = center + radius)
})
summary <- do.call(rbind, summaries); rownames(summary) <- NULL
utils::write.csv(summary, file.path(destination, 'summary.csv'), row.names = FALSE)
writeLines(c(capture.output(sessionInfo()), '',
  paste('Started:', format(started, tz = 'UTC')),
  paste('Finished:', format(Sys.time(), tz = 'UTC')),
  paste('R source loaded from:', root),
  'Cross-fitting fold seed: 88001; dataset seeds: 2026113001 through 2026113120.'),
  file.path(destination, 'session-info.txt'))
print(summary, row.names = FALSE)
cat('Failed fits:', sum(!fits$success), 'of', nrow(fits), '\n')
