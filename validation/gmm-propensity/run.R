# Prespecified modest calibration check with estimated assignment probabilities.
# All attempts and seeds are retained. This is not a paper-table replay.
library(LatentOutcomes)
root <- if (dir.exists('LatentOutcomes/validation/gmm-propensity')) 'LatentOutcomes' else '.'
source(file.path(root, 'tests/helpers/gmm_propensity_reference.R'))
outdir <- file.path(root, 'validation/gmm-propensity')
rows <- list(); at <- 0L; started <- proc.time()[['elapsed']]
for (replication in seq_len(100L)) for (target in c(0, .3)) {
  seed <- 294100L + replication
  dat <- gp_generate(800L, effect = target, seed = seed)
  for (assignment in c('estimated', 'oracle_known')) {
    args <- list(outcomes = c('Y1', 'Y2', 'Y3'), treatment = 'Z',
      assignment_prob = if (assignment == 'estimated') 'estimate' else dat$e,
      covariates = 'X',
      instruments = list(Y2 = c('Z', 'X', 'Y3'), Y3 = c('Z', 'X', 'Y2')),
      data = dat, first_stage = 'linear', n_folds = 3L, seed = 194L,
      cross_validate = FALSE,
      instrument_basis = list(type = 'poly', degree = 2L,
        by_variable = list(X = list(type = 'poly', degree = 1L))))
    if (assignment == 'estimated') args$propensity_control <-
      nsi_propensity_control(penalty_grid = .01, tolerance = 1e-11)
    warnings <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- do.call(estlatent_gmm, args)
      reference <- gp_reference(dat, fit$fold_id,
        known_probability = if (assignment == 'oracle_known') dat$e else NULL)
      data.frame(assignment = assignment, replication = replication, seed = seed,
        n = nrow(dat), target = target, estimate = fit$estimate, se = fit$se,
        p_value = summary(fit)$coefficients[1L, 4L],
        lower = fit$conf_int[1L], upper = fit$conf_int[2L],
        estimate_error = abs(fit$estimate - reference$estimate),
        se_error = abs(fit$se - reference$se),
        score_error = max(abs(fit$score_matrix - reference$scores)),
        probability_error = max(abs(fit$propensity_predictions - reference$probability)),
        probability_min = min(fit$propensity_predictions),
        probability_max = max(fit$propensity_predictions),
        status = 'ok', error = '', row.names = NULL)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart('muffleWarning')
    }), error = function(e) data.frame(assignment = assignment, replication = replication,
      seed = seed, n = nrow(dat), target = target, estimate = NA_real_, se = NA_real_,
      p_value = NA_real_, lower = NA_real_, upper = NA_real_,
      estimate_error = NA_real_, se_error = NA_real_, score_error = NA_real_,
      probability_error = NA_real_, probability_min = NA_real_, probability_max = NA_real_,
      status = 'failed', error = conditionMessage(e), row.names = NULL))
    result$warnings <- paste(warnings, collapse = ' | ')
    at <- at + 1L; rows[[at]] <- result
  }
}
draws <- do.call(rbind, rows)
write.csv(draws, file.path(outdir, 'replications.csv'), row.names = FALSE)
wilson <- function(k, n) {
  z <- qnorm(.975); p <- k / n
  center <- (p + z^2 / (2*n)) / (1 + z^2 / n)
  radius <- z * sqrt(p*(1-p)/n + z^2/(4*n*n)) / (1 + z^2 / n)
  c(center - radius, center + radius)
}
summary <- do.call(rbind, lapply(split(draws, list(draws$assignment, draws$target), drop = TRUE), function(d) {
  ok <- d$status == 'ok'; usable <- sum(ok); rejected <- sum(d$p_value[ok] < .05)
  interval <- if (usable) wilson(rejected, usable) else c(NA_real_, NA_real_)
  data.frame(assignment = d$assignment[1L], target = d$target[1L],
    attempted = nrow(d), usable = usable, failed = sum(!ok),
    warnings = sum(nzchar(d$warnings)), mean_estimate = mean(d$estimate[ok]),
    bias = mean(d$estimate[ok]) - d$target[1L], empirical_sd = sd(d$estimate[ok]),
    mean_se = mean(d$se[ok]), se_to_sd = mean(d$se[ok]) / sd(d$estimate[ok]),
    rejection_rate = rejected / usable, rejections = rejected,
    wilson_lower = interval[1L], wilson_upper = interval[2L],
    coverage = mean(d$lower[ok] <= d$target[1L] & d$upper[ok] >= d$target[1L]))
}))
write.csv(summary, file.path(outdir, 'summary.csv'), row.names = FALSE)
report <- capture.output({
  cat('Independent estimated-propensity GMM check\n')
  cat('Package:', as.character(packageVersion('LatentOutcomes')), '\n')
  cat('100 paired null/alternative datasets; 200 estimated and 200 oracle-known fits.\n')
  cat('DGP: X uniform(-1,1); e(X)=plogis(.2+.7X); effect(X)=target+.25X.\n')
  cat('Fixed seeds 294101:294200, n=800, three folds with seed194.\n')
  print(summary, row.names = FALSE)
  cat('All attempts:', nrow(draws), '\nFailed:', sum(draws$status != 'ok'), '\n')
  cat('Maximum independent estimate, SE, score and probability differences:\n')
  print(vapply(draws[c('estimate_error', 'se_error', 'score_error', 'probability_error')],
    max, numeric(1), na.rm = TRUE))
  cat('Elapsed seconds:', proc.time()[['elapsed']] - started, '\n')
})
writeLines(report, file.path(outdir, 'run_report.txt'))
cat(paste(report, collapse = '\n'), '\n')
writeLines(capture.output(sessionInfo()), file.path(outdir, 'session.txt'))
stopifnot(nrow(draws) == 400L, all(draws$status == 'ok'),
  !any(nzchar(draws$warnings)), max(draws$estimate_error) < 2e-7,
  max(draws$se_error) < 2e-7, max(draws$score_error) < 2e-6,
  max(draws$probability_error) < 2e-7)
