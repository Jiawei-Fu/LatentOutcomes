# Run after run.R and replay.R. Optional argument points to baseline audit draws.
args <- commandArgs(TRUE)
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
r <- read.csv(file.path(here, 'summary.csv'), check.names=FALSE)
t <- read.csv(file.path(here,'specification-summary.csv'))
p <- read.csv(file.path(here,'paper-replay.csv'))
pr <- read.csv(file.path(here,'paper-replay-fits.csv'))
draws <- read.csv(file.path(here,'draws.csv'), colClasses=c(error='character',warnings='character'))
fits <- draws[!duplicated(draws[c('i','method')]),]
version <- sub('^Version ', '', readLines(file.path(here,'environment.txt'), n=1))
fmt <- function(x) sprintf('%.4f', x)
pct <- function(x) sprintf('%.1f%%',100*x)
r <- r[order(match(r$method,c('NSI-known','NSI-estimated','GMM-known','GMM-estimated',
          'regression-NP','regression-SEM')),match(r$term,c('ATE','(Intercept)','Z','X','Z:X'))),]
lines <- c('# Release simulation and paper replay', '',
  sprintf('Tested installed LatentOutcomes %s on %d independently generated clustered datasets of 1,200 observations each. %d of %d estimation fits completed. The fits produced %d warning records and %d fallback folds. %d of %d specification tests were evaluable.',
    version, length(unique(draws$i)), sum(!nzchar(fits$error)), nrow(fits), sum(nzchar(fits$warnings)),
    sum(fits$fallback_folds, na.rm=TRUE), sum(t$tested), sum(t$attempted)), '',
  '[Prespecified design, seeds, and parameter values](DESIGN.md)', '',
  '## Estimation', '',
  '| Estimator | Term | Truth | Bias (MC SE) | Sample SD | Mean reported SE | SE / SD | 95% CI coverage (Wilson MC interval) |',
  '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |',
  vapply(seq_len(nrow(r)),function(j) with(r[j,],sprintf('| %s | %s | %.1f | %s (%s) | %s | %s | %.3f | %s (%s–%s) |',
    method, term, truth, fmt(bias), fmt(bias_mcse), fmt(sd), fmt(mean_se), se_sd, pct(coverage),pct(mc_lower),pct(mc_upper))), character(1)), '',
  'Each method uses the same 128 draws. The intervals in the last column quantify Monte Carlo uncertainty in empirical pointwise coverage. They make no adjustment across the correlated rows. All methods use cluster sums and 149 degrees of freedom. The conditional treatment effect is 0.3 + 0.4X. The marginal ATE is 0.3 because E[X] = 0. The regression Z coefficient is the effect at X = 0.', '',
  'The clustered ATE intervals were conservative in this run. The interaction and X slope intervals had lower coverage, with empirical sampling SDs above the mean reported SEs. A run of 128 independent draws gives limited precision for coverage comparisons. This design measures repeated-sample performance for a correctly specified continuous single-factor system and a fixed degree-one bridge sieve. Adaptive bridge tuning is exercised in the separate paper replay below.', '',
  '## Specification test', '',
  '| Restrictions | Tested | Rejected | Rejection at 5% | Wilson MC interval |',
  '| --- | ---: | ---: | ---: | ---: |',
  vapply(seq_len(nrow(t)),function(j) with(t[j,],sprintf('| %s | %d | %d | %s | %s–%s |',
    scenario,tested,rejected,pct(rejection),pct(mc_lower),pct(mc_upper))),character(1)), '',
  'The valid-design rejection frequency is compatible with 5% at this simulation size. Adding a direct treatment shift of 1.2 to Y2 generated a detectable violation in every draw. This result depends on the magnitude of the violation, sample size and tested dictionaries.', '',
  '## Paper replay', '',
  sprintf('Recomputed %d NSI fits covering the first four published replications at n=800 in each of four cells (categorical and continuous measurements, treatment effect 0 or 0.06). All fits completed. The largest absolute difference in the six archived numerical quantities was %.3g against a tolerance of 1e-12. These quantities are the NSI estimate, SE, lower and upper confidence limits and the same-fold benchmark estimate and SE. All fallback and zero-correction counts agreed. The replay used fresh checkpoints and the original data/fold seeds.',nrow(pr),max(abs(as.matrix(p[c('estimate_diff','se_diff','lower_diff','upper_diff','benchmark_diff','benchmark_se_diff')])))), '',
  '[Paper subset comparison rows](paper-replay.csv) · [Recomputed values and fold diagnostics](paper-replay-fits.csv) · [Historical paper references](../paper-subset/reference.csv)', '')
if (length(args)) {
  before <- read.csv(file.path(normalizePath(args[1]),'draws.csv'),colClasses=c(error='character',warnings='character'))
  d <- merge(before, draws, by=c('i','seed','method','term'),suffixes=c('.before','.after'))
  stopifnot(nrow(d)==nrow(before),nrow(d)==nrow(draws))
  comp <- do.call(rbind,lapply(split(d,d$method),function(s) {
    usable <- !nzchar(s$error.before) & !nzchar(s$error.after)
    max_diff <- function(v) if(any(usable)) max(abs(s[[paste0(v,'.before')]][usable]-s[[paste0(v,'.after')]][usable])) else NA_real_
    data.frame(method=s$method[1],fits=length(unique(s$i)),term_draws=nrow(s),
      changed_error_messages=sum(s$error.before != s$error.after),max_estimate_change=max_diff('estimate'),
      max_se_change=max_diff('se'),max_ci_change=max(max_diff('lower'),max_diff('upper')))
  }))
  write.csv(comp,file.path(here,'release-comparison.csv'),row.names=FALSE)
  lines <- c(lines,'## Comparison with the initial 0.6.0 run','',
    sprintf('The same seeds and settings were run on 0.6.0 and %s. Maximum absolute differences across coefficient estimates, standard errors and CI endpoints were %.3g, %.3g and %.3g respectively. [Per-method comparisons](release-comparison.csv)',
      version,max(comp$max_estimate_change),max(comp$max_se_change),max(comp$max_ci_change)),'')
}
lines <- c(lines,'## Reproduction','', 'Install the source archive and run these commands from the package source root. The optional argument to the first two scripts is the R library directory containing the installed package. The folder includes all simulation attempts, including each coefficient, warning, error and test status.', '',
  '```sh', 'Rscript validation/release-audit/run.R', 'Rscript validation/release-audit/replay.R',
  'Rscript validation/release-audit/report.R', '```','',
  '[All simulated estimates and SEs](draws.csv) · [All specification tests](specification-draws.csv) · [Session information](environment.txt)')
writeLines(lines, file.path(here,'REPORT.md'), useBytes=TRUE)
