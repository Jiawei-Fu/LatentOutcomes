# Run with an installed LatentOutcomes, optionally set R_LIBS_USER first.
# Protocol: 80 consecutive seeds, 1400 units, 3 fixed folds. Two-factor design
# adapted from Jiawei-Fu/LatentOutcomes README. Retain all attempts and warnings.
library(LatentOutcomes)
stopifnot(requireNamespace('lavaan', quietly = TRUE))
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1L])
outdir <- dirname(normalizePath(script))
rows <- list(); differences <- list()
for (i in seq_len(80L)) {
  seed <- 3011600L + i
  set.seed(seed)
  n <- 1400L
  X <- 3*rnorm(n); Z <- sample(rep(0:1, each = n/2L))
  eta <- X + 2*Z + rnorm(n); extra <- X + rnorm(n)
  d <- data.frame(X, Z, Y1 = eta + rnorm(n),
    Y2 = .5*eta + extra + 2*rnorm(n), Y3 = 2*eta + 2*extra + 2*rnorm(n))
  args <- list(outcomes=c('Y1','Y2','Y3'), treatment='Z', covariates='X', data=d,
    instruments=list(Y2=c('Z','X','Y3'), Y3=c('Z','X','Y2')),
    instrument_basis=list(type='poly',degree=1L), n_folds=3L, seed=713L,
    cross_validate=FALSE)
  for(stage in c('benchmark','nonparametric','sem')) {
    settings <- args
    if(stage=='benchmark') {
      settings$outcomes <- 'Y1'; settings$instruments <- list()
    } else if(stage=='nonparametric') {
      settings$bridge_basis <- list(type='poly',degree=1L)
      settings$control <- list(bridge_penalty=0)
    } else settings$measurement_models <- 'eta =~ 1*Y1 + Y2 + Y3'
    preds <- list(); loads <- list()
    for(model in c('Z','Z+X')) {
      settings$mod <- as.formula(paste('eta ~',model)); warnings <- character()
      f <- tryCatch(withCallingHandlers(do.call(estlatent_gmm,settings),
        warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}), error=identity)
      ok <- !inherits(f,'error')
      terms <- if(model=='Z') 'Z' else c('Z','X')
      rows[[length(rows)+1L]] <- data.frame(seed,stage,model,term=terms,
        target=ifelse(terms=='Z',2,1),estimate=if(ok) unname(coef(f)[terms]) else NA_real_,
        se=if(ok) unname(sqrt(diag(vcov(f)))[terms]) else NA_real_,
        error=if(ok) '' else conditionMessage(f),warnings=paste(unique(warnings),collapse=' | '))
      if(ok && stage != 'benchmark') preds[[model]] <- f$bridge_predictions
      if(ok && stage == 'sem') loads[[model]] <- lapply(f$measurement_fits, `[[`, 'loadings')
    }
    if(length(preds)==2L) differences[[length(differences)+1L]] <- data.frame(seed,stage,
      max_bridge_change=max(abs(preds[[1L]]-preds[[2L]])),
      max_loading_change=if(length(loads)==2L) max(abs(unlist(loads[[1L]])-unlist(loads[[2L]]))) else NA_real_)
  }
}
all <- do.call(rbind,rows); write.csv(all,file.path(outdir,'draws.csv'),row.names=FALSE)
changes <- do.call(rbind,differences); write.csv(changes,file.path(outdir,'first-stage.csv'),row.names=FALSE)
by_cell <- split(all,list(all$stage,all$model,all$term),drop=TRUE)
stats <- do.call(rbind,lapply(by_cell,function(x) {
  use <- is.finite(x$estimate); b <- x$estimate[use]; s <- x$se[use]; t <- x$target[1L]
  data.frame(stage=x$stage[1], model=x$model[1], term=x$term[1],target=t,attempted=nrow(x),
    successful=sum(use),mean=mean(b),bias=mean(b)-t,mean_se=mean(s),empirical_sd=sd(b),
    coverage=if(length(b))mean(abs(b-t)<=qnorm(.975)*s) else NA_real_)
}));write.csv(stats,file.path(outdir,'summary.csv'),row.names=FALSE)
print(stats,row.names=FALSE);print(table(all$error));print(summary(changes))
