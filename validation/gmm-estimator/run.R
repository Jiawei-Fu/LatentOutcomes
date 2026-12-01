# Modest independent implementation/inference check, not a paper-table replay.
# Run from the repository parent or package root with LatentOutcomes installed.
library(LatentOutcomes)
root <- if (dir.exists('LatentOutcomes/validation/gmm-estimator')) 'LatentOutcomes' else '.'
source(file.path(root,'tests/helpers/gmm_reference.R'))
outdir <- file.path(root,'validation/gmm-estimator')
rows <- list(); at <- 0L
started <- proc.time()[['elapsed']]
for (design in c('categorical','linear')) for (replication in seq_len(50L)) {
  seed <- if(design=='categorical') 782100L+replication else 783100L+replication
  for (alternative in c(FALSE,TRUE)) {
    target <- if(!alternative) 0 else if(design=='categorical') .06 else .3
    n <- 800L
    if(design=='categorical') dat <- simulate_nsi(n,effect=target,seed=seed) else {
      set.seed(seed)
      z <- rbinom(n,1,.5); latent <- target*z+rnorm(n)
      dat <- data.frame(Y1=latent+rnorm(n),Y2=2+.8*latent+rnorm(n),
        Y3=-1+1.3*latent+rnorm(n),Z=z)
    }
    args <- list(outcomes=c('Y1','Y2','Y3'),treatment='Z',assignment_prob=.5,
      instruments=list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),data=dat,
      cross_validate=FALSE,n_folds=3L,seed=194L)
    if(design=='categorical') args$measurement_types <- c(Y2='categorical',Y3='categorical') else {
      args$first_stage <- 'linear'
      args$instrument_basis <- list(type='poly',degree=3L)
    }
    warnings <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- do.call(estlatent_gmm,args)
      ref <- gmm_audit_reference(dat,fit$fold_id,categorical=design=='categorical',degree=1L)
      tab <- summary(fit)$coefficients
      data.frame(design=design,replication=replication,seed=seed,n=n,target=target,
        estimate=fit$estimate,se=fit$se,p_value=tab[1L,4L],
        lower=fit$conf_int[1L],upper=fit$conf_int[2L],
        estimate_error=abs(fit$estimate-ref$estimate),
        se_error=abs(fit$se-ref$se),
        score_error=max(abs(fit$score_matrix-ref$scores)),
        weight_error=max(abs(fit$gmm_weights-ref$weights)),
        status='ok',error='',row.names=NULL)
    },warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
      error=function(e) data.frame(design=design,replication=replication,seed=seed,n=n,target=target,
        estimate=NA_real_,se=NA_real_,p_value=NA_real_,lower=NA_real_,upper=NA_real_,
        estimate_error=NA_real_,se_error=NA_real_,score_error=NA_real_,weight_error=NA_real_,
        status='failed',error=conditionMessage(e),row.names=NULL))
    result$warnings <- paste(warnings,collapse=' | ')
    at<-at+1L;rows[[at]]<-result
  }
}
raw <- do.call(rbind,rows)
write.csv(raw,file.path(outdir,'replications.csv'),row.names=FALSE)
wilson <- function(x,n) {
  z<-qnorm(.975);p<-x/n;center<-(p+z^2/(2*n))/(1+z^2/n)
  radius<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n)
  c(center-radius,center+radius)
}
summary <- do.call(rbind,lapply(split(raw,list(raw$design,raw$target),drop=TRUE),function(d) {
  ok<-d$status=='ok'; reject<-sum(d$p_value[ok]<.05); count<-sum(ok)
  ci<-if(count)wilson(reject,count) else c(NA_real_,NA_real_)
  data.frame(design=d$design[1],target=d$target[1],attempted=nrow(d),usable=count,
    failed=sum(!ok),warnings=sum(nzchar(d$warnings)),rejections=reject,
    rejection_rate=if(count)reject/count else NA_real_,wilson_lower=ci[1],wilson_upper=ci[2],
    mean_estimate=mean(d$estimate[ok]),bias=mean(d$estimate[ok])-d$target[1],
    empirical_sd=sd(d$estimate[ok]),mean_se=mean(d$se[ok]),
    coverage=mean(d$lower[ok]<=d$target[1]&d$upper[ok]>=d$target[1]))
}))
write.csv(summary,file.path(outdir,'summary.csv'),row.names=FALSE)
report <- capture.output({
  cat('Independent GMM estimator check\n')
  cat('Package:',as.character(packageVersion('LatentOutcomes')),'\n')
  print(summary,row.names=FALSE)
  cat('All attempts:',nrow(raw),'\nFailed:',sum(raw$status!='ok'),'\n')
  cat('Maximum independent estimate, SE, score and weight differences:\n')
  print(vapply(raw[c('estimate_error','se_error','score_error','weight_error')],max,numeric(1),na.rm=TRUE))
  cat('Elapsed seconds:',proc.time()[['elapsed']]-started,'\n')
})
writeLines(report,file.path(outdir,'run_report.txt'));cat(paste(report,collapse='\n'),'\n')
writeLines(capture.output(sessionInfo()),file.path(outdir,'session.txt'))
stopifnot(nrow(raw)==200L,all(raw$status=='ok'),!any(nzchar(raw$warnings)),
  max(raw$estimate_error)<1e-8,max(raw$se_error)<1e-8,
  max(raw$score_error)<1e-8,max(raw$weight_error)<1e-8)
