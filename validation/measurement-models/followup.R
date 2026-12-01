library(LatentOutcomes)
stopifnot(requireNamespace('lavaan',quietly=TRUE))
root <- if(dir.exists('LatentOutcomes/validation/measurement-models')) 'LatentOutcomes' else '.'
source(file.path(root,'tests/helpers/measurement_models_reference.R'))
outdir <- file.path(root,'validation/measurement-models')
rows <- list(); at <- 0L; started <- proc.time()[['elapsed']]
p_functions <- list(Y2=function(d,tr)cbind(1,d$Y2),Y3=function(d,tr)cbind(1,d$Y3))
for(n in c(800L,3200L)) for(replication in seq_len(250L)) {
  seed <- (if(n==800L) 396000L else 397000L)+replication
  dat <- mm_generate(n,0,seed)
  for(branch in c('formula','sem')) {
    args <- list(outcomes=c('Y1','Y2','Y3'),treatment='Z',assignment_prob=.5,
      instruments=list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),data=dat,
      instrument_basis=list(type='poly',degree=1L),n_folds=3L,seed=395L,
      cross_validate=FALSE,measurement_models=if(branch=='sem')
        'eta =~ 1*Y1 + Y2 + Y3' else list(Y2=~Y2,Y3=~Y3))
    warnings <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- do.call(estlatent_gmm,args)
      ref <- mm_reference(dat,fit$fold_id,p_functions,sem=branch=='sem')
      ht <- 2*(2*dat$Z-1)*dat$Y1
      data.frame(branch=branch,replication=replication,seed=seed,n=n,target=0,
        estimate=fit$estimate,se=fit$se,p_value=summary(fit)$coefficients[1L,4L],
        lower=fit$conf_int[1L],upper=fit$conf_int[2L],
        benchmark_estimate=fit$benchmark$estimate,benchmark_se=fit$benchmark$se,
        ht_estimate=mean(ht),ht_se=sqrt(mean((ht-mean(ht))^2)/n),
        estimate_error=abs(fit$estimate-ref$estimate),se_error=abs(fit$se-ref$se),
        score_error=max(abs(fit$score_matrix-ref$scores)),
        weight_error=max(abs(fit$gmm_weights-ref$weights)),status='ok',error='',row.names=NULL)
    },warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
      error=function(e)data.frame(branch=branch,replication=replication,seed=seed,n=n,target=0,
        estimate=NA_real_,se=NA_real_,p_value=NA_real_,lower=NA_real_,upper=NA_real_,
        benchmark_estimate=NA_real_,benchmark_se=NA_real_,ht_estimate=NA_real_,ht_se=NA_real_,
        estimate_error=NA_real_,se_error=NA_real_,score_error=NA_real_,weight_error=NA_real_,
        status='failed',error=conditionMessage(e),row.names=NULL))
    result$warnings <- paste(warnings,collapse=' | ')
    at <- at+1L; rows[[at]] <- result
  }
}
raw <- do.call(rbind,rows)
write.csv(raw,file.path(outdir,'followup-replications.csv'),row.names=FALSE)
wilson <- function(x,n) {
  z <- qnorm(.975); p <- x/n; center <- (p+z^2/(2*n))/(1+z^2/n)
  radius <- z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n)
  c(center-radius,center+radius)
}
summary <- do.call(rbind,lapply(split(raw,list(raw$branch,raw$n),drop=TRUE),function(d) {
  ok <- d$status=='ok'; count <- sum(ok); reject <- sum(d$p_value[ok]<.05)
  ci <- if(count)wilson(reject,count) else c(NA_real_,NA_real_)
  data.frame(branch=d$branch[1],n=d$n[1],target=0,attempted=nrow(d),usable=count,
    failed=sum(!ok),warnings=sum(nzchar(d$warnings)),rejections=reject,
    rejection_rate=if(count)reject/count else NA_real_,wilson_lower=ci[1],wilson_upper=ci[2],
    mean_estimate=mean(d$estimate[ok]),empirical_sd=sd(d$estimate[ok]),mean_se=mean(d$se[ok]),
    coverage=mean(d$lower[ok]<=0&d$upper[ok]>=0),
    benchmark_rejection=mean(abs(d$benchmark_estimate[ok]/d$benchmark_se[ok])>qnorm(.975)),
    benchmark_empirical_sd=sd(d$benchmark_estimate[ok]),benchmark_mean_se=mean(d$benchmark_se[ok]),
    ht_rejection=mean(abs(d$ht_estimate[ok]/d$ht_se[ok])>qnorm(.975)),
    ht_empirical_sd=sd(d$ht_estimate[ok]),ht_mean_se=mean(d$ht_se[ok]))
}))
write.csv(summary,file.path(outdir,'followup-summary.csv'),row.names=FALSE)
report <- capture.output({
  cat('Independent measurement-model GMM calibration follow-up\n')
  cat('Package:',as.character(packageVersion('LatentOutcomes')),'\n')
  print(summary,row.names=FALSE)
  cat('All attempts:',nrow(raw),'\nFailed:',sum(raw$status!='ok'),'\n')
  cat('Maximum independent estimate, SE, score and weight differences:\n')
  print(vapply(raw[c('estimate_error','se_error','score_error','weight_error')],max,numeric(1),na.rm=TRUE))
  cat('Elapsed seconds:',proc.time()[['elapsed']]-started,'\n')
})
writeLines(report,file.path(outdir,'followup-report.txt'));cat(paste(report,collapse='\n'),'\n')
stopifnot(nrow(raw)==1000L,all(raw$status=='ok'),!any(nzchar(raw$warnings)),
  max(raw$estimate_error)<1e-4,max(raw$se_error)<1e-4,
  max(raw$score_error)<1e-3,max(raw$weight_error)<1e-4)
