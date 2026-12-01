# Replay the fixed-scope calibration/power exercise originally run with nsi 0.2.0.
# Script paths/imports updated for LatentOutcomes; archived outputs retain their original version.
# Run after installing package; no production estimation helper is used by the
# independent reference_gmm function defined in the specification test script.
source('LatentOutcomes/tests/specification.R')
rows <- vector('list',400L)
for(i in 1:200) {
  dat <- simulate_nsi(800, effect=0, seed=960000L+i)
  for(s in 1:2) {
    if(s==2) dat$Y1 <- dat$Y1 + .2*dat$Z
    P <- lapply(dat[c('Y2','Y3')], indicators)
    B <- list(cells(dat[c('Z','Y3')]), cells(dat[c('Z','Y2')]))
    reference <- reference_gmm(dat$Y1,P,B)
    fitted <- do.call(nsi_spec_test,test_arguments(dat))
    close(fitted$joint$statistic,reference$statistic,tolerance=1e-10)
    close(fitted$joint$p_value,reference$p_value,tolerance=1e-10)
    stopifnot(fitted$joint$status=='ok',fitted$joint$df==10L)
    k<-2L*(i-1L)+s
    rows[[k]]<-data.frame(design=if(s==1)'valid_bridge_null' else 'direct_benchmark_effect',
      repetition=i,data_seed=960000L+i,n=800,
      statistic=fitted$joint$statistic,p_value=fitted$joint$p_value,
      reference_statistic=reference$statistic,reference_p_value=reference$p_value,
      max_covariance_difference=max(abs(fitted$details$joint$covariance-reference$covariance)),
      status=fitted$joint$status)
  }
}
draws<-do.call(rbind,rows)
write.csv(draws,'LatentOutcomes/validation/specification-test/replications.csv',row.names=FALSE)
wilson<-function(k,m) {z<-qnorm(.975); p<-k/m; c0<-(p+z*z/(2*m))/(1+z*z/m); w<-z*sqrt(p*(1-p)/m+z*z/(4*m*m))/(1+z*z/m);c(c0-w,c0+w)}
summary<-do.call(rbind,lapply(split(draws,draws$design),function(x) {
 k<-sum(x$p_value<.05);ci<-wilson(k,nrow(x));
 data.frame(design=unique(x$design),replications=nrow(x),n=800,rejections=k,
 rejection_rate=k/nrow(x),mc_lower=ci[1],mc_upper=ci[2],
 max_statistic_difference=max(abs(x$statistic-x$reference_statistic)),
 max_p_value_difference=max(abs(x$p_value-x$reference_p_value)),
 failed=sum(x$status!='ok'))
}))
write.csv(summary,'LatentOutcomes/validation/specification-test/summary.csv',row.names=FALSE)
print(summary,row.names=FALSE)
writeLines(c('SPECIFICATION TEST: INDEPENDENT CALIBRATION / POWER CHECK',
 paste('Package:',packageVersion('LatentOutcomes')),R.version.string,
 'Fixed scope: 200 categorical data sets, n=800, latent effect zero, seeds 960001:960200.',
 'Valid model is simulate_nsi categorical design. Invalid paired model adds 0.2*Z to Y1 only.',
 'Same 200 data sets are used in both designs; each joint J statistic is compared to an independently assembled two-step GMM calculation.',
 'No fitting failure, candidate replacement, or adaptive seed selection occurred.',
 'This modest simulation is an implementation/calibration sanity check, not a universal type-I-error or power guarantee.',
 capture.output(print(summary,row.names=FALSE))),
 'LatentOutcomes/validation/specification-test/run_report.txt')
