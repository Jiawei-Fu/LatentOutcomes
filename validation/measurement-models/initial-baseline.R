# Independent diagnostic of the unchanged original 50 null draws.
root <- if(dir.exists('LatentOutcomes/validation/measurement-models')) 'LatentOutcomes' else '.'
source(file.path(root,'tests/helpers/measurement_models_reference.R'))
outdir <- file.path(root,'validation/measurement-models')
raw <- do.call(rbind,lapply(seq_len(50L),function(i) {
  d <- mm_generate(800L,0,395100L+i)
  score <- 2*(2*d$Z-1)*d$Y1
  estimate <- mean(score); se <- sd(score)/sqrt(nrow(d))
  data.frame(replication=i,seed=395100L+i,n=nrow(d),target=0,
    estimate=estimate,se=se,p_value=2*pnorm(-abs(estimate/se)))
}))
write.csv(raw,file.path(outdir,'initial-baseline.csv'),row.names=FALSE)
report <- capture.output(print(data.frame(attempted=nrow(raw),rejections=sum(raw$p_value<.05),
  rejection_rate=mean(raw$p_value<.05),empirical_sd=sd(raw$estimate),mean_se=mean(raw$se)),
  row.names=FALSE))
writeLines(report,file.path(outdir,'initial-baseline-report.txt'))
cat(paste(report,collapse='\n'),'\n')
