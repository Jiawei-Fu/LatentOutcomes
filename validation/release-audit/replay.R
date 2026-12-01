# Rscript validation/release-audit/replay.R [optional installed library path]
args <- commandArgs(TRUE)
if (length(args)) .libPaths(c(normalizePath(args[1L]), .libPaths()))
library(LatentOutcomes)
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script)); old <- file.path(dirname(here),'paper-subset')
staging <- tempfile('paper-subset-'); dir.create(staging)
dir.create(file.path(staging,'checkpoints')); dir.create(file.path(staging,'results'))
stopifnot(all(file.copy(file.path(old,c('run.R','reference.csv')),staging)))
status <- system2(file.path(R.home('bin'),'Rscript'), c(shQuote(file.path(staging,'run.R')),
  '--reps=4','--cores=1',shQuote(paste0('--library=',dirname(system.file(package='LatentOutcomes'))))))
stopifnot(status==0L)
r <- readRDS(file.path(staging,'results','replications.rds'))
ref <- read.csv(file.path(old,'reference.csv'),stringsAsFactors=FALSE)
matched <- merge(r,subset(ref,method=='bridge'),by=c('cell_id','repetition'),suffixes=c('.fit','.ref'))
bench <- merge(r,subset(ref,method=='benchmark'),by=c('cell_id','repetition'),suffixes=c('.fit','.ref'))
stopifnot(nrow(r)==16L,nrow(matched)==16L,nrow(bench)==16L)
out <- data.frame(cell=matched$cell_id,repetition=matched$repetition,seed=matched$data_seed.fit,
  estimate_diff=matched$estimate.fit-matched$estimate.ref, se_diff=matched$se.fit-matched$se.ref,
  lower_diff=matched$lower.fit-matched$lower.ref, upper_diff=matched$upper.fit-matched$upper.ref,
  benchmark_diff=bench$benchmark_estimate-bench$estimate.ref,
  benchmark_se_diff=bench$benchmark_se-bench$se.ref,
  fallback_diff=matched$fallback_folds.fit-matched$fallback_folds.ref,
  zero_fold_diff=matched$zero_folds.fit-matched$zero_folds.ref)
write.csv(out,file.path(here,'paper-replay.csv'),row.names=FALSE)
write.csv(r,file.path(here,'paper-replay-fits.csv'),row.names=FALSE)
max_error <- max(abs(as.matrix(out[grepl('_diff$',names(out))])))
cat('Maximum absolute difference:',max_error,'\n')
stopifnot(all(r$success),all(!nzchar(r$error) | is.na(r$error)),max_error < 1e-12)
