# Independent calculations from raw data; no estimator solver or fitted nuisance
# object is used to reconstruct the reference scores and covariance.
library(LatentOutcomes)
helper <- if (file.exists('helpers/gmm_reference.R')) 'helpers/gmm_reference.R' else
  if (file.exists('LatentOutcomes/tests/helpers/gmm_reference.R'))
    'LatentOutcomes/tests/helpers/gmm_reference.R' else 'tests/helpers/gmm_reference.R'
source(helper)
close_gmm <- function(a,b,tol=1e-8) stopifnot(isTRUE(all.equal(a,b,
  tolerance=tol,check.attributes=FALSE)))
error_gmm <- function(expr,pattern) {
  out<-tryCatch({force(expr);NULL},error=identity)
  stopifnot(inherits(out,'error'),grepl(pattern,conditionMessage(out)))
}
gmm_args <- function(d) list(outcomes=c('Y1','Y2','Y3'), treatment='Z',
  assignment_prob=.5, instruments=list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),
  measurement_types=c(Y2='categorical',Y3='categorical'),data=d,
  cross_validate=FALSE,n_folds=3L,seed=194L,control=list(keep_fits=TRUE))
compare_gmm <- function(f,r) {
  close_gmm(f$estimate,r$estimate);close_gmm(f$se,r$se)
  close_gmm(f$score_matrix,r$scores);close_gmm(f$moment_covariance,r$omega)
  close_gmm(f$gmm_weights,r$weights);close_gmm(vcov(f)[1,1],r$variance)
  close_gmm(coef(f),r$estimate);close_gmm(sum(f$gmm_weights),1)
  close_gmm(mean(f$contributions),f$estimate)
  close_gmm(f$influence,f$contributions-f$estimate)
}

# Exact population frequencies in every fold. Analytic means=.5; covariance
# diagonal=15/4, off-diagonal=21/8; equal GMM weights; pooled variance=3.
pop<-expand.grid(S=c(-1,1),Y1=c(-1,1),Y2=c(-1,1),Y3=c(-1,1))
pop$p<-with(pop,(1+S*(Y1+Y2+Y3)/4+(Y1*Y2+Y1*Y3+Y2*Y3)/4+S*Y1*Y2*Y3/16)/16)
pop$Z<-as.integer((pop$S+1)/2)
counts<-as.integer(round(4096*pop$p)); stopifnot(sum(counts)==4096)
base<-pop[rep(seq_len(nrow(pop)),counts),c('Y1','Y2','Y3','Z')]
exact<-do.call(rbind,rep(list(base),3L)); exact_folds<-rep(1:3,each=nrow(base))
ea<-gmm_args(exact);ea$fold_id<-exact_folds
oracle<-do.call(estlatent_gmm,ea)
close_gmm(oracle$score_means,rep(.5,3));close_gmm(oracle$gmm_weights,rep(1/3,3))
O<-matrix(21/8,3,3);diag(O)<-15/4
close_gmm(oracle$moment_covariance,O);close_gmm(oracle$asymptotic_variance,3)
close_gmm(oracle$se,sqrt(3/nrow(exact)))
close_gmm(oracle$representer_predictions[,'Y2'],exact$Y3+2*exact$Z-1)
close_gmm(oracle$bridge_predictions[,'Y2'],exact$Y2)

# Categorical finite-sample bridges and representers from independent indicator
# matrices, plus scalar efficient and identity GMM pooling.
dat<-simulate_nsi(1200,effect=.06,seed=782001)
args<-gmm_args(dat);fit<-do.call(estlatent_gmm,args)
ref<-gmm_audit_reference(dat,fit$fold_id)
compare_gmm(fit,ref)
for(k in seq_along(fit$fold_fits)) for(j in c('Y2','Y3'))
  close_gmm(fit$fold_fits[[k]]$representers[[j]]$balance,rep(0,5))
ai<-args;ai$gmm_weight<-'identity';identity_fit<-do.call(estlatent_gmm,ai)
compare_gmm(identity_fit,gmm_audit_reference(dat,identity_fit$fold_id,weight='identity'))

# Cluster covariance uses sums, preserving unequal cluster sizes. CR0 singleton
# inference reduces to IID when the same folds are supplied.
ac<-args;ac$cluster<-rep(seq_len(257L),length.out=nrow(dat))
ac$fold_id<-(ac$cluster-1L)%%3L+1L
clustered<-do.call(estlatent_gmm,ac)
compare_gmm(clustered,gmm_audit_reference(dat,clustered$fold_id,cluster=ac$cluster))
stopifnot(clustered$df==256L,
  all(vapply(split(clustered$fold_id,ac$cluster),function(z)length(unique(z)),integer(1))==1L))
close_gmm(confint(clustered)[1,],clustered$estimate+c(-1,1)*qt(.975,256)*clustered$se)
asingle<-args;asingle$cluster<-seq_len(nrow(dat));asingle$fold_id<-fit$fold_id
asingle$small_sample<-FALSE;single<-do.call(estlatent_gmm,asingle)
close_gmm(single$score_matrix,fit$score_matrix);close_gmm(single$se,fit$se)
close_gmm(single$gmm_weights,fit$gmm_weights)

# Conditional bridges, a known variable assignment probability, and benchmark
# arm regressions are reconstructed from raw binary-covariate regressions.
ax<-args;ax$covariates<-'X';ax$covariate_types<-c(X='categorical')
ax$instruments<-list(Y2=c('Z','X','Y3'),Y3=c('Z','X','Y2'))
ax$assignment_prob<-ifelse(dat$X==0,.35,.65)
xf<-do.call(estlatent_gmm,ax)
compare_gmm(xf,gmm_audit_reference(dat,xf$fold_id,e=ax$assignment_prob,covariate=TRUE))
ax_function<-ax;ax_function$assignment_prob<-function(x)ifelse(x$X==0,.35,.65)
close_gmm(do.call(estlatent_gmm,ax_function)$score_matrix,xf$score_matrix)
ax_column<-ax;ax_column$data$known_e<-ax$assignment_prob
ax_column$assignment_prob<-'known_e'
close_gmm(do.call(estlatent_gmm,ax_column)$score_matrix,xf$score_matrix)
ax_dependent<-ax;ax_dependent$calibration<-'covariate_dependent'
dependent<-do.call(estlatent_gmm,ax_dependent)
compare_gmm(dependent,gmm_audit_reference(dat,dependent$fold_id,
  e=ax$assignment_prob,covariate=TRUE,calibration='covariate_dependent'))
bad_e<-args;bad_e$assignment_prob<-ax$assignment_prob
error_gmm(do.call(estlatent_gmm,bad_e),'covariates')
bad_e<-ax;bad_e$assignment_prob[1]<-.45
error_gmm(do.call(estlatent_gmm,bad_e),'same|identical|function')

# Continuous fixed polynomial sieve spans; raw powers
# independently check the package's centered/scaled basis implementation.
set.seed(782002);nc<-1200L
zd<-rbinom(nc,1,.5);latent<-.3*zd+rnorm(nc)
cont<-data.frame(Y1=latent+rnorm(nc),Y2=2+.8*latent+rnorm(nc),
  Y3=-1+1.3*latent+rnorm(nc),Z=zd)
ap<-gmm_args(cont);ap$measurement_types<-NULL
ap$bridge_basis<-list(type='poly',degree=2L)
ap$instrument_basis<-list(type='poly',degree=3L)
ap$control$bridge_penalty<-0
polyfit<-do.call(estlatent_gmm,ap)
compare_gmm(polyfit,gmm_audit_reference(cont,polyfit$fold_id,categorical=FALSE))
al<-ap;al$bridge_basis<-list(type='poly',degree=1L)
linearfit<-do.call(estlatent_gmm,al)
compare_gmm(linearfit,gmm_audit_reference(cont,linearfit$fold_id,
  categorical=FALSE,degree=1L))
stopifnot(linearfit$settings$first_stage=='nonparametric')

# Evaluation outcomes cannot influence their own training bridges, representers,
# regression models or inner tuning records. Pooling is allowed to use all scores.
av<-args;av$cross_validate<-TRUE
av$cv_control<-gmm_cv_control(n_folds=2L)
cvfit<-do.call(estlatent_gmm,av)
changed<-dat;held<-which(cvfit$fold_id==1L)
changed$Y1[held]<-changed$Y1[held]+1
av$data<-changed;av$fold_id<-cvfit$fold_id
changed_fit<-do.call(estlatent_gmm,av)
stopifnot(identical(cvfit$fold_fits[[1]],changed_fit$fold_fits[[1]]),
  identical(cvfit$cv[[1]],changed_fit$cv[[1]]),
  all(vapply(cvfit$cv,function(z)identical(z$stage,'bridge_only'),logical(1))))
close_gmm(cvfit$bridge_predictions[held,],changed_fit$bridge_predictions[held,])
close_gmm(cvfit$representer_predictions[held,],changed_fit$representer_predictions[held,])

# Degenerate score covariance has no automatic ridge or silently dropped moment.
just<-dat;ja<-gmm_args(just);ja$outcomes<-c('Y1','Y2')
ja$instruments<-list(Y2='Z');ja$measurement_types<-c(Y2='categorical')
ja$data$Y2<-as.numeric(ja$data$Y2>median(ja$data$Y2))
error_gmm(do.call(estlatent_gmm,ja),'identity')
ja$gmm_weight<-'identity';jf<-do.call(estlatent_gmm,ja)
close_gmm(jf$score_matrix[,1],jf$score_matrix[,2])
error_gmm(estlatent_gmm('Y1','Z',.5,list(),data=dat,
  propensity_control=nsi_propensity_control()),'requires')
bad<-args;bad$covariates<-'X'
error_gmm(do.call(estlatent_gmm,bad),'every covariate')
bad<-args;bad$control$correction_penalty<-0
error_gmm(do.call(estlatent_gmm,bad),'correction_penalty')

# Public S3 methods, serialization and RNG preservation.
set.seed(782003);rng<-.Random.seed;before<-serialize(fit,NULL);s<-summary(fit)
stopifnot(identical(rng,.Random.seed),identical(before,serialize(fit,NULL)),
  inherits(s,'summary.estlatent_gmm'),nobs(fit)==nrow(dat))
close_gmm(s$coefficients[1,1],coef(fit));close_gmm(s$coefficients[1,2],fit$se)
close_gmm(s$coefficients[1,4],2*pnorm(-abs(fit$estimate/fit$se)))
close_gmm(confint(fit)[1,],fit$estimate+c(-1,1)*qnorm(.975)*fit$se)
stopifnot(any(grepl('second-stage GMM',capture.output(print(s)),fixed=TRUE)))
file<-tempfile(fileext='.rds');saveRDS(fit,file);restored<-readRDS(file);unlink(file)
stopifnot(identical(summary(restored),s))
# Benchmark-only mode remains a well-defined one-moment estimator.
only<-estlatent_gmm('Y1','Z',.5,list(),data=dat,cross_validate=FALSE,
  n_folds=3L,seed=194L)
close_gmm(only$contributions,fit$benchmark_contributions)
close_gmm(only$estimate,fit$benchmark$estimate)
close_gmm(only$se,fit$benchmark$se)
cat('GMM tests: independent scores, exact oracle, covariance, linear bridges, fold isolation and methods passed.\n')
