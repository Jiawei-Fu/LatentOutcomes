# Independent NSI checks using fixed nonparametric sieve approximations.
library(LatentOutcomes)
nmm_helper <- function(name) {
  paths <- c(file.path('helpers',name),file.path('LatentOutcomes/tests/helpers',name),
    file.path('tests/helpers',name))
  source(paths[file.exists(paths)][1L],local=.GlobalEnv)
}
nmm_helper('measurement_models_reference.R')
nmm_helper('gmm_propensity_reference.R')
nmm_helper('nsi_measurement_models_reference.R')
nmm_close <- function(x,y,tol=2e-8) {
  answer <- all.equal(x,y,tolerance=tol,check.attributes=FALSE)
  if(!isTRUE(answer)) stop(paste(answer,collapse='; '))
}
nmm_error <- function(expr,pattern=NULL) {
  result <- tryCatch({force(expr);NULL},error=identity)
  stopifnot(inherits(result,'error'))
  if(!is.null(pattern)) stopifnot(grepl(pattern,conditionMessage(result),ignore.case=TRUE))
}
nmm_compare <- function(fit,reference,tol=2e-8) {
  for(name in c('estimate','se','contributions','influence','weights',
      'corrections','raw_corrections','projection_adjustment'))
    nmm_close(fit[[name]],reference[[name]],tol)
  nmm_close(vcov(fit)[1L,1L],reference$variance,tol)
  nmm_close(fit$benchmark_contributions,reference$benchmark,tol)
  probability <- if(is.null(fit$propensity_predictions)) fit$settings$assignment_prob else
    fit$propensity_predictions
  nmm_close(rep_len(probability,fit$n),reference$probability,tol)
  stopifnot(all(fit$diagnostics$folds$status=='ok'),
    max(abs(unlist(reference$balances)))<1e-8)
  nmm_close(summary(fit)$coefficients[1L,1:2],c(fit$estimate,fit$se),tol)
}
dat <- mm_generate(1000L,seed=591103L)
args <- list(outcomes=c('Y1','Y2','Y3'),treatment='Z',assignment_prob=.5,
  instruments=list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),data=dat,
  instrument_basis=list(type='poly',degree=1L),cross_validate=FALSE,
  n_folds=3L,seed=193L,
  control=list(bridge_penalty=0,correction_penalty=.025,keep_fits=TRUE,failure_action='error'),
  bridge_basis=list(type='poly',degree=1L))
linear_p <- list(Y2=function(d,tr)cbind(1,d$Y2),Y3=function(d,tr)cbind(1,d$Y3))
args$covariates <- 'X'
args$instruments <- list(Y2=c('Z','X','Y3'),Y3=c('Z','X','Y2'))
fit <- do.call(estlatent_nsi,args)
nmm_compare(fit,nmm_reference(dat,fit$fold_id,linear_p,
  instruments=args$instruments,covariate=TRUE))
stopifnot(fit$settings$first_stage=='nonparametric')

# Covariate-dependent sieves use tensor-product calibration features.
dependent <- args; dependent$covariates <- 'X'
dependent$calibration <- 'covariate_dependent'
dependent$instruments <- list(Y2=c('Z','X','Y3'),Y3=c('Z','X','Y2'))
dependent$calibration_basis <- list(type='poly',degree=1L)
df <- do.call(estlatent_nsi,dependent)
dependent_p <- list(Y2=function(d,tr)cbind(1,d$Y2,d$X,d$Y2*d$X),
  Y3=function(d,tr)cbind(1,d$Y3,d$X,d$Y3*d$X))
nmm_compare(df,nmm_reference(dat,df$fold_id,dependent_p,
  instruments=dependent$instruments,covariate=TRUE),2e-7)

# Adjustment-only uses projected residual features and the full centered target.
adjusted <- args; adjusted$bridge_mode <- 'adjustment_only'
adjusted$instruments <- list(Y2=c('Z','Y3'),Y3=c('Z','Y2'))
af <- do.call(estlatent_nsi,adjusted)
nmm_compare(af,nmm_reference(dat,af$fold_id,linear_p,
  covariate=TRUE,mode='adjustment_only'),2e-7)
stopifnot(max(abs(af$projection_adjustment))>1e-4)

# Estimated propensities: complete independent logistic, NSI and variance calculation.
estimated <- args; estimated$covariates <- 'X'; estimated$assignment_prob <- 'estimate'
estimated$instruments <- dependent$instruments
estimated$propensity_control <- nsi_propensity_control(
  basis_grid=list(linear=list(type='poly',degree=1L)),penalty_grid=.01)
ef <- do.call(estlatent_nsi,estimated)
pref <- function(d,tr) gp_logistic(d$X,d$Z,tr,multiplier=.01)
nmm_compare(ef,nmm_reference(dat,ef$fold_id,linear_p,
  instruments=estimated$instruments,covariate=TRUE,propensity_function=pref),2e-7)

# Unequal-size clusters retain CR1 and Student-t inference.
clustered <- estimated
clustered$cluster <- rep(seq_len(400L),length.out=nrow(dat))
cl <- do.call(estlatent_nsi,clustered)
nmm_compare(cl,nmm_reference(dat,cl$fold_id,linear_p,
  instruments=estimated$instruments,covariate=TRUE,propensity_function=pref,
  cluster=clustered$cluster),2e-7)
nmm_close(confint(cl)[1,],cl$estimate+c(-1,1)*qt(.975,399)*cl$se)
stopifnot(all(vapply(split(cl$fold_id,clustered$cluster),function(x)length(unique(x)),integer(1))==1L))
clustered$small_sample <- FALSE
cl0 <- do.call(estlatent_nsi,clustered)
nmm_close(cl0$se,cl$se*sqrt(399/400))


# Altering one held-out fold cannot change that fold's nuisance fit.
changed <- args; changed$fold_id <- fit$fold_id
held <- which(fit$fold_id==1L)
changed$data$Y1[held] <- changed$data$Y1[held]+.1
changed$data$Y2[held] <- changed$data$Y2[held]-.1
changed_fit <- do.call(estlatent_nsi,changed)
stopifnot(identical(fit$fold_fits[[1]],changed_fit$fold_fits[[1]]))

# Removed first-stage APIs cannot silently select a different model.
for(stage in c('nonparametric','linear','custom','sem'))
  nmm_error(do.call(estlatent_nsi,c(args,list(first_stage=stage))),'unused argument')
for(model in list(list(Y2=~Y2,Y3=~Y3),'eta =~ 1*Y1 + Y2 + Y3'))
  nmm_error(do.call(estlatent_nsi,c(args,list(measurement_models=model))),'unused argument')
stopifnot(!any(c('first_stage','measurement_models') %in% names(formals(estlatent_nsi))),
  identical(nsi,estlatent_nsi))
cat('Nonparametric NSI: independent IV/null-space scores, calibration, estimated assignment, clusters and removed APIs passed.\n')
