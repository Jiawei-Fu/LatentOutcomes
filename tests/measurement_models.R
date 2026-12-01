# Independent references for user-specified bridge and CFA measurement models.
library(LatentOutcomes)
mm_helper <- function(name) {
  paths <- c(file.path('helpers',name),file.path('LatentOutcomes/tests/helpers',name),
    file.path('tests/helpers',name))
  source(paths[file.exists(paths)][1L],local=.GlobalEnv)
}
mm_helper('measurement_models_reference.R')
mm_helper('gmm_propensity_reference.R')
mm_close <- function(a,b,tol=2e-7) {
  answer <- all.equal(a,b,tolerance=tol,check.attributes=FALSE)
  if(!isTRUE(answer)) stop(paste(answer,collapse='; '))
}
mm_error <- function(expr,pattern=NULL) {
  result <- tryCatch({force(expr);NULL},error=identity)
  stopifnot(inherits(result,'error'))
  if(!is.null(pattern)) stopifnot(grepl(pattern,conditionMessage(result),ignore.case=TRUE))
}
mm_args <- function(dat) list(outcomes=c('Y1','Y2','Y3'),treatment='Z',
  assignment_prob=.5,instruments=list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),
  data=dat,n_folds=3L,seed=395L,cross_validate=FALSE,
  instrument_basis=list(type='poly',degree=1L),control=list(keep_fits=TRUE))
mm_compare <- function(fit,ref,tol=2e-7) {
  mm_close(fit$estimate,ref$estimate,tol); mm_close(fit$se,ref$se,tol)
  mm_close(vcov(fit)[1L,1L],ref$variance,tol)
  mm_close(fit$score_matrix,ref$scores,tol)
  mm_close(fit$moment_covariance,ref$covariance,tol)
  mm_close(fit$gmm_weights,ref$weights,tol)
  mm_close(fit$bridge_predictions,ref$bridges,tol)
  mm_close(fit$representer_predictions,ref$representers,tol)
  mm_close(fit$propensity_predictions,ref$probability,tol)
}
mm_linear <- list(Y2=function(d,tr)cbind(1,d$Y2),
  Y3=function(d,tr)cbind(1,d$Y3))
dat <- mm_generate(1000L)
args <- mm_args(dat)
# Custom bridge formulas and the former affine mode are no longer public options.
for (model in list(list(Y2=~Y2,Y3=~Y3), list(Y2=~Y2), 3)) {
  bad <- args; bad$measurement_models <- model
  mm_error(do.call(estlatent_gmm,bad),'SEM syntax')
}
for (stage in c('linear','custom')) {
  bad <- args; bad$first_stage <- stage
  mm_error(do.call(estlatent_gmm,bad))
}
# Shared designs for SEM checks retain estimated-probability and cluster coverage.
clustered <- args; clustered$cluster <- rep(seq_len(223L),length.out=nrow(dat))
clustered$fold_id <- (clustered$cluster-1L)%%3L+1L
estimated <- args; estimated$data <- gp_generate(1000L,.3,395003L)
estimated$assignment_prob <- 'estimate'; estimated$covariates <- 'X'
estimated$instruments <- list(Y2=c('Z','X','Y3'),Y3=c('Z','X','Y2'))
estimated$propensity_control <- nsi_propensity_control(penalty_grid=.01,tolerance=1e-11)
propfun <- function(d,tr)gp_logistic(d$X,d$Z,tr)

# The optional CFA branch has a closed-form three-indicator loading oracle:
# lambda2 = Cov(Y2,Y3)/Cov(Y1,Y3), lambda3 = Cov(Y2,Y3)/Cov(Y1,Y2).
# This checks all held-out bridge/representer scores and their complete SE.
if(requireNamespace('lavaan',quietly=TRUE)) {
  sem <- args; sem$measurement_models <- 'eta =~ 1*Y1 + Y2 + Y3'
  sf <- do.call(estlatent_gmm,sem)
  sr <- mm_reference(dat,sf$fold_id,sem=TRUE)
  mm_compare(sf,sr,3e-5)
  # Equivalent labels can fix the scale or constrain a residual covariance to
  # zero. The resulting bridge scores and SEs must agree with the usual CFA.
  constrained <- sem
  constrained$measurement_models <- paste(
    'eta =~ NA*b*Y1 + Y2 + Y3', 'b == 1',
    'Y1 ~~ h*Y2', 'Y2 ~~ g*Y3', 'h == g', 'g == 0', sep = '\n')
  constrained_fit <- do.call(estlatent_gmm, constrained)
  mm_compare(constrained_fit, sr, 3e-5)
  active <- constrained
  active$measurement_models <- sub('g == 0', 'g == .001', active$measurement_models,
    fixed = TRUE)
  mm_error(do.call(estlatent_gmm, active), 'residual covariance conflicts')
  stopifnot(sf$settings$first_stage=='sem',length(sf$measurement_fits)==3L)
  for(k in seq_along(sf$measurement_fits)) {
    mm_close(sf$measurement_fits[[k]]$loadings,sr$loadings[[k]],3e-5)
    mm_close(sf$measurement_fits[[k]]$intercepts,sr$intercepts[[k]],3e-5)
    m <- sf$measurement_fits[[k]]
    mm_close(m$benchmark_intercepts, m$intercepts-m$loadings*m$intercepts['Y1'])
    mm_close(m$benchmark_intercepts['Y1'], 0)
    stopifnot(identical(sort(sf$measurement_fits[[k]]$training_indices),which(sf$fold_id!=k)))
  }
  sc <- sem; sc$cluster <- clustered$cluster; sc$fold_id <- clustered$fold_id
  scf <- do.call(estlatent_gmm,sc)
  mm_compare(scf,mm_reference(dat,scf$fold_id,sem=TRUE,cluster=sc$cluster),3e-5)
  mm_close(confint(scf)[1L,],scf$estimate+c(-1,1)*qt(.975,222)*scf$se)
  se <- estimated; se$measurement_models <- sem$measurement_models
  sef <- do.call(estlatent_gmm,se)
  mm_compare(sef,mm_reference(se$data,sef$fold_id,sem=TRUE,covariate=TRUE,
    instruments=se$instruments,propensity_function=propfun),3e-5)
  changed <- sem; changed$fold_id <- sf$fold_id
  held <- which(sf$fold_id==1L)
  for(j in c('Y1','Y2','Y3')) changed$data[[j]][held] <- changed$data[[j]][held]+.07
  sch <- do.call(estlatent_gmm,changed)
  # lavaan stores elapsed execution times; compare the complete saved model
  # metadata and fitted parameters while excluding only that opaque fit object.
  stable <- function(x)x[setdiff(names(x),'fit')]
  stopifnot(identical(stable(sf$measurement_fits[[1L]]),stable(sch$measurement_fits[[1L]])),
    identical(sf$fold_fits[[1L]],sch$fold_fits[[1L]]),
    identical(lavaan::coef(sf$measurement_fits[[1L]]$fit),
      lavaan::coef(sch$measurement_fits[[1L]]$fit)))

  # Fixed loading and labeled-equality syntax survives unchanged. Its fitted
  # parameters agree with a direct lavaan call on exactly the training rows.
  fixed <- sem; fixed$measurement_models <- 'eta =~ 1*Y1 + .8*Y2 + Y3'
  ff <- do.call(estlatent_gmm,fixed)
  for(k in seq_along(ff$measurement_fits)) {
    tr <- which(ff$fold_id!=k)
    direct <- lavaan::cfa(fixed$measurement_models,data=dat[tr,c('Y1','Y2','Y3')],
      meanstructure=TRUE)
    parameters <- lavaan::parameterEstimates(direct)
    mm_close(ff$measurement_fits[[k]]$loadings,
      parameters$est[parameters$op=='=~'],2e-6)
  }
  equal <- sem; equal$measurement_models <- 'eta =~ 1*Y1 + l*Y2 + l*Y3'
  eqf <- do.call(estlatent_gmm,equal)
  for(m in eqf$measurement_fits) mm_close(m$loadings['Y2'],m$loadings['Y3'])
  # Correlated residuals are allowed only when every chosen W remains valid.
  four <- sem; four$outcomes <- c('Y1','Y2','Y3','Y4')
  # Use a common latent construction, independent of benchmark error.
  set.seed(395005L); latent <- .3*dat$Z+rnorm(nrow(dat)); shared <- rnorm(nrow(dat))
  four$data$Y1 <- latent+rnorm(nrow(dat))
  four$data$Y2 <- .8*latent+.3*shared+rnorm(nrow(dat))
  four$data$Y3 <- 1.3*latent+.3*shared+rnorm(nrow(dat))
  four$data$Y4 <- 1.1*latent+rnorm(nrow(dat))
  four$measurement_models <- 'eta =~ 1*Y1 + Y2 + Y3 + Y4\nY2 ~~ Y3'
  four$instruments <- list(Y2=c('Z','Y4'),Y3=c('Z','Y4'),Y4=c('Z','Y2','Y3'))
  f4 <- do.call(estlatent_gmm,four)
  stopifnot(is.finite(f4$estimate),is.finite(f4$se))
  unsafe <- four; unsafe$instruments$Y2 <- c('Z','Y3','Y4')
  mm_error(do.call(estlatent_gmm,unsafe),'residual|covariance|correlat|instrument')
  for(model in c('eta =~ 1*Y1 + Y2\nf2 =~ Y3',
    'eta =~ 1*Y1 + Y2 + Y3\nY1 ~ Y2','eta =~ 2*Y1 + Y2 + Y3')) {
    bad <- sem; bad$measurement_models <- model
    mm_error(do.call(estlatent_gmm,bad))
  }
  bad <- sem; bad$calibration <- 'covariate_dependent'
  mm_error(do.call(estlatent_gmm,bad),'common')
  bad <- sem; bad$measurement_types <- c(Y2='categorical',Y3='continuous')
  mm_error(do.call(estlatent_gmm,bad),'continuous|numeric|categorical')
  sm <- summary(sf)
  mm_close(sm$coefficients[1L,1L],sf$estimate)
  mm_close(sm$coefficients[1L,2L],sf$se)
}
cat('Measurement-model tests passed: analytic CFA references and removed-interface rejection, score covariance/SE, training isolation, propensities, clusters and validation.\n')
