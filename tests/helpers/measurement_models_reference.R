# Independent raw-coordinate calculations for user-specified bridge/CFA models.
# No package basis, bridge, representer, score or covariance helpers are used.
mm_tensor <- function(dat, variables, degree = 1L) {
  out <- matrix(1, nrow(dat), 1L)
  for (nm in variables) {
    if (nm == 'Z') out <- cbind(out * (dat[[nm]] == 0), out * (dat[[nm]] == 1))
    else out <- do.call(cbind, lapply(0:(if(nm == 'X') 1L else degree),
      function(power) out * dat[[nm]]^power))
  }
  out
}
mm_reference <- function(dat, folds, p_functions = NULL, sem = FALSE,
    instruments = list(Y2 = c('Z','Y3'), Y3 = c('Z','Y2')),
    e = .5, covariate = FALSE, cluster = NULL, small_sample = TRUE,
    weight = 'efficient', instrument_degree = 1L, propensity_function = NULL) {
  n <- nrow(dat); auxiliaries <- names(instruments)
  e <- rep_len(e, n)
  probability <- numeric(n); propensity_models <- vector('list',max(folds))
  scores <- matrix(NA_real_,n,length(auxiliaries)+1L,
    dimnames=list(NULL,c('Y1',auxiliaries)))
  qpred <- phipred <- matrix(NA_real_,n,length(auxiliaries),
    dimnames=list(NULL,auxiliaries))
  loadings <- intercepts <- vector('list',max(folds))
  for (k in seq_len(max(folds))) {
    tr <- which(folds!=k); va <- which(folds==k)
    ek <- if(is.null(propensity_function)) e else {
      propensity_models[[k]] <- propensity_function(dat,tr)
      propensity_models[[k]]$probability
    }
    probability[va] <- ek[va]
    a <- dat$Z/ek - (1-dat$Z)/(1-ek)
    X <- if(covariate) cbind(1,dat$X) else matrix(1,n,1)
    mu <- sapply(0:1,function(z) {
      ii <- tr[dat$Z[tr]==z]
      drop(X[va,,drop=FALSE] %*% solve(crossprod(X[ii,,drop=FALSE]),
        crossprod(X[ii,,drop=FALSE],dat$Y1[ii])))
    })
    base <- mu[,2]-mu[,1] + a[va]*(dat$Y1[va]-mu[cbind(seq_along(va),dat$Z[va]+1L)])
    scores[va,1L] <- base
    if(sem) {
      stopifnot(identical(auxiliaries,c('Y2','Y3')))
      S <- cov(dat[tr,c('Y1','Y2','Y3')])
      loadings[[k]] <- c(Y1=1,Y2=S[2,3]/S[1,3],Y3=S[2,3]/S[1,2])
      intercepts[[k]] <- colMeans(dat[tr,c('Y1','Y2','Y3')])
    }
    for(j in auxiliaries) {
      P <- if(sem) cbind(1,dat[[j]]) else p_functions[[j]](dat,tr)
      B <- mm_tensor(dat,instruments[[j]],instrument_degree)
      G <- crossprod(B[tr,,drop=FALSE])/length(tr)
      C <- crossprod(B[tr,,drop=FALSE],P[tr,,drop=FALSE])/length(tr)
      target <- crossprod(P[tr,,drop=FALSE],a[tr])/length(tr)
      normal <- t(C)%*%solve(G,C)
      if(sem) theta <- c(intercepts[[k]][1L]-intercepts[[k]][j]/loadings[[k]][j],
        1/loadings[[k]][j]) else {
        h <- crossprod(B[tr,,drop=FALSE],dat$Y1[tr])/length(tr)
        theta <- solve(normal,t(C)%*%solve(G,h))
      }
      representer <- solve(G,C)%*%solve(normal,target)
      q <- drop(B[va,,drop=FALSE]%*%representer)
      phi <- drop(P[va,,drop=FALSE]%*%theta)
      scores[va,j] <- base+(q-a[va])*(dat$Y1[va]-phi)
      qpred[va,j] <- q; phipred[va,j] <- phi
    }
  }
  centered <- sweep(scores,2L,colMeans(scores),'-')
  independent <- if(is.null(cluster)) centered else
    t(vapply(split(seq_len(n),as.character(cluster)), function(ii)
      colSums(centered[ii,,drop=FALSE]),numeric(ncol(centered))))
  omega <- crossprod(independent)/n
  raw <- if(weight=='identity') rep(1,ncol(scores)) else solve(omega,rep(1,ncol(scores)))
  weights <- drop(raw/sum(raw))
  estimate <- sum(colMeans(scores)*weights)
  correction <- if(!is.null(cluster)&&small_sample) length(unique(cluster))/(length(unique(cluster))-1) else 1
  variance <- correction*drop(t(weights)%*%omega%*%weights)/n
  list(estimate=estimate,se=sqrt(variance),variance=variance,scores=scores,
    covariance=omega,weights=weights,representers=qpred,bridges=phipred,
    loadings=loadings,intercepts=intercepts,probability=probability,
    propensity_models=propensity_models)
}
mm_generate <- function(n=800L,effect=.3,seed=395001L) {
  set.seed(seed)
  Z <- rbinom(n,1,.5); X <- runif(n,-1,1)
  latent <- effect*Z + .4*X + rnorm(n)
  data.frame(Y1=latent+rnorm(n),Y2=.5+.8*latent+rnorm(n),
    Y3=-1+1.3*latent+rnorm(n),Z=Z,X=X)
}
