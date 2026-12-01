# Independent raw-coordinate NSI calculation for fixed custom formula spans.
# Uses no LatentOutcomes basis, bridge, correction, prediction or variance code.
nmm_tensor <- function(dat, variables, train, degree = 1L, categorical = character()) {
  out <- matrix(1, nrow(dat), 1L)
  for (name in variables) {
    values <- dat[[name]]
    one <- if (name == 'Z' || name %in% categorical || is.factor(values))
      outer(as.character(values), unique(as.character(values[train])), `==`) * 1 else
      sapply(0:(if (name == 'X') 1L else degree), function(power) values^power)
    out <- do.call(cbind, lapply(seq_len(ncol(one)), function(j) out * one[,j]))
  }
  out
}
nmm_null <- function(M) {
  decomposition <- qr(t(M), tol = 1e-10)
  rank <- decomposition$rank
  Q <- qr.Q(decomposition, complete = TRUE)
  if (rank == ncol(M)) matrix(numeric(), ncol(M), 0L) else
    Q[,seq.int(rank + 1L, ncol(M)),drop=FALSE]
}
nmm_arm_regression <- function(X, response, Z, train) {
  lapply(0:1, function(z) {
    rows <- train[Z[train] == z]
    X %*% solve(crossprod(X[rows,,drop=FALSE]),
      crossprod(X[rows,,drop=FALSE], response[rows,,drop=FALSE]))
  })
}
nmm_reference <- function(dat, folds, p_functions,
    instruments = list(Y2=c('Z','Y3'),Y3=c('Z','Y2')),
    correction_penalty = .025, e = .5, covariate = FALSE,
    mode = 'conditional', cluster = NULL, small_sample = TRUE,
    instrument_degree = 1L, categorical = character(), propensity_function = NULL) {
  n <- nrow(dat); auxiliaries <- names(instruments); K <- max(folds)
  e <- rep_len(e,n); correction_penalty <- rep_len(correction_penalty,K)
  score <- benchmark <- probability <- numeric(n)
  raw <- projected <- weights <- adjustment <- matrix(0,n,length(auxiliaries),
    dimnames=list(NULL,auxiliaries))
  phipred <- matrix(NA_real_,n,length(auxiliaries),dimnames=list(NULL,auxiliaries))
  balances <- vector('list',K)
  X <- if(covariate) cbind(1,dat$X) else matrix(1,n,1L)
  for(k in seq_len(K)) {
    tr <- which(folds!=k); va <- which(folds==k); nt <- length(tr)
    ek <- if(is.null(propensity_function)) e else propensity_function(dat,tr)$probability
    probability[va] <- ek[va]
    a <- dat$Z/ek - (1-dat$Z)/(1-ek)
    mu <- nmm_arm_regression(X,matrix(dat$Y1,ncol=1L),dat$Z,tr)
    mu <- do.call(cbind,mu)
    residual <- a*(dat$Y1-mu[cbind(seq_len(n),dat$Z+1L)])
    bm <- mu[,2]-mu[,1]+residual
    target <- if(mode=='conditional') residual[tr] else bm[tr]-mean(bm[tr])
    benchmark[va] <- bm[va]
    bridge <- lapply(auxiliaries,function(j) {
      P <- p_functions[[j]](dat,tr)
      B <- nmm_tensor(dat,instruments[[j]],tr,instrument_degree,categorical)
      G <- crossprod(B[tr,,drop=FALSE])/nt
      C <- crossprod(B[tr,,drop=FALSE],P[tr,,drop=FALSE])/nt
      h <- crossprod(B[tr,,drop=FALSE],dat$Y1[tr])/nt
      theta <- solve(t(C)%*%solve(G,C),t(C)%*%solve(G,h))
      phi <- drop(P%*%theta); u <- dat$Y1-phi
      N <- nmm_null(t(C)); BN <- B%*%N
      H <- B*u
      D <- matrix(0,n,ncol(B))
      if(mode=='adjustment_only') {
        projection <- nmm_arm_regression(X,H,dat$Z,tr)
        D <- projection[[2L]]-projection[[1L]]
      }
      F <- H-D*(dat$Z-ek)
      list(B=B,N=N,BN=BN,M=t(C),u=u,phi=phi,H=H,D=D,F=F,
        reduced=F%*%N)
    })
    names(bridge) <- auxiliaries
    dimensions <- vapply(bridge,function(b)ncol(b$N),integer(1))
    total <- sum(dimensions); offsets <- c(0L,cumsum(dimensions))
    beta <- lapply(bridge,function(b) rep(0,ncol(b$B)))
    if(total) {
      design <- do.call(cbind,lapply(bridge,function(b)b$reduced[tr,,drop=FALSE]))
      penalty <- matrix(0,total,total)
      for(j in seq_along(bridge)) if(dimensions[j]) {
        idx <- seq.int(offsets[j]+1L,offsets[j+1L])
        penalty[idx,idx] <- crossprod(bridge[[j]]$BN[tr,,drop=FALSE])/nt
      }
      gamma <- solve(crossprod(design)/nt+correction_penalty[k]*penalty,
        -crossprod(design,target)/nt)
      for(j in seq_along(bridge)) if(dimensions[j]) {
        idx <- seq.int(offsets[j]+1L,offsets[j+1L])
        beta[[j]] <- drop(bridge[[j]]$N%*%gamma[idx])
      }
    }
    balances[[k]] <- lapply(seq_along(bridge),function(j)drop(bridge[[j]]$M%*%beta[[j]]))
    for(j in auxiliaries) {
      b <- bridge[[j]]
      phipred[va,j] <- b$phi[va]
      weights[va,j] <- drop(b$B[va,,drop=FALSE]%*%beta[[j]])
      raw[va,j] <- b$u[va]*weights[va,j]
      adjustment[va,j] <- (dat$Z[va]-ek[va])*drop(b$D[va,,drop=FALSE]%*%beta[[j]])
      projected[va,j] <- raw[va,j]-adjustment[va,j]
    }
    score[va] <- benchmark[va]+rowSums(projected[va,,drop=FALSE])
  }
  estimate <- mean(score); influence <- score-estimate
  units <- if(is.null(cluster)) influence else
    vapply(split(influence,as.character(cluster)),sum,numeric(1))
  multiplier <- if(!is.null(cluster)&&small_sample)
    length(unique(cluster))/(length(unique(cluster))-1) else 1
  variance <- multiplier*sum(units^2)/n^2
  list(estimate=estimate,se=sqrt(variance),variance=variance,
    contributions=score,influence=influence,benchmark=benchmark,
    weights=weights,raw_corrections=raw,corrections=projected,
    projection_adjustment=adjustment,bridge_predictions=phipred,
    probability=probability,balances=balances)
}
