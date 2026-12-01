# Independent reference: no LatentOutcomes helpers or fitted nuisance objects.
gmm_audit_indicator <- function(x, levels = sort(unique(as.character(x))))
  outer(as.character(x), levels, `==`) * 1
gmm_audit_cells <- function(x, levels = NULL) {
  key <- do.call(paste, c(lapply(x, as.character), sep = '|'))
  if (is.null(levels)) levels <- sort(unique(key))
  gmm_audit_indicator(key, levels)
}
gmm_audit_reference <- function(dat, folds, e = .5, cluster = NULL,
    weight = 'efficient', include_reference = TRUE, categorical = TRUE,
    degree = 2L, instrument_degree = 3L, covariate = FALSE,
    small_sample = TRUE, calibration = 'common') {
  n <- nrow(dat); if (length(e) == 1L) e <- rep(e, n)
  a <- dat$Z / e - (1 - dat$Z) / (1 - e)
  S <- matrix(NA_real_, n, 3, dimnames = list(NULL, c('Y1', 'Y2', 'Y3')))
  model <- vector('list', max(folds))
  for (k in seq_len(max(folds))) {
    tr <- which(folds != k); va <- which(folds == k)
    X <- if (covariate) cbind(1, dat$X) else matrix(1, n, 1)
    mu <- sapply(0:1, function(z) {
      ii <- tr[dat$Z[tr] == z]
      drop(X[va,,drop=FALSE] %*% solve(crossprod(X[ii,,drop=FALSE]),
        crossprod(X[ii,,drop=FALSE],dat$Y1[ii])))
    })
    base <- mu[,2]-mu[,1] + a[va]*(dat$Y1[va]-mu[cbind(seq_along(va),dat$Z[va]+1L)])
    S[va,1] <- base; model[[k]] <- list()
    for (j in c('Y2','Y3')) {
      other <- setdiff(c('Y2','Y3'),j)
      if (categorical) {
        pkey <- if (calibration == 'covariate_dependent')
          paste(dat[[j]], dat$X, sep='|') else as.character(dat[[j]])
        P <- gmm_audit_indicator(pkey, sort(unique(pkey[tr])))
        vars <- c('Z', if(covariate) 'X',other)
        keys <- do.call(paste, c(lapply(dat[vars],as.character),sep='|'))
        B <- gmm_audit_indicator(keys,sort(unique(keys[tr])))
      } else {
        P <- sapply(0:degree,function(d) dat[[j]]^d)
        R <- sapply(0:instrument_degree,function(d) dat[[other]]^d)
        B <- cbind(R*(dat$Z==0),R*(dat$Z==1))
      }
      G <- crossprod(B[tr,,drop=FALSE])/length(tr)
      C <- crossprod(B[tr,,drop=FALSE],P[tr,,drop=FALSE])/length(tr)
      h <- crossprod(B[tr,,drop=FALSE],dat$Y1[tr])/length(tr)
      target <- crossprod(P[tr,,drop=FALSE],a[tr])/length(tr)
      theta <- solve(t(C)%*%solve(G,C),t(C)%*%solve(G,h))
      eta <- solve(G,C)%*%solve(t(C)%*%solve(G,C),target)
      q <- drop(B[va,,drop=FALSE]%*%eta)
      phi <- drop(P[va,,drop=FALSE]%*%theta)
      S[va,j] <- base+(q-a[va])*(dat$Y1[va]-phi)
      model[[k]][[j]] <- list(theta=theta,eta=eta,balance=t(C)%*%eta-target)
    }
  }
  pool <- S[,if(include_reference) 1:3 else 2:3,drop=FALSE]
  centered <- sweep(pool,2,colMeans(pool),'-')
  if (is.null(cluster)) U <- centered else
    U <- t(vapply(split(seq_len(n),as.character(cluster)),function(ii)
      colSums(centered[ii,,drop=FALSE]),numeric(ncol(centered))))
  Omega <- crossprod(U)/n
  raw <- if (weight=='identity') rep(1,ncol(pool)) else drop(solve(Omega,rep(1,ncol(pool))))
  w <- raw/sum(raw)
  est <- sum(colMeans(pool)*w)
  correction <- if(!is.null(cluster)&&small_sample) length(unique(cluster))/(length(unique(cluster))-1) else 1
  variance <- correction*drop(t(w)%*%Omega%*%w)/n
  list(estimate=est,se=sqrt(variance),variance=variance,omega=Omega,
    weights=w,scores=S,pool=pool,models=model)
}
