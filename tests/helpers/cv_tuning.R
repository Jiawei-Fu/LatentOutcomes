# Basis/regularization selection is an inferentially important training step.
# Independently reconstruct its validation loss and verify fold isolation.
message("Basis CV: loss identities and negative unbiased moment estimates")
.B <- cbind(c(1,2,-1,3),c(0,1,2,-1))
.res <- c(1,-2,3,.5); .G <- matrix(c(2,.3,.3,1.5),2)
.kernel <- (.B %*% solve(.G,t(.B))) * outer(.res,.res)
.u <- (sum(.kernel)-sum(diag(.kernel)))/(nrow(.B)*(nrow(.B)-1))
.moment <- sum(.kernel)/nrow(.B)^2
.mb_test_close(.mb_cv_moment_loss(.B,.res,chol(.G),"u_statistic")$value,.u,
  label="U statistic equals direct sum over distinct validation pairs")
.mb_test_close(.mb_cv_moment_loss(.B,.res,chol(.G),"moment")$value,.moment,
  label="shared-metric squared moment")
.perm <- c(3,1,4,2)
.mb_test_close(.mb_cv_moment_loss(.B[.perm,],.res[.perm],chol(.G),"u_statistic")$value,.u,
  label="validation row permutation")
.mb_test_close(.mb_cv_moment_loss(matrix(1,2,1),c(1,-1),matrix(1),"u_statistic")$value,-1,
  label="negative U statistic retained")
.mb_test_error(.mb_cv_moment_loss(matrix(1),1,matrix(1),"u_statistic"),"two|2|at least")

message("Basis CV: explicit configuration validation")
.grid <- list(
  linear=list(bridge_basis=list(type="poly",degree=1L),instrument_basis=list(type="poly",degree=1L)),
  spline=list(bridge_basis=list(type="bounded_ns",df=3L),instrument_basis=list(type="bounded_ns",df=4L)))
.critic <- list(type="bounded_ns",df=5L)
.mb_test_error(measurement_bridge_cv_control(basis_grid=.grid),"validation_instrument_basis")
.mb_test_error(measurement_bridge_cv_control(bridge_loss="u_statistic"),"validation_instrument_basis")
.mb_test_error(measurement_bridge_cv_control(basis_grid=list(),validation_instrument_basis=.critic),"grid|empty|nonempty")
.badgrid <- .grid;names(.badgrid) <- c("same","same")
.mb_test_error(measurement_bridge_cv_control(basis_grid=.badgrid,validation_instrument_basis=.critic),"name|duplicate|unique")
.cartesian <- measurement_bridge_basis_grid(bridge_df=c(3L,4L),instrument_df=c(4L,6L),include_linear=TRUE)
stopifnot(length(.cartesian)==5L,!anyDuplicated(names(.cartesian)))

set.seed(81601)
.cvdata <- mb_continuous_data(360L,nonlinear=FALSE)
.searchargs <- list(outcomes=c("Y1","Y2","Y3"),treatment="Z",assignment_prob=.5,
  instruments=list(Y2=c("Z","Y3"),Y3=c("Z","Y2")),data=.cvdata,
  fold_id=rep(1:3,length.out=nrow(.cvdata)),seed=81602L,
  control=measurement_bridge_control(keep_fits=TRUE,failure_action="error"))
.badargs <- .searchargs
.badargs$control$failure_action <- "benchmark"
.badgrid <- .grid;.badgrid$spline$bridge_basis$df <- 0L
.badargs$cv_control <- measurement_bridge_cv_control(basis_grid=.badgrid,validation_instrument_basis=.critic)
.mb_test_error(do.call(measurement_bridge_ate,.badargs),"df|integer|basis")
.badgrid <- .grid;.badgrid$linear$instrument_basis$variable_types <- c(Y3="categorical")
.mb_test_error({
  .badargs$cv_control <- measurement_bridge_cv_control(basis_grid=.badgrid,validation_instrument_basis=.critic)
  do.call(measurement_bridge_ate,.badargs)
},"variable_types")

message("Basis CV: both losses, independent metric reconstruction, selected refit")
for(.loss in c("moment","u_statistic")) {
  .searchargs$cv_control <- measurement_bridge_cv_control(n_folds=2L,
    bridge_grid=c(0,.1),correction_grid=c(0,.1),basis_grid=.grid,
    validation_instrument_basis=.critic,bridge_loss=.loss,include_zero=FALSE)
  .searchfit <- do.call(measurement_bridge_ate,.searchargs)
  stopifnot(all(.searchfit$diagnostics$folds$status=="ok"))
  for(.k in seq_along(.searchfit$cv)) {
    .t <- .searchfit$cv[[.k]]
    for(.j in c("Y2","Y3")) {
      .chosen <- .t$selected$basis_candidate_names[[.j]]
      .expected <- if(.chosen=="linear")2L else 3L
      stopifnot(.searchfit$basis_metadata[[.k]][[.j]]$bridge$dimension==.expected)
      .candidate <- .t$selected$bridge_candidate_ids[[.j]]
      .r <- .t$results[.t$results$stage=="bridge" & .t$results$bridge==.j & .t$results$candidate==.candidate,]
      stopifnot(nrow(.r)==2L,all(.r$status=="ok"))
    }
    for(.h in seq_along(.t$training_indices)) {
      .tr <- .t$training_indices[[.h]];.va <- .t$validation_indices[[.h]]
      stopifnot(!length(intersect(.tr,.va)),all(.searchfit$fold_id[.tr]!=.k),
        all(.searchfit$fold_id[.va]!=.k))
      for(.j in c("Y2","Y3")) {
        .meta <- .t$validation_metadata[[.h]][[.j]]
        .W <- .cvdata[c("Z",if(.j=="Y2")"Y3"else"Y2")]
        .Ctrain <- .mb_instrument_predict(.meta$basis,.W[.tr,,drop=FALSE])
        .Gmanual <- crossprod(.Ctrain)/length(.tr)+diag(1e-8,ncol(.Ctrain))
        .mb_test_close(.meta$gram,.Gmanual,label="common critic metric learned only on inner training")
        stopifnot(identical(.meta$training_indices,.tr),identical(.meta$validation_indices,.va))
      }
    }
  }
  # Independently solve one bridge using dense normal equations, then evaluate
  # its CV risk by a pairwise validation kernel, not the new loss helper.
  .t <- .searchfit$cv[[1L]];.tr <- .t$training_indices[[1L]];.va <- .t$validation_indices[[1L]]
  .d <- .mb_input(c("Y1","Y2","Y3"),"Z",.searchargs$instruments,.cvdata,NULL,NULL)
  .prepared <- .mb_prepare(.d,.tr,.grid$linear$bridge_basis,.grid$linear$instrument_basis,.searchargs$control)$Y2
  .P <- .prepared$p_basis$X;.B <- .prepared$b_basis$X
  .C <- crossprod(.B,.P)/length(.tr);.gb <- crossprod(.B)/length(.tr)
  .g <- crossprod(.B,.cvdata$Y1[.tr])/length(.tr)
  .theta <- solve(crossprod(.C,solve(.gb,.C)),crossprod(.C,solve(.gb,.g)))
  .pv <- .mb_basis_predict(.prepared$p_basis,.cvdata$Y2[.va])
  .res <- .cvdata$Y1[.va]-drop(.pv%*%.theta)
  .meta <- .t$validation_metadata[[1L]]$Y2
  .crit <- .mb_instrument_predict(.meta$basis,.cvdata[.va,c("Z","Y3")])
  .kernel <- (.crit%*%solve(.meta$gram,t(.crit)))*outer(.res,.res)
  .manual <- if(.loss=="moment")sum(.kernel)/length(.va)^2 else
    (sum(.kernel)-sum(diag(.kernel)))/(length(.va)*(length(.va)-1))
  .record <- .t$results[.t$results$stage=="bridge" & .t$results$bridge=="Y2" &
    .t$results$inner_fold==1L & .t$results$basis_name=="linear" & .t$results$multiplier==0,]
  stopifnot(nrow(.record)==1L)
  .mb_test_close(.record$loss,.manual,tolerance=1e-8,label="independent candidate loss reconstruction")
}

message("Basis CV: outer held-out observations cannot affect selection")
.altered <- .cvdata;.at <- .searchargs$fold_id==1L
.altered$Y1[.at] <- .altered$Y1[.at]+.3
.altered$Y2[.at] <- .altered$Y2[.at]*1.1
.altered$Y3[.at] <- .altered$Y3[.at]-.2
.changedargs <- .searchargs;.changedargs$data <- .altered
.changed <- do.call(measurement_bridge_ate,.changedargs)
stopifnot(isTRUE(all.equal(.changed$cv[[1L]],.searchfit$cv[[1L]])),
  isTRUE(all.equal(.changed$fold_fits[[1L]],.searchfit$fold_fits[[1L]])))

message("Basis CV: categorical saturation in mixed and finite data")
set.seed(81603)
.mixedsearch <- .searchargs;.mixedsearch$data <- mb_mixed_data(600L)
.mixedsearch$measurement_types <- c(Y2 = "categorical")
.mixedsearch$fold_id <- rep(1:3,length.out=600L)
.mixedsearch$instruments <- list(Y2=c("Z","Y3"),Y3=c("Z","X4"))
.mixedfit <- do.call(measurement_bridge_ate,.mixedsearch)
for(.t in .mixedfit$cv) {
  stopifnot(.t$selected$bridge_multipliers[["Y2"]]==0,
    .t$selected_basis$bridge_basis$Y2$type=="categorical")
}
.badmixed <- .mixedsearch
.namedbad <- list(bad=list(bridge_basis=list(Y2=list(type="poly",degree=1L))))
.mb_test_error({
  .badmixed$cv_control <- measurement_bridge_cv_control(basis_grid=.namedbad,validation_instrument_basis=.critic)
  do.call(measurement_bridge_ate,.badmixed)
},"categorical|category")

message("Basis CV: saved tuning summaries and outer-refit failure audit")
.selection <- measurement_bridge_tuning(.searchfit)
stopifnot(nrow(.selection)==6L,all(.selection$status=="ok"),
  all(.selection$basis_name %in% names(.grid)),
  all(.selection$bridge_columns %in% c(2L,3L)),
  all(.selection$bridge_loss=="u_statistic"))
.saved <- tempfile(fileext=".rds");saveRDS(.searchfit,.saved)
stopifnot(identical(.selection,measurement_bridge_tuning(readRDS(.saved))))
unlink(.saved)
.refitargs <- .searchargs
.refitargs$data <- .cvdata[1:240,]
.refitargs$fold_id <- rep(1:3,length.out=240L)
.refitargs$control <- measurement_bridge_control(keep_fits=TRUE,failure_action="benchmark")
.refitargs$cv_control <- measurement_bridge_cv_control(n_folds=2L,bridge_grid=0,
  correction_grid=0,include_zero=FALSE,validation_instrument_basis=.critic,
  basis_grid=list(growing=list(
    bridge_basis=list(type="poly",degree=function(n)if(n>=150)5L else 1L),
    instrument_basis=list(type="poly",degree=1L))))
.refitfail <- suppressWarnings(do.call(measurement_bridge_ate,.refitargs))
stopifnot(all(.refitfail$diagnostics$folds$status=="benchmark_fallback"))
for(.t in .refitfail$cv) {
  stopifnot(nrow(.t$results)>0L,all(.t$results$status=="ok"),
    .t$refit_status=="failed",nzchar(.t$refit_error),
    all(.t$selected$basis_candidate_names=="growing"),
    all(.t$penalties$bridge==0))
}
stopifnot(nrow(measurement_bridge_tuning(.refitfail))==6L)

message("Basis CV: per-bridge candidate failures and all-invalid fallback")
.isolatedargs <- .searchargs
.invalidbasis <- list(type="poly",degree=5L)
.linear <- list(type="poly",degree=1L)
.separategrid <- list(
  for_Y2=list(bridge_basis=list(Y2=.linear,Y3=.invalidbasis),instrument_basis=.linear),
  for_Y3=list(bridge_basis=list(Y2=.invalidbasis,Y3=.linear),instrument_basis=.linear))
.isolatedargs$cv_control <- measurement_bridge_cv_control(n_folds=2L,bridge_grid=0,
  correction_grid=0,include_zero=FALSE,basis_grid=.separategrid,
  validation_instrument_basis=.critic,bridge_loss="u_statistic")
.isolated <- do.call(measurement_bridge_ate,.isolatedargs)
for(.t in .isolated$cv) {
  stopifnot(identical(unname(.t$selected$basis_candidate_names),c("for_Y2","for_Y3")),
    sum(.t$results$status=="failed")==4L,
    all(nzchar(.t$results$error[.t$results$status=="failed"])))
}
stopifnot(all(measurement_bridge_tuning(.isolated)$bridge_columns==2L))
.isolatedargs$cv_control$basis_grid <- list(invalid=list(bridge_basis=.invalidbasis,instrument_basis=.linear))
.isolatedargs$control <- measurement_bridge_control(failure_action="benchmark")
.allinvalid <- suppressWarnings(do.call(measurement_bridge_ate,.isolatedargs))
stopifnot(all(.allinvalid$diagnostics$folds$status=="benchmark_fallback"))
for(.t in .allinvalid$cv)stopifnot(nrow(.t$results)>0L,all(.t$results$status=="failed"))

message("Basis CV: common continuous grid leaves finite categorical bases full")
set.seed(81604)
.finiteargs <- .searchargs;.finiteargs$data <- mb_categorical_data(600L)
.finiteargs$measurement_types <- c(Y2="categorical",Y3="categorical")
.finiteargs$fold_id <- rep(1:3,length.out=600L)
.finitefit <- do.call(measurement_bridge_ate,.finiteargs)
for(.t in .finitefit$cv)stopifnot(all(.t$selected$bridge_multipliers==0))
.finite_summary <- measurement_bridge_tuning(.finitefit)
stopifnot(all(.finite_summary$bridge_columns[.finite_summary$status=="ok"]==2L))
message("Basis CV tests passed")
