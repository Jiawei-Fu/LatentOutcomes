# Integration contracts for cross-fitting, inference, interfaces, and failures.
# Source after measurement_bridge.R and fixtures.R, or use run_tests.R.
.mb_test_close <- function(actual, expected, tolerance = 1e-9, label = "") {
  if (!isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                       tolerance = tolerance, check.attributes = FALSE))) {
    stop("Mismatch: ", label, call. = FALSE)
  }
}
.mb_test_error <- function(expr, pattern) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  if (!inherits(err, "error")) stop("Expected an error: ", pattern, call. = FALSE)
  if (!grepl(pattern, conditionMessage(err), ignore.case = TRUE)) {
    stop("Unexpected error: ", conditionMessage(err), call. = FALSE)
  }
  invisible(err)
}

message("Integration: benchmark formula, unequal folds, and non-half assignment")
set.seed(715)
.bdat <- data.frame(Z = stats::rbinom(137L, 1L, .3))
.bdat$Y1 <- 2 + .7 * .bdat$Z + stats::rnorm(nrow(.bdat))
.bfolds <- rep(c("large", "small", "tiny"), times = c(71L, 43L, 23L))
.bfit <- measurement_bridge_ate("Y1", "Z", .3, list(), data = .bdat,
  fold_id = .bfolds, cross_validate = FALSE, conf_level = .9)
.expected <- numeric(nrow(.bdat))
for (.f in unique(.bfolds)) {
  .tr <- .bfolds != .f
  .ev <- !.tr
  .mu0 <- mean(.bdat$Y1[.tr & .bdat$Z == 0L])
  .mu1 <- mean(.bdat$Y1[.tr & .bdat$Z == 1L])
  .a <- .bdat$Z[.ev] / .3 - (1 - .bdat$Z[.ev]) / .7
  .expected[.ev] <- .mu1 - .mu0 + .a *
    (.bdat$Y1[.ev] - ifelse(.bdat$Z[.ev] == 1L, .mu1, .mu0))
}
.mb_test_close(.bfit$contributions, .expected, label = "benchmark contributions")
.mb_test_close(coef(.bfit), mean(.expected), label = "observation-weighted estimate")
.mb_test_close(.bfit$asymptotic_variance,
  mean((.expected - mean(.expected))^2), label = "population-normalized variance")
.mb_test_close(vcov(.bfit), mean((.expected - mean(.expected))^2) / nrow(.bdat),
  label = "variance of estimate")
.mb_test_close(.bfit$se, sqrt(as.numeric(vcov(.bfit))), label = "standard error")
.mb_test_close(.bfit$influence, .expected - mean(.expected), label = "centered influence")
.mb_test_close(confint(.bfit, level = .9), mean(.expected) +
  c(-1, 1) * stats::qnorm(.95) * .bfit$se, label = "normal interval")
stopifnot(nobs(.bfit) == nrow(.bdat), identical(.bfit$population_model, "full_l2"))

message("Integration: categorical fit, category labels, S3, and saved replay")
set.seed(716)
.catdat <- mb_categorical_data(1800L)
.catargs <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = .5, instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"), data = .catdat,
  n_folds = 3L, cross_validate = FALSE, seed = 71L,
  control = measurement_bridge_control(bridge_penalty = 0, correction_penalty = 0,
    failure_action = "error", keep_fits = TRUE))
.catfit <- do.call(measurement_bridge_ate, .catargs)
stopifnot(inherits(.catfit, "measurement_bridge_ate"),
  all(is.finite(.catfit$contributions)), ncol(.catfit$corrections) == 2L)
.mb_test_close(.catfit$contributions, .catfit$benchmark_contributions +
  rowSums(.catfit$corrections), label = "completed contribution")
stopifnot(all(.catfit$diagnostics$folds$status == "ok"))
.labeled <- .catdat
.labeled$Y2 <- factor(ifelse(.labeled$Y2 == 1L, "positive|one", "negative:zero"),
                      levels = c("positive|one", "negative:zero"))
.labeled$Y3 <- factor(ifelse(.labeled$Y3 == 1L, "positive/one", "negative-two"))
.labelargs <- .catargs
.labelargs$data <- .labeled
.labelfit <- do.call(measurement_bridge_ate, .labelargs)
.mb_test_close(.catfit$contributions, .labelfit$contributions, tolerance = 1e-7,
  label = "category recoding invariance")
stopifnot(length(capture.output(print(.catfit))) > 0L,
          length(capture.output(print(summary(.catfit)))) > 0L)
.saved <- tempfile(fileext = ".rds")
saveRDS(.catfit, .saved)
.replayed <- readRDS(.saved)
.mb_test_close(coef(.replayed), coef(.catfit), label = "saved estimate")
.mb_test_close(confint(.replayed), confint(.catfit), label = "saved inference")
unlink(.saved)

message("Integration: aligned vector/data-frame interface and explicit zero correction")
.vectorargs <- .catargs
.vectorargs$data <- NULL
.vectorargs$outcomes <- .catdat[c("Y1", "Y2", "Y3")]
.vectorargs$treatment <- .catdat$Z
.vectorargs$instruments <- list(Y2 = .catdat[c("Z", "Y3")],
                              Y3 = .catdat[c("Z", "Y2")])
.vectorfit <- do.call(measurement_bridge_ate, .vectorargs)
.mb_test_close(.vectorfit$contributions, .catfit$contributions,
               label = "column names and aligned inputs agree")
.zeroargs <- .catargs
.zeroargs$control <- measurement_bridge_control(correction_penalty = Inf)
.zerofit <- do.call(measurement_bridge_ate, .zeroargs)
.mb_test_close(.zerofit$corrections, rep(0, length(.zerofit$corrections)),
               label = "explicit zero corrections")
.mb_test_close(.zerofit$contributions, .zerofit$benchmark_contributions,
               label = "zero-correction benchmark equality")

message("Integration: reproducibility without changing the caller's random stream")
set.seed(717)
.rng_before <- .Random.seed
.repfit <- do.call(measurement_bridge_ate, .catargs)
stopifnot(identical(.Random.seed, .rng_before),
          identical(.repfit$fold_id, .catfit$fold_id))
.mb_test_close(.repfit$contributions, .catfit$contributions, label = "seed replay")

message("Integration: nonlinear category values retain a full categorical span")
set.seed(718)
.three <- mb_three_category_data(2400L)
.threeargs <- .catargs
.threeargs$data <- .three
.threefit <- do.call(measurement_bridge_ate, .threeargs)
stopifnot(all(.threefit$diagnostics$folds$status == "ok"))
for (.ff in .threefit$fold_fits) {
  for (.bridge in .ff$bridges) stopifnot(.bridge$p_basis$info$dimension == 3L)
}

message("Integration: continuous and mixed computational regimes")
set.seed(719)
.contdat <- mb_continuous_data(1200L, nonlinear = TRUE)
.contargs <- list(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  assignment_prob = .5, instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
  data = .contdat, n_folds = 3L, cross_validate = FALSE, seed = 72L,
  bridge_basis = list(type = "bounded_ns", df = 3L),
  instrument_basis = list(type = "bounded_ns", df = 4L),
  control = measurement_bridge_control(bridge_penalty = .001,
    correction_penalty = .05, keep_fits = TRUE, failure_action = "error"))
.contfit <- do.call(measurement_bridge_ate, .contargs)
stopifnot(all(is.finite(.contfit$contributions)), all(.contfit$diagnostics$folds$status == "ok"))
.polyargs <- .contargs
.polyargs$data <- mb_continuous_data(1200L, delta = 0, nonlinear = FALSE)
.polyargs$bridge_basis <- list(type = "poly", degree = 1L)
.polyargs$instrument_basis <- list(type = "poly", degree = 2L)
.polyfit <- do.call(measurement_bridge_ate, .polyargs)
stopifnot(all(is.finite(.polyfit$contributions)), all(.polyfit$diagnostics$folds$status == "ok"))
set.seed(720)
.mixed <- mb_mixed_data(1400L)
.mixedargs <- .contargs
.mixedargs$data <- .mixed
.mixedargs$measurement_types <- c(Y2 = "categorical")
.mixedargs$instruments <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "X4"))
.mixedargs$bridge_basis <- list(Y3 = list(type = "bounded_ns", df = 3L))
.mixedfit <- do.call(measurement_bridge_ate, .mixedargs)
stopifnot(all(is.finite(.mixedfit$contributions)), all(.mixedfit$diagnostics$folds$status == "ok"))
.globalargs <- .mixedargs
.globalargs$instrument_basis <- list(type = "bounded_ns", df = 4L,
  by_variable = list(Y3 = list(df = 3L), X4 = list(df = 5L)))
.globalargs$control$keep_fits <- FALSE
.globalfit <- do.call(measurement_bridge_ate, .globalargs)
stopifnot(is.null(.globalfit$fold_fits), length(.globalfit$basis_metadata) == 3L)
for (.metadata in .globalfit$basis_metadata) {
  stopifnot(.metadata$Y2$instrument$continuous_basis$Y3$dimension == 3L,
            .metadata$Y3$instrument$continuous_basis$X4$dimension == 5L,
            .metadata$Y2$bridge$dimension == 2L,
            .metadata$Y3$bridge$dimension == 3L)
}

message("Integration: outer-held-out outcomes cannot change training fits or CV")
.cvargs <- .contargs
.cvargs$cross_validate <- TRUE
.cvargs$control <- measurement_bridge_control(keep_fits = TRUE, failure_action = "error")
.cvargs$cv_control <- measurement_bridge_cv_control(n_folds = 2L,
  bridge_grid = c(0, .05), correction_grid = c(0, .1), include_zero = TRUE)
.cvargs$fold_id <- rep(1:3, length.out = nrow(.contdat))
.cvfit <- do.call(measurement_bridge_ate, .cvargs)
.perturbed <- .contdat
.ev1 <- .cvargs$fold_id == 1L
.perturbed$Y1[.ev1] <- .perturbed$Y1[.ev1] + 1.25
.perturbed$Y2[.ev1] <- .perturbed$Y2[.ev1] * 1.05
.perturbed$Y3[.ev1] <- .perturbed$Y3[.ev1] - .2
.perturbargs <- .cvargs
.perturbargs$data <- .perturbed
.perturbfit <- do.call(measurement_bridge_ate, .perturbargs)
stopifnot(isTRUE(all.equal(.cvfit$fold_fits[[1L]], .perturbfit$fold_fits[[1L]],
                          check.attributes = TRUE)),
          isTRUE(all.equal(.cvfit$cv[[1L]], .perturbfit$cv[[1L]],
                          check.attributes = TRUE)))
stopifnot(!isTRUE(all.equal(.cvfit$contributions[.ev1], .perturbfit$contributions[.ev1])))
for (.outer in seq_along(.cvfit$cv)) {
  .tuning <- .cvfit$cv[[.outer]]
  for (.inner in seq_along(.tuning$training_indices)) {
    .train <- .tuning$training_indices[[.inner]]
    .valid <- .tuning$validation_indices[[.inner]]
    stopifnot(!length(intersect(.train, .valid)),
              !any(.cvargs$fold_id[.train] == .outer),
              setequal(c(.train, .valid), .tuning$outer_train_indices))
    .metadata <- .tuning$basis_metadata[[.inner]]
    for (.aux in c("Y2", "Y3")) {
      .info <- .metadata[[.aux]]$bridge
      .train_values <- .contdat[[.aux]][.train]
      .mb_test_close(.info$center, mean(.train_values), label = "inner training center")
      .mb_test_close(.info$scale, stats::sd(.train_values), label = "inner training scale")
      stopifnot(.info$training_n == length(.train))
      .bounded <- .5 + atan((.train_values - mean(.train_values)) / stats::sd(.train_values)) / pi
      .mb_test_close(.info$knots,
        stats::quantile(.bounded, seq_len(.info$df - 2L) / (.info$df - 1L)),
        label = "inner training knots")
      .other <- setdiff(c("Y2", "Y3"), .aux)
      .instrument_info <- .metadata[[.aux]]$instrument$continuous_basis[[.other]]
      .mb_test_close(.instrument_info$center, mean(.contdat[[.other]][.train]),
                     label = "inner instrument training center")
    }
  }
  .correction_records <- .tuning$results[.tuning$results$stage == "correction", , drop = FALSE]
  stopifnot(all(is.finite(.correction_records$centered_variance)),
            all(is.finite(.correction_records$mean_correction)))
}

message("Integration: explicit replay of generated fold labels preserves nested tuning")
.fold_replay_args <- .cvargs
.fold_replay_args$fold_id <- NULL
.fold_replay_fit <- do.call(measurement_bridge_ate, .fold_replay_args)
.fold_replay_args$fold_id <- .fold_replay_fit$fold_id
.fold_replay_explicit <- do.call(measurement_bridge_ate, .fold_replay_args)
stopifnot(identical(.fold_replay_explicit$fold_id, .fold_replay_fit$fold_id),
  identical(.fold_replay_explicit$contributions, .fold_replay_fit$contributions),
  identical(.fold_replay_explicit$cv, .fold_replay_fit$cv))

message("Integration: unsupported configurations and invalid input fail clearly")
.badargs <- .contargs
.badargs$instruments <- list(Y2 = "Z", Y3 = c("Z", "Y2"))
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "finite|continuous|identif")
.badargs <- .catargs
.badargs$assignment_prob <- 1
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "prob|between")
.badargs <- .catargs
.badargs$data$Y1[1L] <- NA_real_
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "missing|finite|NA")
.badargs <- .catargs
.badargs$data$Z[1L] <- 2
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "0.*1|binary|treatment")
.badargs <- .catargs
.badargs$instruments$Y2 <- "Y3"
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "treatment|Z|include")
.badargs <- .catargs
.badargs$cross_validate <- TRUE
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "fixed|penalt|conflict")
.badargs <- .catargs
.badargs$fold_id <- rep(1L, nrow(.catdat))
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "fold")
.badargs <- .catargs
.badargs$control <- measurement_bridge_control(failure_action = "benchmark")
.badargs$bridge_basis <- list(Y2 = list(type = "poly", degree = 1L))
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "categor|complete|indicator")
.badargs <- .catargs
.badargs$control <- measurement_bridge_control(failure_action = "benchmark")
.badargs$bridge_basis <- list(unknown_auxiliary = list(type = "poly", degree = 1L))
.mb_test_error(do.call(measurement_bridge_ate, .badargs), "unknown|auxiliary|basis")
.unusedargs <- .catargs
.unusedargs$data$unused_column <- NA_real_
.unusedfit <- do.call(measurement_bridge_ate, .unusedargs)
.mb_test_close(.unusedfit$contributions, .catfit$contributions,
               label = "unused data column does not alter sample")
.mb_test_error(measurement_bridge_ate("Y1", "Z", .5, list(),
  data = data.frame(Y1 = 1:12, Z = rep(0:1, each = 6)),
  fold_id = rep(1:2, each = 6), cross_validate = FALSE), "arm|treatment")

message("Integration: conditioning sets reject benchmark and their own auxiliary")
for (.prohibited in c("Y1", "Y2")) {
  .badargs <- .catargs
  .badargs$instruments$Y2 <- c("Z", "Y3", .prohibited)
  .badargs$control$failure_action <- "benchmark"
  .mb_test_error(do.call(measurement_bridge_ate, .badargs),
    "benchmark|auxiliary|own|exclude|instrument|conditioning")
}

message("Integration: evaluation-only unknown category raises a prediction error")
.unknownargs <- .catargs
.unknownargs$fold_id <- rep(1:3, length.out = nrow(.catdat))
.unknownargs$data$Y2 <- as.character(.catdat$Y2)
.unknownargs$data$Y2[1L] <- "evaluation-only-category"
.unknownargs$control <- measurement_bridge_control(failure_action = "benchmark",
  bridge_penalty = 0, correction_penalty = .01)
.mb_test_error(do.call(measurement_bridge_ate, .unknownargs), "unknown|unseen|prediction|support")

message("Integration: installed namespace works outside the project directory")
.oldwd <- getwd()
tryCatch({
  setwd(tempdir())
  .installed_fit <- do.call(LatentOutcomes::measurement_bridge_ate, .catargs)
  .mb_test_close(.installed_fit$contributions, .catfit$contributions,
    label = "installed package portability")
  stopifnot(identical(environmentName(environment(LatentOutcomes::measurement_bridge_ate)), "LatentOutcomes"))
}, finally = setwd(.oldwd))
message("All integration tests passed.")
