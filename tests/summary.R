# Public summary output agrees with analytic iid and clustered inference.
library(LatentOutcomes)
close_summary <- function(x, y) {
  stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y),
                            tolerance = 1e-12, check.attributes = FALSE)))
}

set.seed(20261130)
dat <- data.frame(Z = rep(0:1, each = 120L),
  Y1 = rep(c(0, .4), each = 120L) + rnorm(240L),
  X = rnorm(240L), cluster = rep(seq_len(80L), each = 3L))
fit <- estlatent_nsi("Y1", "Z", .5, list(), data = dat,
  cross_validate = FALSE, conf_level = .90, n_folds = 3L, seed = 29L)
before <- serialize(fit, NULL)
rng_before <- .Random.seed
s <- summary(fit)
stopifnot(inherits(s, "summary.nsi"), identical(before, serialize(fit, NULL)),
  identical(rng_before, .Random.seed), identical(s$conf_level, .90),
  identical(s$n_folds, 3L), identical(s$n, nrow(dat)))
close_summary(s$coefficients[1L, 1L], coef(fit))
close_summary(s$coefficients[1L, 2L], sqrt(vcov(fit)[1L, 1L]))
close_summary(s$coefficients[1L, 3L], fit$estimate / fit$se)
close_summary(s$coefficients[1L, 4L], 2 * pnorm(-abs(fit$estimate / fit$se)))
close_summary(s$conf_int, fit$estimate + c(-1, 1) * qnorm(.95) * fit$se)
close_summary(s$conf_int, confint(fit))
stopifnot(nobs(fit) == 240L)

# A failed fixed bridge has fold diagnostics but no tuning results.
fixed_data <- transform(dat, Y2 = 1)
fixed_fallback <- suppressWarnings(estlatent_nsi(c("Y1", "Y2"), "Z", .5,
  list(Y2 = c("Z", "X")), data = fixed_data, n_folds = 3L,
  cross_validate = FALSE, seed = 442L))
stopifnot(all(fixed_fallback$diagnostics$folds$status == "benchmark_fallback"),
  all(nzchar(fixed_fallback$diagnostics$folds$reason)),
  identical(nsi_tuning(fixed_fallback), data.frame()))

printed <- capture.output(print(s))
stopifnot(any(grepl("90% confidence interval", printed, fixed = TRUE)),
  any(grepl("standard normal", printed, fixed = TRUE)),
  any(grepl("Benchmark estimate:", printed, fixed = TRUE)),
  any(grepl("SE:", printed, fixed = TRUE)))
invisible_output <- capture.output(invisible_return <- withVisible(print(s)))
stopifnot(!invisible_return$visible, identical(invisible_return$value, s))

clustered <- estlatent_nsi("Y1", "Z", .5, list(), data = dat, covariates = "X",
  cluster = "cluster", cross_validate = FALSE, conf_level = .90,
  n_folds = 3L, seed = 29L)
sc <- summary(clustered)
stopifnot(sc$df == 79L, sc$n_clusters == 80L,
  identical(colnames(sc$coefficients)[3L], "t value"))
close_summary(sc$coefficients[1L, 4L],
  2 * pt(-abs(clustered$estimate / clustered$se), df = 79L))
close_summary(sc$conf_int, clustered$estimate + c(-1, 1) * qt(.95, 79L) * clustered$se)
close_summary(sc$conf_int, confint(clustered))
printed <- capture.output(print(sc))
stopifnot(any(grepl("Student t (df = 79)", printed, fixed = TRUE)),
  any(grepl("Clusters: 80", printed, fixed = TRUE)))

# Low-level estimator classes continue to expose summary() and coefficient tables.
raw <- measurement_bridge_ate("Y1", "Z", .5, list(), data = dat,
  cross_validate = FALSE, n_folds = 3L, seed = 29L)
rawx <- measurement_bridge_covariate_ate("Y1", "Z", .5, list(),
  data = dat, covariates = "X", cross_validate = FALSE, n_folds = 3L, seed = 29L)
for (object in list(raw, rawx)) {
  tab <- summary(object)$coefficients
  stopifnot(is.matrix(tab), identical(dim(tab), c(1L, 4L)))
  close_summary(tab[1L, 1L], coef(object))
  close_summary(tab[1L, 2L], sqrt(vcov(object)[1L, 1L]))
  stopifnot(length(capture.output(print(summary(object)))) > 0L)
}

# Saved fits and saved summaries retain their results and methods.
path <- tempfile(fileext = ".rds")
saveRDS(list(fit = clustered, summary = sc), path)
restored <- readRDS(path); unlink(path)
stopifnot(identical(summary(restored$fit), sc),
  identical(capture.output(print(restored$summary)), capture.output(print(sc))))
older <- sc; older$conf_level <- older$n_folds <- NULL
stopifnot(any(grepl("Confidence interval", capture.output(print(older)), fixed = TRUE)))
cat("Summary methods: normal/t inference, confidence intervals, benchmarks, and serialization passed.\n")
