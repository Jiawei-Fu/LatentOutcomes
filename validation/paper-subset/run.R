# Reproduce a prespecified subset of Table 3 and Appendix Table A.2 using the
# INSTALLED package only. No research estimator or generator scripts are sourced.
args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default) {
  x <- args[startsWith(args, paste0("--", name, "="))]
  if (length(x)) sub(paste0("^--", name, "="), "", x[[1L]]) else default
}
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
here <- dirname(normalizePath(script[[1L]], mustWork = TRUE))
library_path <- option("library", "")
if (nzchar(library_path)) .libPaths(c(library_path, .libPaths()))
library(LatentOutcomes)
reps <- as.integer(option("reps", "100"))
cores <- as.integer(option("cores", "4"))
stopifnot(length(reps) == 1L, !is.na(reps), reps >= 1L, reps <= 100L,
          length(cores) == 1L, !is.na(cores), cores >= 1L)
reference <- read.csv(file.path(here, "reference.csv"), stringsAsFactors = FALSE)
plan <- reference[reference$method == "bridge" & reference$repetition <= reps,
  c("experiment", "cell_id", "n", "theta", "repetition", "data_seed", "fold_seed")]
rownames(plan) <- NULL
namespace_files <- list.files(system.file(package = "LatentOutcomes"), recursive = TRUE,
                             full.names = TRUE)
namespace_files <- namespace_files[!file.info(namespace_files)$isdir]
signature <- list(package = as.character(packageVersion("LatentOutcomes")),
  installed = tools::md5sum(namespace_files),
  script = unname(tools::md5sum(script[[1L]])),
  reference = unname(tools::md5sum(file.path(here, "reference.csv"))))
saveRDS(list(plan = plan, signature = signature, session = sessionInfo(),
  rng = RNGkind(), interpretation = "First published replications, not a fresh independent Monte Carlo experiment."),
  file.path(here, "results", "manifest.rds"))
write.csv(plan, file.path(here, "results", "plan.csv"), row.names = FALSE)

fit_paper <- function(job) {
  categorical <- job$experiment == "discrete5"
  dat <- simulate_nsi(job$n, effect = job$theta,
    design = if (categorical) "categorical" else "continuous", seed = job$data_seed)
  regression <- nsi_regression_control(n_folds = 3L,
    basis_grid = if (categorical) list(cells = list(type = "categorical")) else
      list(linear = list(type = "poly", degree = 1L)), penalty_grid = 0)
  grid <- if (categorical) NULL else list(
    linear = list(bridge_basis = list(type = "poly", degree = 1L),
                  instrument_basis = list(type = "poly", degree = 1L)),
    quadratic = list(bridge_basis = list(type = "poly", degree = 2L),
                     instrument_basis = list(type = "poly", degree = 2L)),
    natural4 = list(bridge_basis = list(type = "ns", df = 4L),
                    instrument_basis = list(type = "ns", df = 4L)))
  support <- if (!categorical) list() else list(
    levels = list(Y1 = (0:4) / 4, Y2 = 0:4, Y3 = 0:4),
    instruments = list(Y2 = expand.grid(Z = 0:1, Y3 = 0:4),
                       Y3 = expand.grid(Z = 0:1, Y2 = 0:4)))
  estlatent_nsi(outcomes = c("Y1", "Y2", "Y3"), treatment = "Z", assignment_prob = .5,
    instruments = list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2")),
    data = dat, covariates = "X",
    measurement_types = c(Y2 = if (categorical) "categorical" else "continuous",
                           Y3 = if (categorical) "categorical" else "continuous"),
    covariate_types = c(X = if (categorical) "categorical" else "continuous"),
    bridge_mode = "adjustment_only", calibration = "common",
    n_folds = 5L, seed = job$fold_seed, cross_validate = TRUE,
    cv_control = nsi_covariate_cv_control(n_folds = 3L,
      bridge_grid = if (categorical) 0 else c(0, .01, .1, 1),
      correction_grid = c(0, .01, .1, 1), include_zero = TRUE,
      validation_ridge = 1e-8, bridge_loss = "u_statistic", basis_grid = grid,
      validation_instrument_basis = list(type = "bounded_ns", df = 8L)),
    regression_control = regression, projection_control = regression,
    control = nsi_control(failure_action = "benchmark", support = support,
                          keep_fits = job$repetition == 1L))
}

run_one <- function(i) {
  job <- plan[i, , drop = FALSE]
  rownames(job) <- NULL
  key <- sprintf("%s_%03d", job$cell_id, job$repetition)
  path <- file.path(here, "checkpoints", paste0(key, ".rds"))
  if (file.exists(path)) {
    old <- readRDS(path)
    stopifnot(identical(old$signature, signature), identical(old$job, job))
    return(old$row)
  }
  warnings <- character()
  start <- proc.time()[[3L]]
  fit <- tryCatch(withCallingHandlers(fit_paper(job), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = identity)
  elapsed <- proc.time()[[3L]] - start
  failed <- inherits(fit, "error")
  row <- cbind(job, data.frame(success = !failed,
    estimate = if (failed) NA_real_ else fit$estimate,
    se = if (failed) NA_real_ else fit$se,
    lower = if (failed) NA_real_ else unname(fit$conf_int[[1L]]),
    upper = if (failed) NA_real_ else unname(fit$conf_int[[2L]]),
    benchmark_estimate = if (failed) NA_real_ else fit$benchmark$estimate,
    benchmark_se = if (failed) NA_real_ else fit$benchmark$se,
    fallback_folds = if (failed) NA_integer_ else
      sum(fit$diagnostics$folds$status == "benchmark_fallback"),
    zero_folds = if (failed) NA_integer_ else
      sum(fit$diagnostics$folds$status == "zero_correction"),
    warnings = paste(warnings, collapse = " | "),
    error = if (failed) conditionMessage(fit) else "",
    elapsed_seconds = elapsed, stringsAsFactors = FALSE))
  record <- list(signature = signature, job = job, row = row,
    tuning = if (failed) NULL else nsi_tuning(fit))
  if (job$repetition == 1L && !failed) record$fit <- fit
  saveRDS(record, path)
  row
}

start <- proc.time()[[3L]]
rows <- list()
# Bounded batches provide progress and persistent checkpoints without losing
# completed replicates if a later fit fails. Failure records are retained.
for (first in seq.int(1L, nrow(plan), by = 20L)) {
  indices <- seq.int(first, min(first + 19L, nrow(plan)))
  batch <- if (.Platform$OS.type == "unix" && cores > 1L)
    parallel::mclapply(indices, run_one, mc.cores = cores, mc.set.seed = FALSE) else
      lapply(indices, run_one)
  if (any(vapply(batch, inherits, logical(1L), "try-error")))
    stop("A worker failed outside the estimator; inspect checkpoints and rerun.")
  rows <- c(rows, batch)
  cat(sprintf("Completed %d/%d fitted datasets (%.1f seconds elapsed)\n",
    length(rows), nrow(plan), proc.time()[[3L]] - start)); flush.console()
}
draws <- do.call(rbind, rows)
rownames(draws) <- NULL
write.csv(draws, file.path(here, "results", "replications.csv"), row.names = FALSE)
saveRDS(draws, file.path(here, "results", "replications.rds"))
cat(sprintf("Finished %d datasets, %d failed fits.\n", nrow(draws), sum(!draws$success)))
