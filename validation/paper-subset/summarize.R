# Independently aggregate package outputs and compare them with frozen references.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
here <- dirname(normalizePath(script[[1L]], mustWork = TRUE))
root <- normalizePath(file.path(here, "../../.."), mustWork = TRUE)
d <- readRDS(file.path(here, "results", "replications.rds"))
r <- read.csv(file.path(here, "reference.csv"), stringsAsFactors = FALSE)
p <- read.csv(file.path(here, "paper_summary.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 400L, all(table(d$cell_id) == 100L), all(d$success))
key <- function(x) paste(x$cell_id, x$repetition, sep = "/")
ref <- r[r$method == "bridge", ]; b <- r[r$method == "benchmark", ]
ref <- ref[match(key(d), key(ref)), ]; b <- b[match(key(d), key(b)), ]
stopifnot(!anyNA(ref$cell_id), !anyNA(b$cell_id),
          identical(as.numeric(d$data_seed), as.numeric(ref$data_seed)),
          identical(as.numeric(d$fold_seed), as.numeric(ref$fold_seed)))
comparison <- d[c("cell_id", "repetition", "data_seed", "fold_seed")]
for (name in c("estimate", "se", "lower", "upper", "fallback_folds", "zero_folds"))
  comparison[[paste0(name, "_difference")]] <- d[[name]] - ref[[name]]
comparison$benchmark_estimate_difference <- d$benchmark_estimate - b$estimate
comparison$benchmark_se_difference <- d$benchmark_se - b$se
numeric_comparison <- comparison[grep("_difference$", names(comparison))]
comparison$pass <- apply(abs(as.matrix(numeric_comparison)) <= 1e-12, 1L, all)
write.csv(comparison, file.path(here, "results", "per_replication_comparison.csv"), row.names = FALSE)
stopifnot(all(comparison$pass))

wilson <- function(k, m) {
  z <- qnorm(.975); rate <- k / m; divisor <- 1 + z^2 / m
  center <- (rate + z^2 / (2 * m)) / divisor
  half <- z * sqrt(rate * (1 - rate) / m + z^2 / (4 * m^2)) / divisor
  c(lower = center - half, upper = center + half)
}
summarize <- function(x, estimate, se, method) {
  m <- nrow(x); effect <- unique(x$theta)
  rejected <- sum(abs(estimate / se) > qnorm(.975))
  covered <- sum(abs(estimate - effect) <= qnorm(.975) * se)
  ri <- wilson(rejected, m); ci <- wilson(covered, m)
  data.frame(cell_id = unique(x$cell_id), design = unique(x$experiment),
    n = unique(x$n), theta = effect, method = method, replications = m,
    mean = mean(estimate), bias = mean(estimate - effect),
    bias_mcse = sd(estimate) / sqrt(m), empirical_sd = sd(estimate),
    rms_se = sqrt(mean(se^2)), variance_ratio = mean(se^2) / var(estimate),
    rejection = rejected / m, rejection_lower = unname(ri[1]), rejection_upper = unname(ri[2]),
    coverage = covered / m, coverage_lower = unname(ci[1]), coverage_upper = unname(ci[2]))
}
summary <- do.call(rbind, lapply(split(d, d$cell_id), function(x) rbind(
  summarize(x, x$estimate, x$se, "bridge"),
  summarize(x, x$benchmark_estimate, x$benchmark_se, "benchmark"))))
rownames(summary) <- NULL
reference_subset <- do.call(rbind, lapply(split(r, paste(r$cell_id, r$method)), function(x)
  summarize(x, x$estimate, x$se, unique(x$method))))
id <- function(x) paste(x$design, x$theta, x$method)
reference_subset <- reference_subset[match(id(summary), id(reference_subset)), ]
for (name in setdiff(names(summary), c("cell_id", "design", "method")))
  stopifnot(max(abs(summary[[name]] - reference_subset[[name]])) < 1e-12)
write.csv(summary, file.path(here, "results", "subset_summary.csv"), row.names = FALSE)
comparison_summary <- merge(summary, p[c("design", "theta", "method", "scheduled",
  "bias", "empirical_sd", "rms_se", "variance_ratio", "rejection", "coverage")],
  by = c("design", "theta", "method"), suffixes = c("_subset", "_paper"), sort = FALSE)
write.csv(comparison_summary, file.path(here, "results", "paper_comparison.csv"), row.names = FALSE)

# Four full saved first-replication objects permit deeper comparisons than CSV.
# These research RDS objects are not needed to rerun the package-only script.
full <- list()
for (cell in unique(d$cell_id)) {
  path <- file.path(root, "estimation/simulation2_reseeded_20261018/runs/main/results/examples",
                    paste0(cell, ".rds"))
  if (!file.exists(path)) next
  original <- readRDS(path)$fits$adjustment_only$value
  current <- readRDS(file.path(here, "checkpoints", paste0(cell, "_001.rds")))$fit
  fields <- c("estimate", "se", "vcov", "contributions", "influence", "benchmark_contributions",
              "corrections", "raw_corrections", "projection_adjustment", "weights",
              "mu_predictions", "conditional_contrast", "fold_id", "basis_metadata")
  checks <- vapply(fields, function(f)
    isTRUE(all.equal(current[[f]], original[[f]], tolerance = 1e-12, check.attributes = TRUE)), logical(1))
  cv_fields <- c("results", "summary", "selected", "penalties", "inner_fold_id",
                 "outer_train_indices", "training_indices", "validation_indices")
  cv_checks <- unlist(lapply(seq_along(original$cv), function(k)
    vapply(cv_fields, function(f)
      isTRUE(all.equal(current$cv[[k]][[f]], original$cv[[k]][[f]],
        tolerance = 1e-12, check.attributes = TRUE)), logical(1))))
  full[[cell]] <- data.frame(cell_id = cell, numeric_and_basis_checks = length(checks),
    cv_record_checks = length(cv_checks), passed = all(checks) && all(cv_checks),
    max_score_difference = max(abs(current$contributions - original$contributions)))
}
full <- if (length(full)) do.call(rbind, full) else data.frame()
write.csv(full, file.path(here, "results", "full_object_replay.csv"), row.names = FALSE)
if (nrow(full)) stopifnot(all(full$passed))

shown <- comparison_summary[comparison_summary$method == "bridge", ]
shown <- shown[order(match(shown$design, c("discrete5", "continuous")), shown$theta), ]
table <- c("| Measurements | Effect | Bias: subset / paper | Empirical SD: subset / paper | RMS SE: subset / paper | Rejection: subset / paper |",
           "| --- | ---: | ---: | ---: | ---: | ---: |")
for (i in seq_len(nrow(shown))) {
  x <- shown[i, ]
  table <- c(table, sprintf("| %s | %.2f | %.5f / %.5f | %.4f / %.4f | %.4f / %.4f | %.0f%% / %.1f%% |",
    if (x$design == "discrete5") "Categorical" else "Continuous", x$theta,
    x$bias_subset, x$bias_paper, x$empirical_sd_subset, x$empirical_sd_paper,
    x$rms_se_subset, x$rms_se_paper, 100 * x$rejection_subset, 100 * x$rejection_paper))
}
rate_lines <- vapply(seq_len(nrow(shown)), function(i) {
  x <- shown[i, ]
  sprintf("- %s, effect %.2f: rejection %.0f%%, 95%% Monte Carlo interval [%.1f%%, %.1f%%]; coverage %.0f%% [%.1f%%, %.1f%%].",
    if (x$design == "discrete5") "Categorical" else "Continuous", x$theta,
    100 * x$rejection_subset, 100 * x$rejection_lower, 100 * x$rejection_upper,
    100 * x$coverage_subset, 100 * x$coverage_lower, 100 * x$coverage_upper)
}, character(1))
report <- c("# Verification of selected published simulation results", "",
  "Date: November 30, 2026. Package: nsi 0.1.0, installed from the delivered source archive.", "",
  "## Scope fixed before the run", "",
  "We reran the first 100 published replications in each of four cells: n=800,",
  "effect 0 or 0.06, and five-category or nonlinear continuous measurements.",
  "These correspond to Table 3 and Appendix Table A.2 of",
  "[Fu and Green (2026), arXiv:2604.08681v4](https://arxiv.org/pdf/2604.08681).",
  "The 400 datasets are 3.3% of the paper's 12,000 finite-sample simulation datasets.",
  "An additional four-fit pilot checked execution; pilot outputs are not counted twice.", "",
  "Only exported installed-package functions generated data and estimated effects.",
  "No original research estimator or generator was sourced for fitting. Every fit",
  "used the paper's five outer folds, three inner folds, adjustment-only covariate",
  "mode, common bridges, basis grids, penalties, and original data/fold seeds.", "",
  "## Exact reproduction", "",
  sprintf("All **%d of %d fits passed**. There were **%d fitting failures**, **%d benchmark-fallback folds**, and **%d warnings**.",
    sum(comparison$pass), nrow(d), sum(!d$success), sum(d$fallback_folds), sum(nzchar(d$warnings))),
  sprintf("The maximum absolute difference across estimates, SEs, confidence limits, and same-fold benchmark estimates/SEs was **%.3g** (comparison tolerance 1e-12).",
    max(abs(as.matrix(numeric_comparison)))),
  "Fallback and zero-correction counts also agree with the frozen results.",
  if (nrow(full)) sprintf("For %d first-replication saved objects, all score/prediction/basis fields and all candidate CV losses, selections, penalties, and split indices matched. Maximum full-score difference: %.3g.",
    nrow(full), max(full$max_score_difference)) else
    "Full-object comparisons were skipped because the local research RDS files are unavailable; the portable CSV comparisons above were completed.", "",
  "## Subset summaries alongside the complete paper tables", "",
  "Every subset entry uses 100 replications. The paper entries use 1,000 null",
  "replications or 500 alternative replications. Different aggregates are expected",
  "because their sample sizes differ; the package matches the archived **same 100**",
  "replications to numerical precision. This is an exact replay of a published",
  "subset, not a fresh independent Monte Carlo experiment.", "", table, "",
  "Rejection is test size at effect zero and power at effect 0.06. Pointwise Wilson",
  "Monte Carlo intervals illustrate the limited precision of 100 replications:", "", rate_lines, "",
  "These are intervals for simulation proportions, not the fitted ATE confidence",
  "intervals. The full-paper and subset summaries overlap in observations and",
  "must not be treated as independent estimates. This run verifies software",
  "reproduction; it does not independently establish general coverage or efficiency.", "",
  "## Reproduce and inspect", "",
  "From the repository parent, with the nsi package installed:", "",
  "```sh", "Rscript LatentOutcomes/validation/paper-subset/run.R --reps=100 --cores=4",
  "Rscript LatentOutcomes/validation/paper-subset/summarize.R", "```", "",
  "Use `--library=/path/to/library` with run.R for a nondefault installation.",
  "On Windows the runner uses serial execution. Completed checkpoints are reused",
  "only if package, script, reference, and job signatures match. All attempts and",
  "warnings are retained. No failed or unfavorable replicate is replaced.", "",
  "- [Per-replication differences](results/per_replication_comparison.csv)",
  "- [All fitted outputs](results/replications.csv)",
  "- [Subset summaries including benchmarks](results/subset_summary.csv)",
  "- [Full-paper comparison](results/paper_comparison.csv)",
  "- [Detailed four-object replay](results/full_object_replay.csv)",
  "- [Fixed reference outputs](reference.csv) and [full-paper reference summaries](paper_summary.csv)", "",
  "References were extracted from the final simulation2_reseeded_20261018 archive.",
  "Cell indices 509/510 are continuous null/alternative; 511/512 are categorical.",
  "Data seed = 20271016 + 100000 * cell_index + 2 * replication; fold seed adds one.",
  "The CSV-only comparison is portable. The deeper four-object replay additionally",
  "uses the local frozen research RDS files when available and reports its count.")
writeLines(report, file.path(here, "REPORT.md"))
cat(paste(report, collapse = "\n"), "\n")
