# Regenerate the values in the user guide from this checkout's executable example.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply an output directory for the example results.")
out <- normalizePath(args[[1L]], mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
pkg <- normalizePath(file.path(dirname(script), "..", ".."))
if (!requireNamespace("lavaan", quietly = TRUE)) stop("Install lavaan to run both SEM examples.")
pkgload::load_all(pkg, quiet = TRUE)
source(file.path(pkg, "inst", "examples", "paper-guide.R"))
fits <- list(NSI_nonparametric = fit, GMM_nonparametric = gmm_nonparametric, GMM_SEM = gmm_sem)
results <- do.call(rbind, lapply(names(fits), function(name) {
  object <- fits[[name]]
  data.frame(method = name, estimate = unname(coef(object)), se = sqrt(unname(vcov(object)[1L,1L])),
    lower = unname(confint(object)[1L,1L]), upper = unname(confint(object)[1L,2L]),
    benchmark = object$benchmark$estimate, benchmark_se = object$benchmark$se)
}))
stopifnot(all(vapply(c(fits,list(reg_nonparametric,reg_sem)), function(x) {
  all(is.finite(coef(x))) && all(is.finite(vcov(x))) &&
    !any(grepl('fallback', x$diagnostics$folds$status))
}, logical(1L))), identical(specification$joint$status, 'ok'))
write.csv(results, file.path(out, 'paper-guide-results.csv'), row.names = FALSE)
write.csv(specification$joint, file.path(out, 'paper-guide-specification.csv'), row.names = FALSE)
reg <- data.frame(term = names(coef(reg_sem)), estimate = unname(coef(reg_sem)),
                  se = unname(sqrt(diag(vcov(reg_sem)))))
write.csv(reg, file.path(out, 'paper-guide-regression.csv'), row.names = FALSE)
writeLines(as.character(utils::packageVersion('LatentOutcomes')), file.path(out, 'version.txt'))
print(results, row.names = FALSE)
print(specification$joint)
