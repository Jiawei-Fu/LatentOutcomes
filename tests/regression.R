# Run against an installed package: Rscript tests/regression.R.
# R CMD check runs this file automatically. No source-tree paths are used.
library(LatentOutcomes)

.test_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
.test_dirs <- c("helpers", if (length(.test_file))
  file.path(dirname(normalizePath(.test_file[1L], mustWork = TRUE)), "helpers"))
.test_helpers <- .test_dirs[file.exists(file.path(.test_dirs, "fixtures.R"))][1L]
if (is.na(.test_helpers)) stop("Could not locate package test helpers.")
.test_helpers <- normalizePath(.test_helpers, mustWork = TRUE)

# Access computational internals without unlocking or mutating the namespace.
# The function environments remain the installed package namespace.
.test_env <- new.env(parent = globalenv())
.namespace <- asNamespace("LatentOutcomes")
for (.name in ls(.namespace, all.names = TRUE)) {
  if (startsWith(.name, ".mb") || startsWith(.name, "measurement_bridge"))
    assign(.name, get(.name, envir = .namespace, inherits = FALSE), envir = .test_env)
}
for (.test in c("fixtures", "solver", "paper_design", "basis", "integration", "cv_tuning", "covariates")) {
  sys.source(file.path(.test_helpers, paste0(.test, ".R")), envir = .test_env)
}
message("All installed-package regression tests passed.")
