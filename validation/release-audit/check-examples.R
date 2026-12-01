# Run against an installed source archive. Optionally supply its R library path.
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) .libPaths(c(normalizePath(args[[1L]]), .libPaths()))
library(LatentOutcomes)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source_dir <- normalizePath(file.path(dirname(script), "..", ".."))
expected <- read.dcf(file.path(source_dir, "DESCRIPTION"), fields = "Version")
stopifnot(as.character(packageVersion("LatentOutcomes")) == expected[1L])

# Evaluate the README in order so later snippets can use its quick-start fit.
readme <- readLines(file.path(source_dir, "README.md"), warn = FALSE)
starts <- which(readme == "```r")
ends <- which(readme == "```")
example_env <- new.env(parent = globalenv())
count <- 0L
for (start in starts) {
  end <- min(ends[ends > start])
  code <- readme[seq.int(start + 1L, end - 1L)]
  if (any(grepl("install[.]packages|remove[.]packages|install_github", code))) next
  if (any(startsWith(code, "vignette("))) {
    # Check the named vignette and help without launching a graphical viewer.
    guide <- vignette("getting-started", package = "LatentOutcomes")
    stopifnot(length(help("estlatent_nsi", package = "LatentOutcomes")) > 0L,
      identical(guide$Topic, "getting-started"), length(guide$PDF) == 1L,
      file.exists(file.path(guide$Dir, "doc", guide$PDF)),
      length(citation("LatentOutcomes")) > 0L,
      dir.exists(system.file("examples", package = "LatentOutcomes")),
      nzchar(system.file("guides", "LatentOutcomes-package-guide.pdf", package = "LatentOutcomes")))
  } else {
    eval(parse(text = code), example_env)
  }
  count <- count + 1L
}
message("Verified ", count, " README R blocks.")

examples <- list.files(system.file("examples", package = "LatentOutcomes"),
                       pattern = "[.]R$", full.names = TRUE)
stopifnot(length(examples) > 0L)
for (path in examples) {
  sys.source(path, new.env(parent = globalenv()))
  message("Passed installed example ", basename(path))
}
