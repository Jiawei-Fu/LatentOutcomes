# Legacy generated guide

The current [package tutorial](../../inst/guides/LatentOutcomes-package-guide.pdf) was supplied as a finished PDF and is not built by this script. This directory keeps the previous guide generator for reproducibility. Its default output is a temporary file, so running it does not replace the packaged tutorial.

From the package repository root, run the following commands with R, `pkgload`, `lavaan`, Python 3 and ReportLab installed. The first command runs the package source and its worked example. It writes the numerical results and the package version used. The second reads those results and builds the previous guide in the system temporary directory.

```sh
Rscript validation/package-guide/run-examples.R /tmp/latent-guide-results
python3 validation/package-guide/build_guide.py /tmp/latent-guide-results
```

The builder reads the current version from `DESCRIPTION` and checks it against the version recorded with the data. It embeds available Arial or DejaVu fonts. Pass `--font-dir /path/to/fonts` if the fonts are installed elsewhere. You can repeat `--font-dir` and set another destination with `--output`. The ATE estimates, standard errors, interval endpoints, regression example and specification-test result in the previous guide are read from the executed examples.

For layout review, render all pages using Poppler and inspect them at reading size.

```sh
pdftoppm -scale-to 1400 -png /tmp/LatentOutcomes-legacy-guide.pdf /tmp/latent-guide-page
```
