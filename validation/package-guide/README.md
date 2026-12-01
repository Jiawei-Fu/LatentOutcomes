# Build the paper-linked package tutorial

From the package repository root, run the following commands with R, `pkgload`, `lavaan`, Python 3 and ReportLab installed. The first command runs the package source and its worked example. It writes the numerical results and the package version used. The second reads those results and builds the PDF under `inst/guides`.

```sh
Rscript validation/package-guide/run-examples.R /tmp/latent-guide-results
python3 validation/package-guide/build_guide.py /tmp/latent-guide-results
```

The builder reads the current version from `DESCRIPTION` and checks it against the version recorded with the data. It embeds available Arial or DejaVu fonts. Pass `--font-dir /path/to/fonts` if the fonts are installed elsewhere. You can repeat `--font-dir` and set another destination with `--output`. The ATE estimates, standard errors, interval endpoints, regression example and specification-test result in the tutorial are read from the executed examples.

For layout review, render all pages using Poppler and inspect them at reading size.

```sh
pdftoppm -scale-to 1400 -png inst/guides/LatentOutcomes-package-guide.pdf /tmp/latent-guide-page
```
