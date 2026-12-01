# Public defaults must use the same information and produce the same inference
# as their explicit equivalents, including when data are supplied directly.
library(LatentOutcomes)
same <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-11)))
same_fit <- function(x, y) {
  same(coef(x), coef(y))
  same(vcov(x), vcov(y))
  same(x$fold_id, y$fold_id)
  same(x$diagnostics$folds, y$diagnostics$folds)
  same(x$propensity_predictions, y$propensity_predictions)
}
expect_error <- function(expr, pattern) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), ignore.case = TRUE))
}

dat <- simulate_nsi(800, effect = .06, seed = 42)
names(dat)[names(dat) == "Z"] <- "arm"
outcomes <- c("Y1", "Y2", "Y3")
W <- list(Y2 = c("arm", "Y3"), Y3 = c("arm", "Y2"))
WX <- list(Y2 = c("arm", "X", "Y3"), Y3 = c("arm", "X", "Y2"))
args <- list(outcomes = outcomes, treatment = "arm", data = dat,
  measurement_types = c(Y2 = "categorical", Y3 = "categorical"),
  n_folds = 3L, cross_validate = FALSE, seed = 278L)
adjust <- list(covariates = "X", covariate_types = c(X = "categorical"))

for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  unadjusted <- do.call(estimator, args)
  automatic_args <- args
  automatic_args$measurement_types <- "auto"
  automatic <- do.call(estimator, automatic_args)
  same_fit(automatic, unadjusted)
  same(automatic$settings$measurement_types, args$measurement_types)
  same_fit(unadjusted, do.call(estimator, c(args, list(
    assignment_prob = "estimate", instruments = W))))
  same(unadjusted$settings$instrument_names, W)
  stopifnot(isTRUE(unadjusted$settings$estimated_propensity))
  for (fold in unique(unadjusted$fold_id)) {
    holdout <- unadjusted$fold_id == fold
    same(unadjusted$propensity_predictions[holdout], rep(mean(dat$arm[!holdout]), sum(holdout)))
  }

  adjusted <- do.call(estimator, c(args, adjust))
  same_fit(adjusted, do.call(estimator, c(args, adjust, list(
    assignment_prob = "estimate", instruments = WX))))
  same(adjusted$settings$instrument_names, WX)

  benchmark <- estimator(dat$Y1, dat$arm, n_folds = 3L, seed = 278L)
  explicit <- estimator(dat$Y1, dat$arm, "estimate", list(), n_folds = 3L, seed = 278L)
  same_fit(benchmark, explicit)
  stopifnot(length(benchmark$settings$instrument_names) == 0L)

  # Users can add an external instrument to just one bridge.
  custom <- list(Y2 = c("arm", "X", "Y3"), Y3 = c("arm", "Y2"))
  manual <- do.call(estimator, c(args, list(instruments = custom, assignment_prob = .5,
    instrument_basis = list(variable_types = c(X = "categorical")))))
  same(manual$settings$instrument_names, custom)
  stopifnot(!manual$settings$estimated_propensity)

  # Inferring instruments must not weaken continuous nonparametric identification checks.
  expect_error(estimator(c("Y1", "Y2"), "arm", data = dat), "finite|categorical instruments")
}

# Known probabilities and adjustment-only NSI retain the original instrument sets.
adj_args <- c(args, adjust, list(assignment_prob = .5, bridge_mode = "adjustment_only"))
adjusted <- do.call(estlatent_nsi, adj_args)
same_fit(adjusted, do.call(estlatent_nsi, c(adj_args, list(instruments = W))))
same(adjusted$settings$instrument_names, W)
stopifnot(!adjusted$settings$estimated_propensity)
expect_error(do.call(estlatent_nsi, c(args, adjust, list(bridge_mode = "adjustment_only"))),
             "conditional|known")
# An explicit conditional instrument list is validated as written.
for (estimator in list(estlatent_nsi, estlatent_gmm))
  expect_error(do.call(estimator, c(args, adjust, list(instruments = W))), "covariate")

spec_args <- c(args[c("outcomes", "treatment", "measurement_types", "data")], adjust)
test <- do.call(nsi_spec_test, spec_args)
explicit_test <- do.call(nsi_spec_test, c(spec_args, list(instruments = WX)))
stopifnot(test$joint$status == "ok")
same(test$joint, explicit_test$joint)
same(test$by_bridge, explicit_test$by_bridge)
auto_spec_args <- spec_args
auto_spec_args$measurement_types <- "auto"
auto_test <- do.call(nsi_spec_test, auto_spec_args)
same(auto_test$joint, test$joint)
same(auto_test$by_bridge, test$by_bridge)
same(auto_test$settings$measurement_types, spec_args$measurement_types)

# Aligned inputs need no data frame lookup. Mixed auxiliary types preserve
# their factor and numeric classes in the generated conditioning sets.
set.seed(3302)
x <- rnorm(nrow(dat)); z <- dat$arm
eta <- z + x + rnorm(length(z))
y <- data.frame(score = eta + rnorm(length(z)), item = factor(eta + rnorm(length(z)) > 0),
                measure = eta + rnorm(length(z)))
poly1 <- list(type = "poly", degree = 1L)
direct <- list(outcomes = y, treatment = z, covariates = x, n_folds = 3L, seed = 56L,
  measurement_types = c(item = "categorical"),
  bridge_basis = list(measure = poly1), instrument_basis = poly1, cross_validate = FALSE)
direct_W <- list(item = data.frame(Z = z, X = x, measure = y$measure),
                 measure = data.frame(Z = z, X = x, item = y$item))
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  fit <- do.call(estimator, direct)
  automatic_args <- direct
  automatic_args$measurement_types <- "auto"
  automatic <- do.call(estimator, automatic_args)
  same_fit(automatic, fit)
  same(automatic$settings$measurement_types,
       c(item = "categorical", measure = "continuous"))
  automatic_args$measurement_types <- c(item = "auto")
  same_fit(do.call(estimator, automatic_args), fit)
  same_fit(fit, do.call(estimator, c(direct, list(instruments = direct_W,
                                                  assignment_prob = "estimate"))))
  same(fit$settings$instrument_names, lapply(direct_W, names))
  stopifnot(fit$settings$instrument_types$measure[["item"]] == "categorical")
}

# A named continuous override can keep an otherwise categorical item numeric.
override_args <- args
override_args$measurement_types <- c(Y2 = "continuous", Y3 = "auto")
override_args$bridge_basis <- list(Y2 = poly1)
overridden <- do.call(estlatent_nsi, override_args)
override_args$measurement_types[["Y3"]] <- "categorical"
same_fit(overridden, do.call(estlatent_nsi, override_args))
same(overridden$settings$measurement_types, override_args$measurement_types)

# Numeric type inference uses at most seven distinct observed values, including
# when fewer than two observations are available per value. Quarter-point
# scores also show that whole-number coding is not required.
for (case in list(list(n = 9L, values = 7L, type = "categorical"),
                  list(n = 14L, values = 7L, type = "categorical"),
                  list(n = 16L, values = 8L, type = "continuous"))) {
  i <- seq_len(case$n)
  frame <- data.frame(Y1 = sin(i), Y2 = rep_len(seq_len(case$values) / 4, length(i)),
                      Z = (i - 1L) %% 2L)
  basis <- if (case$type == "continuous") poly1 else NULL
  inferred <- nsi_spec_test(c("Y1", "Y2"), "Z", data = frame,
    measurement_types = "auto", bridge_basis = basis)
  explicit <- nsi_spec_test(c("Y1", "Y2"), "Z", data = frame,
    measurement_types = case$type, bridge_basis = basis)
  stopifnot(identical(inferred$settings$measurement_types, c(Y2 = case$type)))
  same(inferred$joint, explicit$joint)
  same(inferred$by_bridge, explicit$by_bridge)
}

# Source classes remain categorical regardless of their observed labels.
for (values in list(factor(dat$Y2), as.character(dat$Y2), dat$Y2 > 2L)) {
  frame <- dat
  frame$Y2 <- values
  inferred <- nsi_spec_test(outcomes, "arm", data = frame,
    measurement_types = "auto")
  explicit <- nsi_spec_test(outcomes, "arm", data = frame,
    measurement_types = "categorical")
  stopifnot(identical(inferred$settings$measurement_types,
                      c(Y2 = "categorical", Y3 = "categorical")))
  same(inferred$joint, explicit$joint)
}

# This type option applies only to auxiliary measurements.
expect_error(estlatent_nsi(outcomes, "arm", data = dat, covariates = "X",
  covariate_types = c(X = "auto")), "covariate_types")
expect_error(estlatent_nsi(outcomes, "arm", data = dat, instruments = WX,
  instrument_basis = list(variable_types = c(X = "auto"))), "variable_types")

# Unnamed scalar declarations cover every auxiliary. NULL and omitted types
# both select continuous bridges, even when an auxiliary is stored as a factor.
continuous_data <- transform(y, item = eta + rnorm(length(z)))
continuous_args <- direct
continuous_args$outcomes <- continuous_data
continuous_args$measurement_types <- NULL
continuous_args$bridge_basis <- poly1
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  inferred <- do.call(estimator, continuous_args)
  same_fit(inferred, do.call(estimator, c(continuous_args, list(measurement_types = NULL))))
  explicit <- continuous_args
  explicit$measurement_types <- "continuous"
  same_fit(inferred, do.call(estimator, explicit))
  explicit$measurement_types <- c(item = "continuous", measure = "continuous")
  same_fit(inferred, do.call(estimator, explicit))
  explicit$measurement_types <- "categorical"
  explicit$outcomes <- dat[outcomes]
  explicit$treatment <- dat$arm
  explicit$covariates <- NULL
  explicit$bridge_basis <- NULL
  explicit$instrument_basis <- NULL
  categories <- do.call(estimator, explicit)
  explicit$measurement_types <- c(Y2 = "categorical", Y3 = "categorical")
  same_fit(categories, do.call(estimator, explicit))

}

# Nonnumeric auxiliaries receive numeric scores under the continuous default.
# Raw and already-scored instrument columns must use those same rowwise values.
labels <- c("very low", "low", "middle", "high", "very high")
item_variants <- list(
  numeric_labels = factor(as.character(dat$Y2), levels = as.character(4:0)),
  factor_levels = factor(labels[dat$Y2 + 1L], levels = rev(labels)),
  sorted_labels = labels[dat$Y2 + 1L],
  logical = dat$Y2 > 2L)
for (method in names(item_variants)) {
  values <- item_variants[[method]]
  scores <- switch(method,
    numeric_labels = as.numeric(as.character(values)),
    factor_levels = as.numeric(values),
    sorted_labels = as.numeric(match(values, sort(unique(values), method = "radix"))),
    logical = as.numeric(values))
  raw_data <- dat
  raw_data$Y2 <- values
  numeric_data <- raw_data
  numeric_data$Y2 <- scores
  numeric_args <- args
  numeric_args$measurement_types <- NULL
  numeric_args$data <- numeric_data
  if (method == "logical") {
    numeric_args$bridge_basis <- poly1
    numeric_args$instrument_basis <- poly1
  }
  raw_args <- numeric_args
  raw_args$data <- raw_data
  raw_W <- list(Y2 = raw_data[c("arm", "Y3")], Y3 = raw_data[c("arm", "Y2")])
  numeric_W <- list(Y2 = numeric_data[c("arm", "Y3")], Y3 = numeric_data[c("arm", "Y2")])
  for (estimator in list(estlatent_nsi, estlatent_gmm)) {
    automatic <- do.call(estimator, raw_args)
    reference <- do.call(estimator, numeric_args)
    same_fit(automatic, reference)
    same_fit(automatic, do.call(estimator, c(raw_args, list(instruments = raw_W))))
    same_fit(automatic, do.call(estimator, c(raw_args, list(instruments = numeric_W))))
    coding <- automatic$settings$measurement_coding$Y2
    stopifnot(automatic$settings$measurement_types[["Y2"]] == "continuous",
      identical(coding$method, method), identical(coding$source_class, class(values)))
    same(coding$mapping$value[match(as.character(values), coding$mapping$label)], scores)
    mismatched <- numeric_W
    mismatched$Y3$Y2[1L] <- 100
    expect_error(do.call(estimator, c(raw_args, list(instruments = mismatched))), "disagrees")
  }
  raw_test <- nsi_spec_test(outcomes, "arm", data = raw_data, bridge_basis = poly1)
  numeric_test <- nsi_spec_test(outcomes, "arm", data = numeric_data, bridge_basis = poly1)
  same(raw_test$joint, numeric_test$joint)
  same(raw_test$by_bridge, numeric_test$by_bridge)
  stopifnot(identical(raw_test$settings$measurement_coding$Y2$method, method))
}

# Declaring a factor categorical opts into category indicators explicitly.
categorical_args <- args
categorical_args$data$Y2 <- item_variants$factor_levels
categorical_args$measurement_types <- "categorical"
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  categorical <- do.call(estimator, categorical_args)
  reference <- do.call(estimator, args)
  same_fit(categorical, reference)
  automatic_args <- categorical_args
  automatic_args$measurement_types <- "auto"
  automatic <- do.call(estimator, automatic_args)
  same_fit(automatic, categorical)
  stopifnot(categorical$settings$measurement_types[["Y2"]] == "categorical",
    categorical$settings$measurement_coding$Y2$method == "categorical")
}

# Text and logical measurements use category indicators under auto.
for (values in list(as.character(y$item), y$item == "TRUE")) {
  automatic_args <- direct
  automatic_args$outcomes$item <- values
  automatic_args$measurement_types <- "auto"
  automatic <- do.call(estlatent_nsi, automatic_args)
  same(automatic$settings$measurement_types,
       c(item = "categorical", measure = "continuous"))
  automatic_args$measurement_types <- c(item = "categorical", measure = "continuous")
  same_fit(automatic, do.call(estlatent_nsi, automatic_args))
}

# The default continuous spline also works with two observed numeric values.
binary_data <- dat
binary_data$Y2 <- dat$Y2 > 2L
binary_data$Y3 <- dat$Y3 > 2L
binary_numeric <- binary_data
binary_numeric[c("Y2", "Y3")] <- lapply(binary_data[c("Y2", "Y3")], as.numeric)
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  automatic <- estimator(outcomes, "arm", data = binary_data, seed = 42L)
  reference <- estimator(outcomes, "arm", data = binary_numeric, seed = 42L)
  same_fit(automatic, reference)
  stopifnot(!any(automatic$diagnostics$folds$status == "benchmark_fallback"),
    all(automatic$settings$measurement_types == "continuous"))
}

# Two instrument cells can identify a two-valued auxiliary bridge. Its GMM
# scores are redundant, so equal weighting is the explicit admissible option.
single_args <- list(outcomes = c("Y1", "Y2"), treatment = "arm",
                    data = binary_data, seed = 42L)
expect_error(do.call(estlatent_gmm, single_args), "GMM score covariance is singular")
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  actual_args <- single_args
  if (identical(estimator, estlatent_gmm)) actual_args$gmm_weight <- "identity"
  actual <- do.call(estimator, actual_args)
  expected_args <- actual_args
  expected_args$data <- binary_numeric
  same_fit(actual, do.call(estimator, expected_args))
  relabeled_args <- actual_args
  relabeled_args$data$Y2 <- factor(ifelse(binary_data$Y2, "yes", "no"),
                                  levels = c("no", "yes"))
  same_fit(actual, do.call(estimator, relabeled_args))
  stopifnot(!any(actual$diagnostics$folds$status == "benchmark_fallback"),
    identical(actual$settings$instrument_names, list(Y2 = "arm")))
}

# Covariate-dependent calibration has the same finite-score support rule.
# Four (treatment, X) cells identify the two-score by two-covariate basis.
dependent_args <- c(single_args, list(covariates = "X",
  covariate_types = c(X = "categorical"), calibration = "covariate_dependent",
  n_folds = 3L, cross_validate = FALSE))
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  for (probability in list(.5, "estimate")) {
    actual_args <- dependent_args
    actual_args$assignment_prob <- probability
    if (identical(estimator, estlatent_gmm)) actual_args$gmm_weight <- "identity"
    actual <- do.call(estimator, actual_args)
    actual_args$data <- binary_numeric
    same_fit(actual, do.call(estimator, actual_args))
    stopifnot(!any(actual$diagnostics$folds$status == "benchmark_fallback"),
      identical(actual$settings$instrument_names, list(Y2 = c("arm", "X"))))
  }
}

# An observed NA factor level is still missing data even though anyNA(factor)
# alone reports FALSE when NA was included as an ordinary level.
for (name in c("Y1", "Y2")) {
  missing_data <- dat
  missing_data[[name]] <- factor(c(NA_character_, as.character(dat[[name]][-1L])),
                                exclude = NULL)
  stopifnot(!anyNA(missing_data[[name]]), anyNA(as.character(missing_data[[name]])))
  expect_error(estlatent_nsi(outcomes, "arm", data = missing_data), "missing")
}

# The first outcome's automatic coding agrees with an explicitly scored input.
scored <- dat$Y1
variants <- list(
  numeric_labels = factor(as.character(scored), levels = rev(unique(as.character(scored)))),
  logical = scored > .5,
  factor_levels = factor(labels[1L + as.integer(4 * scored)], levels = rev(labels)),
  sorted_labels = labels[1L + as.integer(4 * scored)])
for (method in names(variants)) {
  values <- variants[[method]]
  numbers <- switch(method,
    numeric_labels = scored,
    logical = as.numeric(values),
    factor_levels = as.numeric(values),
    sorted_labels = as.numeric(match(values, sort(unique(values), method = "radix"))))
  frame <- data.frame(Y1 = values, arm = dat$arm, X = dat$X)
  reference_frame <- frame
  reference_frame$Y1 <- numbers
  for (estimator in list(estlatent_nsi, estlatent_gmm)) {
    actual <- estimator("Y1", "arm", .5, data = frame, seed = 187L)
    expected <- estimator("Y1", "arm", .5, data = reference_frame, seed = 187L)
    same_fit(actual, expected)
    coding <- actual$settings$benchmark_coding
    stopifnot(identical(coding$name, "Y1"), identical(coding$method, method),
              identical(coding$source_class, class(values)))
    same(coding$mapping$value[match(as.character(values), coding$mapping$label)], numbers)
    direct_actual <- estimator(values, dat$arm, .5, seed = 187L)
    direct_expected <- estimator(numbers, dat$arm, .5, seed = 187L)
    same_fit(direct_actual, direct_expected)
    stopifnot(identical(direct_actual$settings$benchmark_coding, coding))
  }
  regression <- estlatent_gmm("Y1", "arm", mod = eta ~ arm + X,
                              covariates = "X", data = frame, seed = 187L)
  regression_reference <- estlatent_gmm("Y1", "arm", mod = eta ~ arm + X,
                                       covariates = "X", data = reference_frame, seed = 187L)
  same_fit(regression, regression_reference)
  stopifnot(identical(regression$settings$benchmark_coding$method, method))
}

encoded <- dat
encoded$Y1 <- variants$numeric_labels
encoded_args <- args
encoded_args$data <- encoded
encoded_args$measurement_types <- "auto"
for (estimator in list(estlatent_nsi, estlatent_gmm)) {
  actual <- do.call(estimator, encoded_args)
  expected <- do.call(estimator, args)
  same_fit(actual, expected)
  stopifnot(identical(actual$settings$benchmark_coding$method, "numeric_labels"))
}
encoded_test <- nsi_spec_test(outcomes, "arm", data = encoded, measurement_types = "auto")
numeric_test <- nsi_spec_test(outcomes, "arm", data = dat, measurement_types = "categorical")
same(encoded_test$joint, numeric_test$joint)
same(encoded_test$by_bridge, numeric_test$by_bridge)
stopifnot(identical(encoded_test$settings$benchmark_coding$method, "numeric_labels"))
saved <- tempfile(fileext = ".rds")
saveRDS(list(fit = actual, test = encoded_test), saved)
restored <- readRDS(saved)
unlink(saved)
same_fit(restored$fit, actual)
stopifnot(identical(restored$fit$settings$benchmark_coding, actual$settings$benchmark_coding),
  identical(restored$test$settings$benchmark_coding, encoded_test$settings$benchmark_coding),
  identical(restored$fit$settings$measurement_coding, actual$settings$measurement_coding))
