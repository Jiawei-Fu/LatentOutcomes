# Frozen fit/predict bases for the full-L2 measurement bridge estimator.
# These are computational bases; finite-dimensional rank does not establish
# identification of an unrestricted population bridge. Predictors accept either
# the full result of the corresponding fit function or its `info` member.

.mb_basis_stop <- function(...) stop(..., call. = FALSE)

.mb_basis_control <- function(control) {
  max_basis <- if (is.null(control$max_basis)) 300L else control$max_basis
  rank_tol <- if (is.null(control$rank_tol)) 1e-10 else control$rank_tol
  if (!is.numeric(max_basis) || length(max_basis) != 1L ||
      !is.finite(max_basis) || max_basis < 1 || max_basis != floor(max_basis))
    .mb_basis_stop("control$max_basis must be a positive integer.")
  if (!is.numeric(rank_tol) || length(rank_tol) != 1L ||
      !is.finite(rank_tol) || rank_tol <= 0 || rank_tol >= 1)
    .mb_basis_stop("control$rank_tol must lie strictly between zero and one.")
  list(max_basis = max_basis, rank_tol = rank_tol)
}

.mb_basis_spec <- function(spec, instrument = FALSE) {
  if (is.null(spec)) return(list())
  if (is.character(spec) && length(spec) == 1L) spec <- list(type = spec)
  if (!is.list(spec) || (length(spec) &&
      (is.null(names(spec)) || any(!nzchar(names(spec))) || anyDuplicated(names(spec)))))
    .mb_basis_stop("A basis specification must be a named list or a basis type string.")
  allowed <- c("type", "df", "degree")
  if (instrument) allowed <- c(allowed, "by_variable", "variable_types")
  bad <- setdiff(names(spec), allowed)
  if (length(bad)) .mb_basis_stop("Unknown basis setting(s): ", paste(bad, collapse = ", "), ".")
  if (!is.null(spec$type) && (!is.character(spec$type) || length(spec$type) != 1L || is.na(spec$type)))
    .mb_basis_stop("The basis specification's type must be one nonmissing string.")
  if (!is.null(spec$type) && !spec$type %in%
      c("bounded_ns", "ns", "poly", "categorical", "indicator", "indicators"))
    .mb_basis_stop("Unknown basis type: ", spec$type, ".")
  spec
}

# A dimension explicitly supplied in one convention replaces an inherited
# dimension in another convention. This is essential when overriding a default
# spline with a polynomial, whose degree and total df differ by one.
.mb_basis_merge_spec <- function(default, override) {
  if (!is.null(override$degree) && is.null(override$df)) default$df <- NULL
  if (!is.null(override$df) && is.null(override$degree)) default$degree <- NULL
  if (!is.null(override$type) && override$type %in% c("bounded_ns", "ns")) default$degree <- NULL
  utils::modifyList(default, override)
}

.mb_basis_integer <- function(value, n, name, minimum) {
  if (is.function(value)) value <- value(n)
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < minimum || value != floor(value))
    .mb_basis_stop(name, " must resolve to one integer >= ", minimum, ".")
  as.integer(value)
}

.mb_category_labels <- function(x, allow_empty = FALSE) {
  if ((!is.atomic(x) && !is.factor(x)) || !is.null(dim(x)) ||
      (!allow_empty && !length(x)) || anyNA(x))
    .mb_basis_stop("Categorical values must be a nonmissing vector.")
  if (is.numeric(x) && any(!is.finite(x)))
    .mb_basis_stop("Categorical numeric values must be finite.")
  as.character(x)
}

.mb_continuous_values <- function(x, allow_empty = FALSE) {
  if (!is.numeric(x) || !is.null(dim(x)) ||
      (!allow_empty && !length(x)) || anyNA(x) || any(!is.finite(x)))
    .mb_basis_stop("Continuous values must be a finite numeric vector.")
  as.numeric(x)
}

.mb_basis_matrix_diagnostics <- function(X, tolerance) {
  values <- svd(X, nu = 0L, nv = 0L)$d
  cutoff <- if (length(values)) max(values) * tolerance else 0
  retained <- values[values > cutoff]
  list(dimension = ncol(X), rank = length(retained),
       singular_values = values,
       smallest_retained_singular_value = if (length(retained)) min(retained) else 0,
       condition_number = if (length(retained)) max(retained) / min(retained) else Inf)
}

.mb_basis_info <- function(object, kind) {
  info <- if (is.list(object) && !is.null(object$info)) object$info else object
  if (!is.list(info) || !identical(info$kind, kind))
    .mb_basis_stop("Invalid saved ", kind, " basis object.")
  info
}

.mb_basis_fit <- function(x, type, spec = NULL, levels = NULL, control = list()) {
  ctl <- .mb_basis_control(control)
  if (length(type) != 1L || is.na(type) || !type %in% c("categorical", "continuous"))
    .mb_basis_stop("Basis type must be 'categorical' or 'continuous'.")
  spec <- .mb_basis_spec(spec)
  if (type == "categorical") {
    if ((!is.null(spec$type) && !spec$type %in% c("categorical", "indicator", "indicators")) ||
        !is.null(spec$df) || !is.null(spec$degree))
      .mb_basis_stop("A categorical bridge requires the complete category-indicator basis; reduced ordinal or continuous bases are unsupported.")
    labels <- .mb_category_labels(x)
    prespecified <- !is.null(levels)
    dictionary <- if (prespecified) .mb_category_labels(levels) else unique(labels)
    if (anyDuplicated(dictionary)) .mb_basis_stop("Prespecified category levels must be unique.")
    if (length(dictionary) > ctl$max_basis) .mb_basis_stop("Categorical basis exceeds control$max_basis.")
    index <- match(labels, dictionary)
    if (anyNA(index)) .mb_basis_stop("Training data contain categories outside prespecified support.")
    counts <- tabulate(index, nbins = length(dictionary))
    if (any(counts == 0L))
      .mb_basis_stop("Prespecified categories are absent from training data: ",
                     paste(dictionary[counts == 0L], collapse = ", "), ".")
    info <- list(kind = "univariate", type = type, basis = "indicators",
                 levels = dictionary, dimension = length(dictionary),
                 prespecified_support = prespecified,
                 training_n = length(labels), input_class = class(x),
                 column_names = paste0("category_", seq_along(dictionary)),
                 moment_requirement = "Bounded category indicators are square-integrable.")
    X <- .mb_basis_predict(info, x)
    diagnostics <- .mb_basis_matrix_diagnostics(X, ctl$rank_tol)
    diagnostics$counts <- stats::setNames(counts, dictionary)
    diagnostics$minimum_count <- min(counts)
    diagnostics$prespecified_support <- prespecified
  } else {
    if (!is.null(levels)) .mb_basis_stop("Category levels cannot be supplied for continuous variables.")
    values <- .mb_continuous_values(x)
    basis <- if (is.null(spec$type)) "bounded_ns" else spec$type
    if (length(basis) != 1L || is.na(basis) || !basis %in% c("bounded_ns", "ns", "poly"))
      .mb_basis_stop("Continuous basis type must be 'bounded_ns', 'ns', or 'poly'.")
    center <- mean(values)
    scale <- stats::sd(values)
    if (!is.finite(center)) .mb_basis_stop("Continuous training center is nonfinite.")
    if (!is.finite(scale) || scale <= 0) scale <- 1
    info <- list(kind = "univariate", type = type, basis = basis,
                 center = center, scale = scale, training_n = length(values))
    if (basis == "poly") {
      df <- if (is.null(spec$df)) NULL else .mb_basis_integer(spec$df, length(values), "Polynomial df", 1)
      degree <- if (is.null(spec$degree)) {
        if (is.null(df)) 3L else df - 1L
      } else .mb_basis_integer(spec$degree, length(values), "Polynomial degree", 0)
      if (!is.null(df) && df != degree + 1L)
        .mb_basis_stop("Polynomial df must equal degree + 1 because the intercept is included.")
      info$degree <- degree
      info$dimension <- degree + 1L
      info$moment_requirement <- paste0("Requires finite moments through order ", 2L * degree,
                                       "; instrument tensor products additionally require the corresponding joint moments.")
    } else {
      if (!is.null(spec$degree)) .mb_basis_stop("Natural spline degree is fixed; specify df instead of degree.")
      df <- .mb_basis_integer(if (is.null(spec$df)) 5L else spec$df,
                              length(values), "Spline df", 2)
      if (df > ctl$max_basis) .mb_basis_stop("Continuous basis exceeds control$max_basis.")
      info$requested_df <- df
      z <- (values - center) / scale
      transformed <- if (basis == "bounded_ns") 0.5 + atan(z) / pi else z
      distinct <- sort(unique(transformed))
      if (length(distinct) < 2L)
        .mb_basis_stop("A spline basis requires variation in the training values.")
      df <- min(df, length(distinct))
      boundary <- if (basis == "bounded_ns") c(0, 1) else range(transformed)
      # At most K independent functions are available on K observed values.
      # Saturated or repeated-knot bases use distinct training values for knots;
      # other fits retain the usual empirical quantiles. Prediction stays frozen.
      knot_probs <- if (df > 2L) seq_len(df - 2L) / (df - 1L) else numeric()
      proposed_knots <- stats::quantile(transformed, knot_probs, names = FALSE)
      unique_knots <- df == length(distinct) ||
        anyDuplicated(c(boundary, proposed_knots)) > 0L
      spline_values <- if (unique_knots) distinct else transformed
      spline <- splines::ns(spline_values, df = df, intercept = TRUE,
                             Boundary.knots = boundary)
      info$knots <- attr(spline, "knots")
      info$Boundary.knots <- attr(spline, "Boundary.knots")
      info$dimension <- ncol(spline)
      info$df <- df
      info$knots_from_unique_values <- unique_knots
      info$moment_requirement <- if (basis == "bounded_ns")
        "The frozen arctangent transformation and natural splines have bounded coordinates." else
        "Natural splines have linear tails and require finite second moments; tensor products require the corresponding joint moments."
    }
    if (info$dimension > ctl$max_basis) .mb_basis_stop("Continuous basis exceeds control$max_basis.")
    info$column_names <- if (basis == "poly") paste0("poly_", 0:info$degree) else
      paste0(basis, "_", seq_len(info$dimension))
    X <- .mb_basis_predict(info, x)
    diagnostics <- .mb_basis_matrix_diagnostics(X, ctl$rank_tol)
    diagnostics$training_range <- range(values)
    diagnostics$center <- center
    diagnostics$scale <- scale
  }
  diagnostics$moment_requirement <- info$moment_requirement
  list(X = X, info = info, diagnostics = diagnostics)
}

.mb_basis_predict <- function(object, x) {
  info <- .mb_basis_info(object, "univariate")
  if (info$type == "categorical") {
    labels <- .mb_category_labels(x, allow_empty = TRUE)
    index <- match(labels, info$levels)
    if (anyNA(index)) .mb_basis_stop("Prediction contains categories not represented in the training basis: ",
                                    paste(unique(labels[is.na(index)]), collapse = ", "), ".")
    X <- matrix(0, length(labels), info$dimension)
    if (length(labels)) X[cbind(seq_along(labels), index)] <- 1
  } else {
    values <- .mb_continuous_values(x, allow_empty = TRUE)
    if (!length(values)) return(matrix(numeric(), 0L, info$dimension,
                                       dimnames = list(NULL, info$column_names)))
    z <- (values - info$center) / info$scale
    if (info$basis == "poly") {
      X <- matrix(1, length(values), info$dimension)
      if (info$degree > 0L) for (power in seq_len(info$degree)) X[, power + 1L] <- z^power
    } else {
      transformed <- if (info$basis == "bounded_ns") 0.5 + atan(z) / pi else z
      X <- unclass(splines::ns(transformed, knots = info$knots,
                             Boundary.knots = info$Boundary.knots, intercept = TRUE))
      attributes(X) <- list(dim = c(length(values), info$dimension))
    }
    if (any(!is.finite(X))) .mb_basis_stop("Continuous basis prediction produced nonfinite coordinates.")
  }
  colnames(X) <- info$column_names
  X
}

.mb_instrument_frame <- function(W, variables = NULL, allow_empty = FALSE) {
  if (!is.data.frame(W)) .mb_basis_stop("Instrument values must be a data.frame.")
  if (!ncol(W) || (!allow_empty && !nrow(W)) || is.null(names(W)) ||
      any(!nzchar(names(W))) || anyDuplicated(names(W)))
    .mb_basis_stop("Instrument data must have observations and uniquely named columns.")
  if (!is.null(variables)) {
    if (length(names(W)) != length(variables) || !setequal(names(W), variables))
      .mb_basis_stop("Prediction instrument columns must match the fitted conditioning set.")
    W <- W[, variables, drop = FALSE]
  }
  W
}

.mb_cell_keys <- function(W, dictionaries) {
  indices <- lapply(names(dictionaries), function(name) {
    value <- .mb_category_labels(W[[name]], allow_empty = TRUE)
    index <- match(value, dictionaries[[name]])
    if (anyNA(index)) .mb_basis_stop("Instrument '", name,
                                    "' contains categories outside its training support: ",
                                    paste(unique(value[is.na(index)]), collapse = ", "), ".")
    index
  })
  if (!nrow(W)) return(character())
  do.call(paste, c(indices, sep = ":"))
}

.mb_row_tensor <- function(A, B) {
  X <- matrix(0, nrow(A), ncol(A) * ncol(B))
  labels <- character(ncol(X))
  for (column in seq_len(ncol(A))) {
    target <- (column - 1L) * ncol(B) + seq_len(ncol(B))
    X[, target] <- B * A[, column]
    labels[target] <- paste(colnames(A)[column], colnames(B), sep = ":")
  }
  colnames(X) <- labels
  X
}

.mb_instrument_fit <- function(W, types, spec = NULL, support = NULL, control = list()) {
  ctl <- .mb_basis_control(control)
  W <- .mb_instrument_frame(W)
  if (is.null(names(types)) || anyDuplicated(names(types)) ||
      length(types) != ncol(W) || !setequal(names(types), names(W)) ||
      anyNA(types) || any(!types %in% c("categorical", "continuous")))
    .mb_basis_stop("Instrument types must name every instrument exactly once as categorical or continuous.")
  types <- types[names(W)]
  spec <- .mb_basis_spec(spec, instrument = TRUE)
  by_variable <- spec$by_variable
  if (!is.null(by_variable) && (!is.list(by_variable) ||
      (length(by_variable) && (is.null(names(by_variable)) || any(!nzchar(names(by_variable))) ||
       anyDuplicated(names(by_variable)) || any(!names(by_variable) %in% names(W))))))
    .mb_basis_stop("instrument_basis$by_variable must be a list keyed by instrument column names.")
  common <- spec[intersect(names(spec), c("type", "df", "degree"))]
  categorical <- names(types)[types == "categorical"]
  continuous <- names(types)[types == "continuous"]
  dictionaries <- setNames(vector("list", length(categorical)), categorical)
  if (length(categorical)) {
    observed <- W[, categorical, drop = FALSE]
    observed[] <- lapply(observed, .mb_category_labels)
    if (!is.null(support)) {
      if (!is.data.frame(support) || !nrow(support) || anyDuplicated(names(support)) ||
          length(names(support)) != length(categorical) || !setequal(names(support), categorical))
        .mb_basis_stop("Instrument support must be a nonempty data.frame naming exactly its categorical columns.")
      cells <- support[, categorical, drop = FALSE]
      cells[] <- lapply(cells, .mb_category_labels)
    } else cells <- unique(observed)
    rownames(cells) <- NULL
    for (name in categorical) dictionaries[[name]] <- unique(cells[[name]])
    keys <- .mb_cell_keys(cells, dictionaries)
    if (anyDuplicated(keys)) .mb_basis_stop("Prespecified instrument cells must be unique.")
    train_keys <- .mb_cell_keys(observed, dictionaries)
    cell_index <- match(train_keys, keys)
    if (anyNA(cell_index)) .mb_basis_stop("Training instruments contain joint cells outside prespecified support.")
    cell_counts <- tabulate(cell_index, nbins = length(keys))
    if (any(cell_counts == 0L)) .mb_basis_stop("Prespecified instrument cells are absent from training data.")
    cell_dimension <- length(keys)
  } else {
    if (!is.null(support)) .mb_basis_stop("Cell support is only defined for categorical instruments.")
    cells <- NULL
    keys <- NULL
    cell_counts <- nrow(W)
    cell_dimension <- 1L
  }
  if (cell_dimension > ctl$max_basis) .mb_basis_stop("Instrument cell basis exceeds control$max_basis.")
  continuous_basis <- setNames(vector("list", length(continuous)), continuous)
  continuous_diagnostics <- setNames(vector("list", length(continuous)), continuous)
  dimension <- cell_dimension
  for (name in continuous) {
    local_spec <- common
    if (!is.null(by_variable[[name]])) {
      override <- .mb_basis_spec(by_variable[[name]])
      local_spec <- .mb_basis_merge_spec(local_spec, override)
    }
    fitted <- .mb_basis_fit(W[[name]], "continuous", spec = local_spec, control = control)
    continuous_basis[[name]] <- fitted$info
    continuous_diagnostics[[name]] <- fitted$diagnostics
    dimension <- dimension * ncol(fitted$X)
    if (dimension > ctl$max_basis)
      .mb_basis_stop("The full instrument tensor basis exceeds control$max_basis; specify smaller dimensions explicitly.")
  }
  for (name in intersect(categorical, names(by_variable))) {
    .mb_basis_fit(W[[name]], "categorical", spec = by_variable[[name]], control = control)
  }
  info <- list(kind = "instrument", variables = names(W), types = types,
               categorical = categorical, continuous = continuous,
               category_levels = dictionaries, cells = cells, cell_keys = keys,
               continuous_basis = continuous_basis, dimension = dimension,
               prespecified_support = !is.null(support), training_n = nrow(W),
               interaction = "Full tensor of continuous bases within every categorical joint cell.")
  X <- .mb_instrument_predict(info, W)
  info$column_names <- colnames(X)
  diagnostics <- .mb_basis_matrix_diagnostics(X, ctl$rank_tol)
  diagnostics$cell_counts <- cell_counts
  diagnostics$minimum_cell_count <- min(cell_counts)
  diagnostics$prespecified_support <- !is.null(support)
  diagnostics$continuous <- continuous_diagnostics
  diagnostics$bounded <- !length(continuous) || all(vapply(continuous_basis,
    function(x) identical(x$basis, "bounded_ns"), logical(1L)))
  diagnostics$moment_requirement <- if (diagnostics$bounded)
    "All instrument tensor coordinates are bounded." else
    "Unbounded tensor coordinates require the corresponding joint second moments; marginal moment conditions alone are insufficient."
  list(X = X, info = info, diagnostics = diagnostics)
}

.mb_instrument_predict <- function(object, W) {
  info <- .mb_basis_info(object, "instrument")
  W <- .mb_instrument_frame(W, info$variables, allow_empty = TRUE)
  if (length(info$categorical)) {
    key <- .mb_cell_keys(W[, info$categorical, drop = FALSE], info$category_levels)
    index <- match(key, info$cell_keys)
    if (anyNA(index)) .mb_basis_stop("Prediction contains joint instrument cells absent from the training support.")
    X <- matrix(0, nrow(W), length(info$cell_keys))
    if (nrow(W)) X[cbind(seq_len(nrow(W)), index)] <- 1
    colnames(X) <- paste0("cell_", seq_along(info$cell_keys))
  } else {
    X <- matrix(1, nrow(W), 1L, dimnames = list(NULL, "constant"))
  }
  for (name in info$continuous) {
    component <- .mb_basis_predict(info$continuous_basis[[name]], W[[name]])
    colnames(component) <- paste0(name, "[", colnames(component), "]")
    X <- .mb_row_tensor(X, component)
  }
  if (any(!is.finite(X))) .mb_basis_stop("Instrument tensor basis produced nonfinite coordinates.")
  X
}
