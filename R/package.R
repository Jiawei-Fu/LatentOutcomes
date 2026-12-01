#' Treatment Effects with Latent Outcomes
#'
#' Estimate treatment effects on the scale of a prespecified benchmark
#' measurement using cross-fitted bridges and either jointly optimized NSI
#' corrections or GMM aggregation of orthogonal scores. See [estlatent_nsi()],
#' [estlatent_gmm()], and [simulate_nsi()] for example data.
#'
#' @references Fu, J. and Green, D. P. (2026). Nonparametric Identification
#'   and Estimation of Causal Effects on Latent Outcomes.
#'   \doi{10.48550/arXiv.2604.08681}.
#' @importFrom stats coef confint nobs predict setNames summary.lm vcov
#' @importFrom utils head tail
#' @keywords internal
"_PACKAGE"
