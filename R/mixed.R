# mixed.R
# R interface for the two-level simplex mixed model with variable dispersion.

# Internal: parse a random-effects specification `~ terms | group` into a
# one-sided random-effects formula and the grouping variable name.
.parse_random <- function(random) {
  if (!inherits(random, "formula") || length(random) != 2L) {
    stop("'random' must be a one-sided formula such as ~ 1 + x1 | group.",
         call. = FALSE)
  }
  bar <- random[[2L]]
  if (!(is.call(bar) && identical(bar[[1L]], as.name("|")))) {
    stop("'random' must contain a single grouping bar, e.g. ~ 1 + x1 | group.",
         call. = FALSE)
  }
  re_expr <- bar[[2L]]
  grp_expr <- bar[[3L]]
  if (is.call(re_expr) && identical(re_expr[[1L]], as.name("|"))) {
    stop("Only one grouping factor is supported (two-level nesting).",
         call. = FALSE)
  }
  if (!is.name(grp_expr)) {
    stop("The grouping factor must be a single variable, e.g. ~ 1 + x1 | group.",
         call. = FALSE)
  }
  env <- environment(random)
  if (is.null(env)) env <- parent.frame()
  re_formula <- stats::reformulate(deparse1(re_expr), env = env)
  if (!is.null(attr(stats::terms(re_formula), "offset"))) {
    stop("offset() terms are not supported in 'random'; place offsets in 'formula' instead.",
         call. = FALSE)
  }
  list(
    re_formula = re_formula,
    group = as.character(grp_expr)
  )
}


# Internal: assemble the response, the three design matrices (mean X,
# dispersion W, random Z) and the grouping factor from one shared model frame,
# so that subsetting, NA handling, factor levels and contrasts are aligned
# across all model parts.
.build_simplex_mixed_matrices <- function(formula, random, data,
                                          subset = NULL, na.action = stats::na.omit,
                                          weights = NULL) {
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required. Install it with install.packages('Formula').",
         call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula such as y ~ x1 + x2 | z1.", call. = FALSE)
  }

  Fu <- Formula::Formula(formula)
  dims <- length(Fu)
  if (dims[1L] != 1L) {
    stop("The model must contain exactly one response component.", call. = FALSE)
  }
  if (dims[2L] < 1L || dims[2L] > 2L) {
    stop("Use one or two RHS components: y ~ mean_terms | dispersion_terms.",
         call. = FALSE)
  }
  has_dispersion <- dims[2L] == 2L

  re <- .parse_random(random)

  # One combined Formula: y ~ mean | dispersion | random | group. Building a
  # single model frame guarantees identical row dropping across all four parts.
  mean_f <- stats::formula(Fu, lhs = 1L, rhs = 1L)
  disp_f <- if (has_dispersion) stats::formula(Fu, lhs = 0L, rhs = 2L) else ~1
  re_env <- environment(re$re_formula)
  if (is.null(re_env)) re_env <- parent.frame()
  grp_f <- stats::reformulate(re$group, env = re_env)
  Fc <- Formula::as.Formula(mean_f, disp_f, re$re_formula, grp_f)

  mf <- .simplex_model_frame(Fc, data = data, subset = subset,
                             na.action = na.action, weights = weights)
  if (nrow(mf) == 0L) {
    stop("0 (non-NA) cases.", call. = FALSE)
  }

  response <- Formula::model.part(Fc, data = mf, lhs = 1L, drop = TRUE)
  X <- stats::model.matrix(Fc, data = mf, rhs = 1L)
  W <- stats::model.matrix(Fc, data = mf, rhs = 2L)
  Z <- stats::model.matrix(Fc, data = mf, rhs = 3L)
  grp <- Formula::model.part(Fc, data = mf, rhs = 4L, drop = TRUE)

  if (anyNA(X) || anyNA(W) || anyNA(Z) || anyNA(grp)) {
    stop("Missing values in predictors or grouping factor are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }

  if (!is.numeric(response)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  response <- as.numeric(response)
  if (any(!is.finite(response)) || any(response <= 0 | response >= 1)) {
    stop("All response values must be finite and strictly inside (0, 1).", call. = FALSE)
  }
  if (ncol(Z) < 1L) {
    stop("The random-effects design must contain at least one term.", call. = FALSE)
  }

  storage.mode(X) <- "double"
  storage.mode(W) <- "double"
  storage.mode(Z) <- "double"

  mf_terms <- stats::terms(mf)
  tm <- .simplex_attach_predvars(stats::terms(Fc, rhs = 1L), mf_terms)
  td <- .simplex_attach_predvars(stats::terms(Fc, rhs = 2L), mf_terms)
  tr <- .simplex_attach_predvars(stats::terms(Fc, rhs = 3L), mf_terms)

  n_obs <- nrow(X)
  offset_mu <- .simplex_check_offset(.simplex_offset(tm, mf), n_obs, "mean")
  offset_phi <- .simplex_check_offset(.simplex_offset(td, mf), n_obs, "dispersion")
  w_obs <- .simplex_check_weights(stats::model.weights(mf), n_obs)

  group <- droplevels(as.factor(grp))

  list(
    formula = Fu,
    random = random,
    combined = Fc,
    model = mf,
    y = response,
    X = X, W = W, Z = Z,
    weights = w_obs,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    group = group,
    group_name = re$group,
    terms_mean = tm,
    terms_dispersion = td,
    terms_random = tr,
    xlevels_mean = stats::.getXlevels(tm, mf),
    xlevels_dispersion = stats::.getXlevels(td, mf),
    xlevels_random = stats::.getXlevels(tr, mf),
    contrasts_mean = attr(X, "contrasts"),
    contrasts_dispersion = attr(W, "contrasts"),
    contrasts_random = attr(Z, "contrasts"),
    has_dispersion_formula = has_dispersion
  )
}


# Internal: starting values c(beta, gamma, omega). Fixed effects reuse the
# marginal offset-aware starting values; omega starts from Sigma0 = 0.1 * I.
.simplex_mixed_start <- function(y, X, W, Z, link, offset_mu = NULL,
                                 offset_phi = NULL, n_threads = 1L,
                                 weights = NULL) {
  fixed <- .simplex_start(
    y, X, W,
    link = link,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    n_threads = n_threads,
    weights = weights
  )
  q <- ncol(Z)
  Sigma0 <- diag(0.1, q, q)
  D0 <- t(chol(Sigma0))
  omega0 <- simplex_mixed_omega_from_D_cpp(D0)
  c(fixed, as.numeric(omega0))
}


# Internal: labels for the packed omega (variance-component) parameters, in the
# same column-major lower-triangular order used by the C++ backend.
.omega_labels <- function(re_names) {
  q <- length(re_names)
  labs <- character(0)
  for (j in seq_len(q)) {
    labs <- c(labs, if (q == 1L) paste0("logsd.", re_names[j])
                    else paste0("logchol.", re_names[j], ".", re_names[j]))
    for (r in seq_len(q)[-seq_len(j)]) {
      labs <- c(labs, paste0("chol.", re_names[r], ".", re_names[j]))
    }
  }
  labs
}


#' Fast Simplex Mixed-Effects Regression with Variable Dispersion
#'
#' @description
#' Fits a two-level (nested) simplex mixed model for continuous proportions in
#' the open interval \eqn{(0, 1)} by maximum marginal likelihood (ML) or
#' restricted maximum likelihood (REML), using adaptive Gauss-Hermite
#' quadrature (AGHQ). Conditional on a cluster random effect
#' \eqn{b_j \sim N_q(0, \Sigma)},
#' \deqn{y_{ij} \mid b_j \sim \mathrm{Simplex}(\mu_{ij}, \phi_{ij}), \quad
#'       g(\mu_{ij}) = x_{ij}^\top\beta + z_{ij}^\top b_j, \quad
#'       \log\phi_{ij} = w_{ij}^\top\gamma.}
#' The fixed-effects mean and dispersion submodels use the same multi-part
#' \pkg{Formula} interface as [fastsimplexreg()]; the random effects and the
#' grouping factor are given through `random`.
#'
#' @details
#' The marginal likelihood integrates the cluster random effects out with AGHQ
#' (`nAGQ` points per dimension). `nAGQ = 1` is the Laplace approximation and
#' is accepted with a warning: because the analytic score is the score of the
#' exact marginal likelihood rather than of the `nAGQ`-point quadrature,
#' `nAGQ >= 5` is recommended and `nAGQ >= 11` should be used for inference.
#' The per-cluster inner mode-finding, quadrature and analytic score are
#' implemented in C++ (`RcppArmadillo`, `BLAS`) and parallelized over clusters
#' with OpenMP, so the fit scales to large nested data sets. The random-effect
#' covariance \eqn{\Sigma = D D^\top} is estimated on an unconstrained
#' log-Cholesky scale, guaranteeing a positive-definite estimate.
#'
#' With `type = "REML"`, the dispersion coefficients and the variance
#' components, \eqn{\psi = (\gamma, \omega)}, maximize the restricted
#' log-likelihood
#' \deqn{\ell_R(\psi) = \ell_m\{\hat\beta(\psi), \psi\} -
#'       \frac{1}{2} \log \det H_{\beta\beta}\{\hat\beta(\psi), \psi\},}
#' where \eqn{\ell_m} is the AGHQ marginal log-likelihood,
#' \eqn{\hat\beta(\psi)} maximizes \eqn{\ell_m(\beta, \psi)} over
#' \eqn{\beta}, and \eqn{H_{\beta\beta} = -\partial^2 \ell_m / \partial\beta
#' \partial\beta^\top} is the observed fixed-effect information, obtained by
#' central differences of the analytic score. \eqn{\ell_R} is the Laplace
#' approximation, under a flat prior on \eqn{\beta}, of
#' \eqn{\log \int L_m(\beta, \psi)\, d\beta}: the Cox and Reid (1987)
#' adjusted profile likelihood, which reduces to the REML criterion of Patterson
#' and Thompson (1971) in the linear mixed model. The constant
#' \eqn{(p/2) \log(2\pi)} is omitted, as in [fastsimplexreg()]. The random
#' effects remain integrated by AGHQ; only \eqn{\beta} is integrated by the
#' Laplace approximation. \eqn{\ell_R} is maximized by BFGS over \eqn{\psi},
#' solving for \eqn{\hat\beta(\psi)} by Newton iterations at each step. Its
#' gradient is the total derivative of \eqn{\ell_R} along
#' \eqn{\hat\beta(\psi)}, combining the analytic marginal score with central
#' differences. The reported \eqn{\hat\beta} is \eqn{\hat\beta(\hat\psi)}.
#' The covariance of \eqn{\hat\psi}, \eqn{V_\psi}, is the inverse of a
#' finite-difference Hessian of \eqn{-\ell_R}. With
#' \eqn{J = \partial\hat\beta / \partial\psi^\top =
#' -H_{\beta\beta}^{-1} H_{\beta\psi}} at \eqn{\hat\psi}, where
#' \eqn{H_{\beta\psi} = -\partial^2 \ell_m / \partial\beta \partial\psi^\top}
#' is obtained by central differences of the analytic score, the delta method gives
#' \eqn{\mathrm{Var}(\hat\beta) = H_{\beta\beta}^{-1} + J V_\psi J^\top} and
#' \eqn{\mathrm{Cov}(\hat\beta, \hat\psi) = J V_\psi}, which account for
#' the estimation of \eqn{\psi}. ML estimates of the variance components can
#' be biased in small samples (Bonat et al., 2018), and REML adjusts for the
#' estimation of \eqn{\beta}. `logLik`, `AIC` and `BIC` use the marginal
#' log-likelihood at the REML estimates, and the value of \eqn{\ell_R} is
#' stored as `reml_logLik`.
#' A REML fit takes markedly longer than an ML fit of the same model.
#'
#' This function supports a single grouping factor (two-level nesting), Gaussian
#' random effects in the mean submodel, and fixed-effect (variable) dispersion.
#'
#' Columns of the mean or dispersion design that are linear combinations of
#' earlier columns (aliased) are detected using pivoted QR as in [stats::lm()],
#' reported in a warning and omitted from the numerical optimization. Their
#' coefficients and standard errors are reported as `NA`, while `vcov` and
#' `hessian` cover the estimable parameters only. For REML fits `hessian` is
#' the information matrix whose inverse is the delta-method covariance
#' described above.
#'
#' @param formula A multi-part formula `y ~ mean_terms | dispersion_terms`. When
#'   the dispersion part is omitted the dispersion is constant. Each part may
#'   carry its own `offset()` term, added to the linear predictor of that
#'   submodel on its own link scale, kept separate per submodel and rebuilt from
#'   `newdata` in [predict.simplex_fast_mixed()].
#' @param data A `data.frame` (or object coercible to one) containing the
#'   response, covariates and grouping factor.
#' @param random A one-sided formula giving the random-effects design and the
#'   grouping factor, `~ z1 + z2 | group` (lme4-style bar). `~ 1 | group` is a
#'   random intercept; `~ 1 + x1 | group` a random intercept and slope. Offset
#'   terms are not permitted in `random`.
#' @param link Mean link: one of `"logit"`, `"probit"`, `"cloglog"`, `"neglog"`,
#'   `"loglog"` (alias for `"neglog"`) or `"cauchit"`. The dispersion uses a log
#'   link.
#' @param nAGQ Number of adaptive Gauss-Hermite quadrature points per random-
#'   effect dimension. Values below 5 are accepted with a warning (`nAGQ = 1` is
#'   the Laplace approximation). The default is `11L`; the tensor grid has
#'   `nAGQ^q` nodes per cluster, and the call stops when that exceeds `1e5`.
#' @param start Optional starting vector `c(beta, gamma, omega)`. When `NULL`,
#'   offset-aware link-specific starting values are used. `beta` and `gamma`
#'   correspond to the non-aliased columns of `X` and `W`, so the length is
#'   `ncol(X) + ncol(W) + q * (q + 1) / 2` of the reduced designs.
#' @param maxit Maximum number of BFGS iterations.
#' @param rel_tol Tolerance on the relative change of the objective between two
#'   BFGS iterations, \eqn{|f_{k-1} - f_k| / (1 + |f_{k-1}|)}.
#' @param grad_tol Absolute tolerance on the infinity norm of the gradient of
#'   the negative marginal log-likelihood.
#' @param n_threads Number of OpenMP threads; the loop over clusters is
#'   parallelized. Use `0L` to request all threads available to the backend.
#'   Defaults to `1L`. For higher-dimensional random effects (`q > 3`) with
#'   `n_threads != 1L`, \pkg{RhpcBLASctl} (if installed) temporarily pins BLAS
#'   to one thread during optimization to prevent oversubscription.
#' @param inference Logical; compute the Hessian, covariance matrix and standard
#'   errors.
#' @param hessian_rel_step Relative step for the finite-difference Hessian of
#'   the marginal score (for `type = "REML"`, of its \eqn{\beta} block
#'   \eqn{H_{\beta\beta}}).
#' @param inner_maxit Maximum iterations of the per-cluster inner solver.
#'   Must be at least `10L` so the inner solver reaches the posterior mode.
#' @param inner_tol Convergence tolerance of the inner solver.
#' @param trace Logical; print optimizer progress.
#' @param subset Optional expression selecting a subset of observations,
#'   evaluated inside `data` as in [stats::lm()] -- for example
#'   `subset = x1 > 0`. A plain index, logical or row-name vector also works.
#' @param na.action Missing-data handler (such as [stats::na.omit()] or
#'   [stats::na.exclude()]).
#' @param model,x,y Logical; store the model frame, the design matrices, and the
#'   response in the fitted object. The stored mean and dispersion designs are
#'   the full ones, aliased columns included.
#' @param control Optional control list created by [fastsimplexreg.control()].
#'   When supplied, its entries supply defaults for `maxit`, `rel_tol`,
#'   `grad_tol`, `n_threads`, `inference`, `hessian_rel_step`, `inner_maxit`,
#'   `inner_tol` and `trace` unless overridden by explicit arguments in the
#'   call.
#' @param weights Optional non-negative finite prior observation weights with
#'   strictly positive sum, evaluated inside `data` first and then in the
#'   calling frame (matching [stats::lm()] and [stats::glm()]) and aligned with
#'   `subset` and `na.action`.
#' @param type Character string selecting the estimation criterion: `"ML"`
#'   (default, maximum marginal likelihood) or `"REML"` (restricted maximum
#'   likelihood; see Details).
#'
#' @return An object of S3 class `"simplex_fast_mixed"`: a list whose main
#'   components are `coefficients` (a list with the `mean` and `dispersion`
#'   fixed-effect estimates), `par` (the full vector `c(beta, gamma, omega)`,
#'   with `NA` for aliased coefficients), `aliased` (a named logical over the
#'   fixed-effect parameters, `TRUE` where aliased), `omega` (the packed
#'   log-Cholesky parameters), `D` (the Cholesky factor) and `Sigma` (the
#'   estimated random-effect covariance), `ranef` (the empirical-Bayes modes, a
#'   groups-by-`q` matrix) with `ranef.postvar`, `standard_errors` (full length,
#'   `NA` for aliased coefficients), `vcov` and `hessian` (over the estimable
#'   parameters only), `inference`, `fitted.values` (means conditional on the
#'   random-effect modes), `dispersion.values`, `linear.predictors`,
#'   `residuals` (response residuals), `pseudo.r.squared` (squared correlation
#'   between \eqn{g(y)} and the conditional mean linear predictor
#'   \eqn{\hat\eta_\mu}, following Ferrari and Cribari-Neto, 2004; `0` when
#'   \eqn{\hat\eta_\mu} is constant), `logLik` (the marginal log-likelihood),
#'   `estimation_type` (`"ML"` or `"REML"`), `reml_logLik` (the maximized
#'   \eqn{\ell_R} for REML fits, `NULL` otherwise), `AIC`, `BIC`, `nobs`,
#'   `ngrps`, `groups`, `nAGQ`, `q`, `df` (the number of estimable parameters),
#'   `df.residual`, `convergence`, `message`, `iterations`, `gradient` (of the
#'   negative marginal log-likelihood; for REML fits, its \eqn{\beta} block
#'   followed by the gradient of \eqn{-\ell_R} in \eqn{\psi}), the `offset`
#'   applied to each submodel and the
#'   stored `terms`/`design` metadata used for prediction. The same inference
#'   diagnostics as [fastsimplexreg()] are stored: `vcov_rank`, `vcov_pseudo`,
#'   `vcov_eigenvalues`, `vcov_condition` and `n_saturated`.
#'
#' @references
#' Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric models on
#' the simplex. *Journal of Multivariate Analysis*, **39**(1), 106--116.
#' \doi{10.1016/0047-259X(91)90008-P}
#'
#' Bonat, W. H., Lopes, J. E., Shimakura, S. E. and Ribeiro Jr., P. J. (2018).
#' Likelihood analysis for a class of simplex mixed models.
#' *Chilean Journal of Statistics*, **9**(2), 3--17.
#'
#' Cox, D. R. and Reid, N. (1987).
#' Parameter orthogonality and approximate conditional inference.
#' *Journal of the Royal Statistical Society: Series B (Methodological)*,
#' **49**(1), 1--39.
#' \doi{10.1111/j.2517-6161.1987.tb01422.x}
#'
#' Ferrari, S. L. P. and Cribari-Neto, F. (2004).
#' Beta regression for modelling rates and proportions.
#' *Journal of Applied Statistics*, **31**(7), 799--815.
#' \doi{10.1080/0266476042000214501}
#'
#' Patterson, H. D. and Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. *Biometrika*, **58**(3),
#' 545--554. \doi{10.1093/biomet/58.3.545}
#'
#' Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the log-likelihood
#' function in the nonlinear mixed-effects model. *Journal of Computational and
#' Graphical Statistics*, **4**(1), 12--35.
#' \doi{10.1080/10618600.1995.10474663}
#'
#' @seealso [fastsimplexreg()], [fastsimplexreg.control()], [fixef()],
#'   [ranef()], [VarCorr()]
#'
#' @examples
#' set.seed(1)
#' J <- 60; nj <- 8; n <- J * nj
#' dat <- data.frame(
#'   g  = factor(rep(seq_len(J), each = nj)),
#'   x1 = rnorm(n),
#'   z1 = rnorm(n)
#' )
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' mu <- simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit")
#' dat$y <- rsimplex(n, mu, exp(-0.4 + 0.3 * dat$z1))
#' fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' summary(fit)
#' VarCorr(fit)
#'
#' # Restricted maximum likelihood for the dispersion and variance components.
#' fit_reml <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
#'                                 nAGQ = 7, n_threads = 1, type = "REML")
#' VarCorr(fit_reml)
#'
#' # Real data: gasoline yield with a random intercept per crude-oil batch.
#' if (requireNamespace("betareg", quietly = TRUE)) {
#'   data("GasolineYield", package = "betareg")
#'   gy <- fastsimplexregmixed(yield ~ temp, random = ~ 1 | batch,
#'                             data = GasolineYield, link = "logit", nAGQ = 15)
#'   summary(gy)
#' }
#'
#' @export
fastsimplexregmixed <- function(
    formula,
    data,
    random,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    nAGQ = 11L,
    start = NULL,
    maxit = 300L,
    rel_tol = 1e-9,
    grad_tol = 1e-6,
    n_threads = 1L,
    inference = TRUE,
    hessian_rel_step = 1e-5,
    inner_maxit = 50L,
    inner_tol = 1e-8,
    trace = FALSE,
    subset = NULL,
    na.action = stats::na.omit,
    model = TRUE,
    x = FALSE,
    y = TRUE,
    control = NULL,
    weights = NULL,
    type = c("ML", "REML")) {

  if (missing(random)) {
    stop("'random' must be supplied, e.g. random = ~ 1 | group.", call. = FALSE)
  }

  if (!is.null(control)) {
    control <- .simplex_check_control_obj(control)
    if (missing(maxit)) maxit <- control$maxit
    if (missing(rel_tol)) rel_tol <- control$rel_tol
    if (missing(grad_tol)) grad_tol <- control$grad_tol
    if (missing(n_threads)) n_threads <- control$n_threads
    if (missing(inference)) inference <- control$inference
    if (missing(hessian_rel_step)) hessian_rel_step <- control$hessian_rel_step
    if (missing(inner_maxit)) inner_maxit <- control$inner_maxit
    if (missing(inner_tol)) inner_tol <- control$inner_tol
    if (missing(trace)) trace <- control$trace
  }

  type <- match.arg(type)
  n_threads <- .simplex_check_threads(n_threads)
  ctrl <- .simplex_check_control(
    maxit = maxit,
    rel_tol = rel_tol,
    grad_tol = grad_tol,
    hessian_rel_step = hessian_rel_step,
    inner_tol = inner_tol
  )

  nAGQ_in <- nAGQ
  nAGQ <- as.integer(nAGQ)
  if (length(nAGQ) != 1L || is.na(nAGQ) || nAGQ < 1L) {
    stop("'nAGQ' must be a single positive integer.", call. = FALSE)
  }
  if (length(nAGQ_in) == 1L && is.numeric(nAGQ_in) && !is.na(nAGQ_in) &&
      nAGQ_in != nAGQ) {
    warning("'nAGQ' was truncated from ", format(nAGQ_in), " to ", nAGQ, ".",
            call. = FALSE)
  }
  if (nAGQ < 5L) {
    warning("nAGQ = ", nAGQ, " is below the supported minimum of 5. The ",
            "analytic gradient approximates the score of the exact marginal ",
            "likelihood rather than the ", nAGQ, "-point quadrature, so the ",
            "optimizer may stop early and standard errors may be unreliable. ",
            "Use nAGQ >= 5, and nAGQ >= 11 for inference.",
            call. = FALSE)
  }

  inner_maxit <- as.integer(inner_maxit)
  if (length(inner_maxit) != 1L || is.na(inner_maxit) || inner_maxit < 1L) {
    stop("'inner_maxit' must be a single positive integer.", call. = FALSE)
  }
  if (inner_maxit < 10L) {
    stop("'inner_maxit' must be at least 10 so the inner solver reaches the ",
         "posterior mode before the AGHQ expansion is formed.", call. = FALSE)
  }

  link_spec <- .normalize_simplex_link(link)
  data <- .simplex_check_data(data)
  subset_idx <- .simplex_eval_subset(substitute(subset), data, parent.frame())
  weights_vec <- .simplex_eval_weights(substitute(weights), data, parent.frame())
  design <- .build_simplex_mixed_matrices(
    formula = formula,
    random = random,
    data = data,
    subset = subset_idx,
    na.action = na.action,
    weights = weights_vec
  )

  response <- design$y
  X <- design$X
  W <- design$W
  Z <- design$Z
  group <- design$group

  alias <- .simplex_check_alias(X, W)
  alias_x <- alias$x
  alias_w <- alias$z
  X_full <- X
  W_full <- W
  X <- X[, !alias_x, drop = FALSE]
  W <- W[, !alias_w, drop = FALSE]
  p <- ncol(X)
  r <- ncol(W)
  q <- ncol(Z)
  J <- nlevels(group)
  m <- q * (q + 1L) / 2L
  n <- length(response)

  n_nodes <- nAGQ^q
  if (n_nodes > 1e5) {
    stop("The adaptive quadrature grid would have nAGQ^q = ", format(n_nodes),
         " nodes per cluster (q = ", q, " random effects, nAGQ = ", nAGQ,
         "). Reduce 'nAGQ' or the number of random-effect terms.", call. = FALSE)
  }
  if (q > 3L) {
    warning("q = ", q, " random-effect terms: adaptive Gauss-Hermite quadrature ",
            "is intended for q <= 3. Estimation may be slow and less accurate.",
            call. = FALSE)
  }

  if (J < 2L) {
    stop("The grouping factor '", design$group_name, "' has ", J,
         " level(s). A random effect needs at least 2 sampled levels.",
         call. = FALSE)
  }
  gi <- as.integer(group)
  grp_sizes <- tabulate(gi, nbins = J)
  if (all(grp_sizes <= 1L)) {
    warning("Every cluster of '", design$group_name, "' contains a single ",
            "observation, so the random effect is not separable from the ",
            "residual variation. The variance component will collapse towards ",
            "zero and its standard error is meaningless.", call. = FALSE)
  } else if (min(grp_sizes) < q) {
    warning(sum(grp_sizes < q), " of ", J, " cluster(s) of '",
            design$group_name, "' have fewer than q = ", q, " observations, ",
            "so their random effects are not identified by their own data ",
            "alone and rest entirely on the shrinkage towards Sigma.",
            call. = FALSE)
  }

  # Group-contiguous ordering and CSR offsets in O(N). Skip copying when
  # observations are already grouped in factor-level order.
  starts <- as.integer(c(0L, cumsum(grp_sizes)))
  already_sorted <- !is.unsorted(gi)
  if (already_sorted) {
    ord <- seq_len(n)
    inv_ord <- ord
    y_ord <- response
    off_mu_ord <- design$offset_mu
    off_phi_ord <- design$offset_phi
    w_ord <- design$weights
    X_ord <- X
    W_ord <- W
    Z_ord <- Z
  } else {
    ord <- order(gi, method = "radix")
    inv_ord <- integer(n)
    inv_ord[ord] <- seq_len(n)
    y_ord <- response[ord]
    off_mu_ord <- if (is.null(design$offset_mu)) NULL else design$offset_mu[ord]
    off_phi_ord <- if (is.null(design$offset_phi)) NULL else design$offset_phi[ord]
    w_ord <- if (is.null(design$weights)) NULL else design$weights[ord]
    X_ord <- X[ord, , drop = FALSE]
    W_ord <- W[ord, , drop = FALSE]
    Z_ord <- Z[ord, , drop = FALSE]
    storage.mode(X_ord) <- storage.mode(W_ord) <- storage.mode(Z_ord) <- "double"
  }

  if (is.null(start)) {
    start <- .simplex_mixed_start(
      response, X, W, Z,
      link = link_spec$name,
      offset_mu = design$offset_mu,
      offset_phi = design$offset_phi,
      n_threads = n_threads,
      weights = design$weights
    )
  } else {
    start <- as.numeric(start)
  }
  if (length(start) != p + r + m || any(!is.finite(start))) {
    stop("'start' must be a finite numeric vector of length ncol(X) + ncol(W) + q(q+1)/2, ",
         "counting only the non-aliased columns of X and W.", call. = FALSE)
  }

  # Pin BLAS threads only when q > 3 (where Armadillo delegates per-cluster
  # linear algebra to BLAS) and OpenMP uses multiple threads.
  if (q > 3L && n_threads != 1L && requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    .blas_old <- try(RhpcBLASctl::blas_get_num_procs(), silent = TRUE)
    if (!inherits(.blas_old, "try-error") && is.numeric(.blas_old) &&
        length(.blas_old) == 1L && !is.na(.blas_old) && .blas_old >= 1L) {
      on.exit(try(RhpcBLASctl::blas_set_num_threads(.blas_old), silent = TRUE),
              add = TRUE)
      try(RhpcBLASctl::blas_set_num_threads(1L), silent = TRUE)
    }
  }

  if (type == "REML") {
    # REML: BFGS over (gamma, omega) on l_R, with beta profiled out at each step.
    opt <- simplex_mixed_reml_cpp(
      start = start, y = y_ord, X = X_ord, Z = Z_ord, W = W_ord,
      starts = starts, q = as.integer(q), mean_link = link_spec$id,
      nAGQ = nAGQ, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
      grad_tol = ctrl$grad_tol, n_threads = n_threads,
      inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
      trace = isTRUE(trace), off_mu_ = off_mu_ord, off_phi_ = off_phi_ord,
      weights_ = w_ord, rel_step = ctrl$hessian_rel_step,
      hessian = isTRUE(inference)
    )
    reml_logLik <- -as.numeric(opt$reml_value)
  } else {
    opt <- simplex_mixed_bfgs_cpp(
      start = start, y = y_ord, X = X_ord, Z = Z_ord, W = W_ord,
      starts = starts, q = as.integer(q), mean_link = link_spec$id,
      nAGQ = nAGQ, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
      grad_tol = ctrl$grad_tol, n_threads = n_threads,
      inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
      trace = isTRUE(trace), off_mu_ = off_mu_ord, off_phi_ = off_phi_ord,
      weights_ = w_ord
    )
    reml_logLik <- NULL
  }

  theta <- as.numeric(opt$par)
  omega <- theta[p + r + seq_len(m)]

  re_names <- colnames(Z)
  D <- simplex_mixed_D_from_omega_cpp(omega, as.integer(q))
  Sigma <- D %*% t(D)
  dimnames(Sigma) <- list(re_names, re_names)

  # Reuse modes and posterior covariances computed at the optimum when available.
  if (!is.null(opt$b) && !is.null(opt$postvar) &&
      is.matrix(opt$b) && nrow(opt$b) == J && ncol(opt$b) == q) {
    re <- list(b = opt$b, postvar = opt$postvar)
  } else {
    re <- simplex_mixed_ranef_cpp(
      theta, y_ord, X_ord, Z_ord, W_ord, starts,
      as.integer(q), link_spec$id, n_threads,
      inner_maxit, ctrl$inner_tol,
      off_mu_ = off_mu_ord, off_phi_ = off_phi_ord,
      weights_ = w_ord
    )
  }
  ranef_mat <- re$b
  dimnames(ranef_mat) <- list(levels(group), re_names)

  pred <- simplex_mixed_predict_cpp(
    theta, X_ord, Z_ord, W_ord, starts,
    as.integer(q), re$b, link_spec$id, TRUE,
    off_mu_ = off_mu_ord, off_phi_ = off_phi_ord,
    n_threads = n_threads
  )
  mu_ord <- as.numeric(pred$mu)
  phi_ord <- as.numeric(pred$phi)
  eta_mu_ord <- as.numeric(pred$eta_mu)
  eta_phi_ord <- as.numeric(pred$eta_phi)
  if (already_sorted) {
    mu <- mu_ord
    phi <- phi_ord
    eta_mu <- eta_mu_ord
    eta_phi <- eta_phi_ord
  } else {
    mu <- mu_ord[inv_ord]
    phi <- phi_ord[inv_ord]
    eta_mu <- eta_mu_ord[inv_ord]
    eta_phi <- eta_phi_ord[inv_ord]
  }

  logLik_value <- -as.numeric(opt$value)
  k <- length(theta)

  par_names <- c(.simplex_par_names(colnames(X), colnames(W)),
                 .omega_labels(re_names))
  names(theta) <- par_names
  aliased <- c(alias_x, alias_w)
  names(aliased) <- .simplex_par_names(colnames(X_full), colnames(W_full))
  par_names_full <- c(names(aliased), .omega_labels(re_names))
  est_mask <- c(!aliased, rep(TRUE, m))
  p_full <- ncol(X_full)
  r_full <- ncol(W_full)

  converged <- as.integer(opt$convergence) == 0L
  if (!converged) {
    warning("fastsimplexregmixed() did not converge (code ", opt$convergence, ": ",
            opt$message, "). Estimates and standard errors are unreliable; try a ",
            "larger 'nAGQ' or different starting values.", call. = FALSE)
  }

  vc <- NULL
  se <- stats::setNames(rep(NA_real_, k), par_names)
  hessian <- NULL
  vcov_rank <- NA_integer_
  vcov_pseudo <- NA
  vcov_eigenvalues <- NULL
  vcov_condition <- NA_real_

  if (isTRUE(inference) && converged && type == "REML") {
    # Information whose inverse is the delta-method covariance of
    # (beta_hat(psi_hat), psi_hat): with J = d beta_hat / d psi,
    # Var(beta) = H_bb^{-1} + J V_psi J', Cov(beta, psi) = J V_psi.
    k_psi <- k - p
    ib <- seq_len(p)
    ip <- p + seq_len(k_psi)
    hessian <- matrix(0, k, k)
    hessian[ip, ip] <- opt$hessian_psi
    if (p > 0L) {
      Hbb <- opt$H_bb
      Jb <- opt$dbeta_dpsi
      HJ <- Hbb %*% Jb
      hessian[ib, ib] <- Hbb
      hessian[ib, ip] <- -HJ
      hessian[ip, ib] <- -t(HJ)
      hessian[ip, ip] <- hessian[ip, ip] + t(Jb) %*% HJ
    }
    dimnames(hessian) <- list(par_names, par_names)

    inf <- .simplex_vcov(hessian, par_names, what = "fastsimplexregmixed()")
    vc <- inf$vcov
    se <- inf$se
    vcov_rank <- inf$rank
    vcov_pseudo <- inf$pseudo
    vcov_eigenvalues <- inf$eigenvalues
    vcov_condition <- inf$condition
  } else if (isTRUE(inference) && converged) {
    hessian <- simplex_mixed_hessian_fd_cpp(
      theta = theta, y = y_ord, X = X_ord, Z = Z_ord, W = W_ord,
      starts = starts, q = as.integer(q), mean_link = link_spec$id, nAGQ = nAGQ,
      rel_step = ctrl$hessian_rel_step, n_threads = n_threads,
      inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
      off_mu_ = off_mu_ord, off_phi_ = off_phi_ord,
      b_init_ = re$b, weights_ = w_ord
    )
    dimnames(hessian) <- list(par_names, par_names)

    inf <- .simplex_vcov(hessian, par_names, what = "fastsimplexregmixed()")
    vc <- inf$vcov
    se <- inf$se
    vcov_rank <- inf$rank
    vcov_pseudo <- inf$pseudo
    vcov_eigenvalues <- inf$eigenvalues
    vcov_condition <- inf$condition
  }

  theta_full <- stats::setNames(rep(NA_real_, length(par_names_full)), par_names_full)
  theta_full[est_mask] <- theta
  se_full <- stats::setNames(rep(NA_real_, length(par_names_full)), par_names_full)
  se_full[est_mask] <- se

  .warn_saturated(opt$n_saturated, n, what = "fastsimplexregmixed()")

  obs_names <- rownames(design$model)
  na_act <- attr(design$model, "na.action")
  pseudo_r2 <- .simplex_pseudo_r2(
    y = response,
    eta_mu = eta_mu,
    link = link_spec$name,
    n_threads = n_threads,
    weights = design$weights
  )
  prior_weights <- if (is.null(design$weights)) {
    NULL
  } else {
    stats::setNames(design$weights, obs_names)
  }

  out <- list(
    call = match.call(),
    formula = design$formula,
    random = random,
    link = list(mean = link_spec$name, dispersion = "log"),
    estimation_type = type,
    reml_logLik = reml_logLik,
    prior.weights = prior_weights,
    coefficients = list(
      mean = stats::setNames(theta_full[seq_len(p_full)], colnames(X_full)),
      dispersion = stats::setNames(theta_full[p_full + seq_len(r_full)],
                                   colnames(W_full))
    ),
    par = theta_full,
    aliased = aliased,
    omega = stats::setNames(omega, .omega_labels(re_names)),
    D = D,
    Sigma = Sigma,
    ranef = ranef_mat,
    ranef.postvar = re$postvar,
    standard_errors = se_full,
    vcov = vc,
    vcov_rank = vcov_rank,
    vcov_pseudo = vcov_pseudo,
    vcov_eigenvalues = vcov_eigenvalues,
    vcov_condition = vcov_condition,
    n_saturated = as.integer(opt$n_saturated),
    hessian = hessian,
    inference = isTRUE(inference),
    na.action = na_act,
    fitted.values = stats::setNames(mu, obs_names),
    dispersion.values = stats::setNames(phi, obs_names),
    linear.predictors = list(
      mean = stats::setNames(eta_mu, obs_names),
      dispersion = stats::setNames(eta_phi, obs_names)
    ),
    residuals = stats::setNames(response - mu, obs_names),
    pseudo.r.squared = pseudo_r2,
    logLik = logLik_value,
    AIC = -2 * logLik_value + 2 * k,
    BIC = -2 * logLik_value + log(n) * k,
    nobs = n,
    ngrps = J,
    groups = group,
    group_name = design$group_name,
    df = k,
    df.residual = n - k,
    nAGQ = nAGQ,
    q = q,
    convergence = as.integer(opt$convergence),
    message = as.character(opt$message),
    iterations = as.integer(opt$iterations),
    function_evaluations = as.integer(opt$function_evaluations),
    gradient_evaluations = as.integer(opt$gradient_evaluations),
    gradient = stats::setNames(as.numeric(opt$gradient), par_names),
    offset = list(mean = design$offset_mu, dispersion = design$offset_phi),
    terms = list(
      mean = design$terms_mean,
      dispersion = design$terms_dispersion,
      random = design$terms_random
    ),
    design = design[c(
      "terms_mean", "terms_dispersion", "terms_random",
      "xlevels_mean", "xlevels_dispersion", "xlevels_random",
      "contrasts_mean", "contrasts_dispersion", "contrasts_random",
      "group_name", "has_dispersion_formula"
    )],
    order = list(ord = ord, inv_ord = inv_ord, starts = starts),
    inner_maxit = inner_maxit,
    inner_tol = ctrl$inner_tol,
    n_threads = n_threads
  )

  if (isTRUE(model)) out$model <- design$model
  if (isTRUE(x)) out$x <- list(mean = X_full, dispersion = W_full, random = Z)
  if (isTRUE(y)) out$y <- response

  structure(out, class = "simplex_fast_mixed")
}
