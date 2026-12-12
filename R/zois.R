# zois.R
# R interface for Zero/One-Inflated Simplex (ZOIS) regression with variable
# dispersion via exact likelihood factorization into an interior simplex
# submodel and a boundary binary/multinomial logit submodel.


# Internal: name of the boundary link. With both classes present, the linear
# predictors are log(pi0 / pi_int) and log(pi1 / pi_int); with one class this is
# the logit of its probability.
.zois_link_label <- function(has_zero, has_one) {
  if (isTRUE(has_zero) && isTRUE(has_one)) "baseline-category logit" else "logit"
}


# Internal: TRUE when a RHS part is intercept-only without an offset.
.zois_placeholder_part <- function(fml, rhs) {
  tt <- stats::terms(stats::formula(fml, lhs = 0L, rhs = rhs))
  length(attr(tt, "term.labels")) == 0L && is.null(attr(tt, "offset"))
}


# Internal: number of positive-weight observations showing (quasi-)complete
# separation of one boundary class: the fitted probability is within `tol` of 0
# or 1 and its linear predictor eta is undetermined, se(eta) > |eta|. An extreme
# but well-determined eta is not counted. `H` is the boundary information
# matrix and `idx` the columns of the class with design `M`.
.zois_n_separated <- function(prob, eta, M, H, idx, weights = NULL,
                              tol = 1e-8) {
  hit <- is.finite(prob) & (prob < tol | prob > 1 - tol)
  if (!is.null(weights)) hit <- hit & weights > 0
  if (!any(hit)) return(0L)
  sc <- sqrt(diag(H))
  R <- if (all(is.finite(sc)) && all(sc > 0)) {
    tryCatch(chol(H / outer(sc, sc)), error = function(e) NULL)
  }
  if (is.null(R)) return(sum(hit))
  V <- chol2inv(R) / outer(sc, sc)
  Mh <- M[hit, , drop = FALSE]
  se_eta <- sqrt(rowSums((Mh %*% V[idx, idx, drop = FALSE]) * Mh))
  sum(!(se_eta <= abs(eta[hit])))
}


# Internal: assemble aligned response, designs (mean, dispersion, zero, one),
# offsets, and weights from one shared model frame for fastsimplexzois().
.build_simplex_zois_matrices <- function(formula, data, weights_val = NULL,
                                         subset = NULL,
                                         na.action = stats::na.omit) {
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required. Install it with install.packages('Formula').",
         call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula such as y ~ x1 | z1 | w0 | w1.",
         call. = FALSE)
  }

  fml <- Formula::Formula(formula)
  dims <- length(fml)
  if (dims[1L] != 1L) {
    stop("The model must contain exactly one response component.", call. = FALSE)
  }
  if (dims[2L] < 1L || dims[2L] > 4L) {
    stop("Use one to four RHS components: y ~ mu_terms | phi_terms | ",
         "zero_terms | one_terms.", call. = FALSE)
  }

  mf <- .simplex_extra_model_frame(
    fml = fml,
    data = data,
    subset = subset,
    na.action = na.action,
    weights = weights_val
  )
  if (nrow(mf) == 0L) {
    stop("0 (non-NA) cases.", call. = FALSE)
  }

  response <- Formula::model.part(fml, data = mf, lhs = 1L, drop = TRUE)
  if (!is.numeric(response)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  response <- as.numeric(response)
  if (any(!is.finite(response)) || any(response < 0 | response > 1)) {
    stop("All response values must be finite and inside the closed interval [0, 1].",
         call. = FALSE)
  }

  n_obs <- nrow(mf)
  obs_names <- rownames(mf)
  w_mf <- if (!is.null(weights_val)) mf[["(weights)"]] else NULL
  if (!is.null(w_mf) && anyNA(w_mf)) {
    stop("Missing values in weights are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }
  weights_clean <- .simplex_check_weights(w_mf, n_obs)

  # Zero-weight observations do not contribute to the likelihood, so a boundary
  # class is present only if some observation in it has positive weight.
  is_zero <- response == 0
  is_one <- response == 1
  idx_int <- !is_zero & !is_one
  pos_w <- if (is.null(weights_clean)) rep(TRUE, n_obs) else weights_clean > 0
  n_zero <- sum(is_zero & pos_w)
  n_one <- sum(is_one & pos_w)
  n_int <- sum(idx_int & pos_w)
  has_zero <- n_zero > 0L
  has_one <- n_one > 0L

  if (!has_zero && !has_one) {
    warning("fastsimplexzois(): no exact 0 or 1 observations found in the ",
            "response; fitting the interior simplex model only.",
            call. = FALSE)
  }

  mf_terms <- stats::terms(mf)

  # Part 1: mean submodel.
  X <- stats::model.matrix(fml, data = mf, rhs = 1L)
  terms_mean <- .simplex_attach_predvars(stats::terms(fml, rhs = 1L), mf_terms)
  xlevels_mean <- stats::.getXlevels(terms_mean, mf)
  contrasts_mean <- attr(X, "contrasts")
  offset_mu <- .simplex_check_offset(.simplex_offset(terms_mean, mf),
                                     n_obs, "mean")

  # Part 2: dispersion submodel (defaults to | 1).
  has_disp <- dims[2L] >= 2L
  if (has_disp) {
    Z <- stats::model.matrix(fml, data = mf, rhs = 2L)
    terms_dispersion <- .simplex_attach_predvars(
      stats::terms(fml, rhs = 2L), mf_terms
    )
    xlevels_dispersion <- stats::.getXlevels(terms_dispersion, mf)
    contrasts_dispersion <- attr(Z, "contrasts")
    offset_phi <- .simplex_check_offset(.simplex_offset(terms_dispersion, mf),
                                        n_obs, "dispersion")
  } else {
    Z <- matrix(
      1.0,
      nrow = n_obs,
      ncol = 1L,
      dimnames = list(obs_names, "(Intercept)")
    )
    terms_dispersion <- stats::terms(~ 1)
    xlevels_dispersion <- list()
    contrasts_dispersion <- NULL
    offset_phi <- NULL
  }

  # RHS part 3 always models the zeros and part 4 the ones. For a class absent
  # from the data only the placeholder `1` is accepted.
  rhs_zero <- NULL
  rhs_one <- NULL
  if (dims[2L] >= 3L) {
    if (has_zero) {
      rhs_zero <- 3L
    } else if (!.zois_placeholder_part(fml, 3L)) {
      stop("Part 3 of the formula models P(Y = 0), but the response has no ",
           "exact 0 with positive weight; write `1` there, as in ",
           "y ~ x | z | 1 | w for one-inflated data.", call. = FALSE)
    }
  }
  if (dims[2L] == 4L) {
    if (has_one) {
      rhs_one <- 4L
    } else if (!.zois_placeholder_part(fml, 4L)) {
      stop("Part 4 of the formula models P(Y = 1), but the response has no ",
           "exact 1 with positive weight; drop that part or write `1`.",
           call. = FALSE)
    }
  }

  # Part 3: zero-inflation submodel (when zeros exist).
  if (has_zero) {
    if (!is.null(rhs_zero)) {
      X0 <- stats::model.matrix(fml, data = mf, rhs = rhs_zero)
      terms_zero <- .simplex_attach_predvars(
        stats::terms(fml, rhs = rhs_zero), mf_terms
      )
      xlevels_zero <- stats::.getXlevels(terms_zero, mf)
      contrasts_zero <- attr(X0, "contrasts")
      offset_zero <- .simplex_check_offset(
        .simplex_offset(terms_zero, mf), n_obs, "zero-inflation"
      )
      has_zero_formula <- TRUE
    } else {
      X0 <- matrix(
        1.0,
        nrow = n_obs,
        ncol = 1L,
        dimnames = list(obs_names, "(Intercept)")
      )
      terms_zero <- stats::terms(~ 1)
      xlevels_zero <- list()
      contrasts_zero <- NULL
      offset_zero <- NULL
      has_zero_formula <- FALSE
    }
  } else {
    X0 <- NULL
    terms_zero <- NULL
    xlevels_zero <- list()
    contrasts_zero <- NULL
    offset_zero <- NULL
    has_zero_formula <- FALSE
  }

  # Part 4: one-inflation submodel (when ones exist).
  if (has_one) {
    if (!is.null(rhs_one)) {
      X1 <- stats::model.matrix(fml, data = mf, rhs = rhs_one)
      terms_one <- .simplex_attach_predvars(
        stats::terms(fml, rhs = rhs_one), mf_terms
      )
      xlevels_one <- stats::.getXlevels(terms_one, mf)
      contrasts_one <- attr(X1, "contrasts")
      offset_one <- .simplex_check_offset(
        .simplex_offset(terms_one, mf), n_obs, "one-inflation"
      )
      has_one_formula <- TRUE
    } else {
      X1 <- matrix(
        1.0,
        nrow = n_obs,
        ncol = 1L,
        dimnames = list(obs_names, "(Intercept)")
      )
      terms_one <- stats::terms(~ 1)
      xlevels_one <- list()
      contrasts_one <- NULL
      offset_one <- NULL
      has_one_formula <- FALSE
    }
  } else {
    X1 <- NULL
    terms_one <- NULL
    xlevels_one <- list()
    contrasts_one <- NULL
    offset_one <- NULL
    has_one_formula <- FALSE
  }

  if (anyNA(X) || anyNA(Z) ||
      (!is.null(X0) && anyNA(X0)) ||
      (!is.null(X1) && anyNA(X1))) {
    stop("Missing values in predictors are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }

  storage.mode(X) <- "double"
  storage.mode(Z) <- "double"
  if (!is.null(X0)) storage.mode(X0) <- "double"
  if (!is.null(X1)) storage.mode(X1) <- "double"

  if (!any(idx_int)) {
    stop("No interior observations strictly inside (0, 1).", call. = FALSE)
  }
  if (n_int == 0L) {
    stop("At least one interior observation in (0, 1) must have strictly ",
         "positive weight.", call. = FALSE)
  }
  min_int <- max(2L, ncol(X))
  if (n_int < min_int) {
    stop("At least max(2, ncol(X)) = ", min_int,
         " interior observations strictly inside (0, 1) are required (found ",
         n_int, ").", call. = FALSE)
  }

  list(
    formula = fml,
    model = mf,
    y = response,
    X = X,
    Z = Z,
    X0 = X0,
    X1 = X1,
    idx_int = idx_int,
    is_zero = is_zero,
    is_one = is_one,
    n_zero = n_zero,
    n_int = n_int,
    n_one = n_one,
    has_zero = has_zero,
    has_one = has_one,
    weights = weights_clean,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    offset_zero = offset_zero,
    offset_one = offset_one,
    terms_mean = terms_mean,
    terms_dispersion = terms_dispersion,
    terms_zero = terms_zero,
    terms_one = terms_one,
    xlevels_mean = xlevels_mean,
    xlevels_dispersion = xlevels_dispersion,
    xlevels_zero = xlevels_zero,
    xlevels_one = xlevels_one,
    contrasts_mean = contrasts_mean,
    contrasts_dispersion = contrasts_dispersion,
    contrasts_zero = contrasts_zero,
    contrasts_one = contrasts_one,
    has_dispersion_formula = has_disp,
    has_zero_formula = has_zero_formula,
    has_one_formula = has_one_formula
  )
}


#' @title Fit a Zero/One-Inflated Simplex Regression Model
#'
#' @description
#' Fits a zero-inflated, one-inflated, or zero-one-inflated simplex (ZOIS)
#' regression model for continuous proportions taking values in the closed
#' interval \eqn{[0, 1]} (Barndorff-Nielsen and Jorgensen, 1991). The inflated
#' structure follows the inflated beta regressions of Ospina and Ferrari (2010)
#' for both boundaries and Ospina and Ferrari (2012) for one boundary. The
#' distribution is a three-component mixture placing point
#' masses \eqn{\pi_0 = P(Y = 0)} at zero and \eqn{\pi_1 = P(Y = 1)} at one, and
#' a continuous \eqn{\mathrm{Simplex}(\mu, \phi)} density on the interior
#' \eqn{(0, 1)} with weight \eqn{1 - \pi_0 - \pi_1}:
#' \deqn{E[Y_i] = \pi_{1,i} + (1 - \pi_{0,i} - \pi_{1,i})\,\mu_i.}
#'
#' Separate submodels for up to four components are specified with the
#' multi-part \pkg{Formula} interface:
#'
#' `y ~ mu_terms | phi_terms | zero_terms | one_terms`
#'
#' @details
#' The joint log-likelihood factorizes cleanly into two parameter-orthogonal
#' pieces:
#' \enumerate{
#'   \item An interior simplex log-likelihood over observations with
#'     \eqn{y_i \in (0, 1)}, maximized via [fastsimplexreg.fit()] (supporting
#'     both `"ML"` and `"REML"`, all mean and dispersion links, offsets, and
#'     weights).
#'   \item A boundary discrete-choice log-likelihood over all \eqn{n}
#'     observations, maximized by damped Newton--Raphson in C++:
#'     \itemize{
#'       \item When only exact zeros occur (`has_zero = TRUE, has_one = FALSE`),
#'         a binary logistic regression models \eqn{\mathrm{logit}(\pi_0)}.
#'       \item When only exact ones occur (`has_zero = FALSE, has_one = TRUE`),
#'         a binary logistic regression models \eqn{\mathrm{logit}(\pi_1)}.
#'       \item When both occur, a three-category multinomial logistic
#'         regression with the interior \eqn{(0, 1)} as reference category
#'         (baseline-category logits) guarantees \eqn{\pi_0 + \pi_1 < 1}:
#'         \deqn{\eta_{0,i} = \log\frac{\pi_{0,i}}{\pi_{int,i}}, \quad
#'               \eta_{1,i} = \log\frac{\pi_{1,i}}{\pi_{int,i}}, \quad
#'               \pi_{int,i} = 1 - \pi_{0,i} - \pi_{1,i},}
#'         \deqn{\pi_{0,i} = \frac{e^{\eta_{0,i}}}{1 + e^{\eta_{0,i}} + e^{\eta_{1,i}}}, \quad
#'               \pi_{1,i} = \frac{e^{\eta_{1,i}}}{1 + e^{\eta_{0,i}} + e^{\eta_{1,i}}}.}
#'       \item When neither zeros nor ones occur in the response, a warning is
#'         issued and the interior simplex model is fitted alone.
#'     }
#' }
#'
#' In every case the boundary coefficients are on the scale
#' \eqn{\log(\pi_0/\pi_{int})} or \eqn{\log(\pi_1/\pi_{int})}, so
#' \eqn{e^{\alpha}} is the ratio of the probability of that boundary value to
#' the probability of an interior value; it is an odds ratio of \eqn{\pi_0}
#' or \eqn{\pi_1} itself only with one boundary class. This is the
#' parameterization of the `BEINF` family of \pkg{gamlss} (log links for its
#' \eqn{\nu} and \eqn{\tau}). It differs from that of Ospina and Ferrari
#' (2010), who model \eqn{P(Y \in \{0, 1\})} and \eqn{P(Y = 1 \mid Y \in
#' \{0, 1\})}, so boundary coefficients of the two are not comparable.
#'
#' Because the interior parameters \eqn{(\beta, \gamma)} and the boundary
#' parameters \eqn{(\alpha_0, \alpha_1)} are variation-independent, the joint
#' log-likelihood is the sum of the two submodel log-likelihoods and the joint
#' information matrix is block diagonal. With `type = "ML"` the two submodel
#' fits together are the joint maximum likelihood estimator. With
#' `type = "REML"` the interior submodel is fitted by REML and the boundary
#' submodel by maximum likelihood, so the combined estimate is not a joint
#' maximum likelihood estimate.
#'
#' The right-hand-side parts have fixed meanings: part 1 is the mean, part 2 the
#' dispersion, part 3 \eqn{P(Y = 0)} and part 4 \eqn{P(Y = 1)}. An omitted
#' boundary part is an intercept-only submodel (`~ 1`) when that class occurs.
#' For a class that does not occur, only the placeholder `1` is accepted, and
#' any other part is an error; write `y ~ x | z | 1 | w` for one-inflated data.
#' A class occurs when some observation in it has positive prior weight.
#'
#' A boundary submodel is (quasi-)separated when its covariates predict a class
#' perfectly for some observations; its estimates then do not exist. A warning
#' is issued when a fitted \eqn{\pi_0} or \eqn{\pi_1} is within
#' \eqn{10^{-8}} of 0 or 1 while the standard error of its linear predictor
#' exceeds the absolute value of that predictor; the number of such
#' observations is stored in `n_separated`. The check is numerical: an extreme
#' but finite estimate with a large standard error can also trigger it.
#'
#' The interior submodel follows the convergence rule of [fastsimplexreg()]. The
#' boundary submodel follows the same rule with a tolerance of at most
#' \eqn{10^{-10}} and its positive weights scaled to mean one, so its
#' convergence does not depend on the scale of the weights. Both submodels are
#' fitted with covariates scaled to unit root mean square and reported in the
#' original units.
#'
#' @param formula A multi-part formula with one to four RHS components:
#'   `y ~ mu_terms | phi_terms | zero_terms | one_terms`. Each part may carry
#'   its own `offset()` term. Omitted parts default to intercept-only (`~ 1`)
#'   when active.
#' @param data A `data.frame` (or object coercible to one) containing the
#'   response in \eqn{[0, 1]} and covariates.
#' @param link Character string selecting the mean link function for the
#'   interior simplex component: `"logit"` (default), `"probit"`, `"cloglog"`,
#'   `"neglog"`, `"loglog"`, or `"cauchit"`.
#' @param link.phi Character string selecting the dispersion link function for
#'   the interior simplex component: `"log"` (default), `"sqrt"`, or
#'   `"identity"`.
#' @param weights Optional non-negative prior observation weights, evaluated
#'   inside `data` first and then in the calling environment. A coefficient that
#'   cannot be estimated from the observations with positive weight is `NA`.
#' @param type Character string selecting `"ML"` (default) or `"REML"` for the
#'   interior simplex submodel (Cox--Reid REML as in [fastsimplexreg()]). With
#'   `"REML"`, `logLik`, `AIC` and `BIC` are evaluated at the REML estimates,
#'   and `AIC()`, `BIC()` and `glance()` warn.
#' @param maxit Integer; maximum optimizer iterations for the interior and
#'   boundary submodels (default `300L`).
#' @param rel_tol Numeric; relative objective tolerance for the interior
#'   optimizer.
#' @param grad_tol Numeric; convergence tolerance on the Newton decrement or the
#'   gradient (see the Details of [fastsimplexreg()]).
#' @param n_threads Integer number of OpenMP threads (`0L` requests all
#'   available threads; default `1L`).
#' @param inference Logical; if `TRUE` (default), computes the block-diagonal
#'   variance-covariance matrix and standard errors.
#' @param information Character string selecting `"observed"` (default) or
#'   `"expected"` Fisher information for the interior submodel.
#' @param trace Logical; if `TRUE`, prints optimizer progress.
#' @param subset Optional expression selecting a subset of observations,
#'   evaluated inside `data` first and then in the calling environment.
#' @param na.action Missing-data handler such as [stats::na.omit()] or
#'   [stats::na.exclude()].
#' @param model,x,y Logical; store the model frame, design matrices, and
#'   response vector in the fitted object.
#' @param control Optional control list created by [fastsimplexreg.control()].
#'
#' @return An object of S3 class `"simplex_zois"`: a list containing
#'   `coefficients` (a list with `mean`, `dispersion`, `zero`, and `one`),
#'   `par` (named parameter vector with prefixes `""`, `"(phi)_"`, `"(zero)_"`,
#'   and `"(one)_"`), `aliased`, `standard_errors`, `vcov` (block-diagonal
#'   covariance matrix over estimable parameters), `fitted.values` (overall
#'   expected value \eqn{\hat\pi_1 + (1 - \hat\pi_0 - \hat\pi_1)\hat\mu}),
#'   `mu` (conditional interior mean), `dispersion.values` (conditional
#'   interior dispersion), `pi0`, `pi1`, `linear.predictors`, `residuals`
#'   (\eqn{y - \hat E[Y]}), `logLik`, `logLik_components`, `AIC`, `BIC`,
#'   `nobs` (observations with positive weight), `df`, `df.residual`,
#'   `n_boundary` (positive-weight counts of zeros, interior values and ones),
#'   `n_separated`, `has_zero`, `has_one`, `type`,
#'   `convergence`, `message`, `iterations`, `n_saturated`, `prior.weights`,
#'   `offset`, `terms`, `design`, `n_threads`, `na.action`, and optionally
#'   `model`, `x`, and `y`.
#'
#' @references
#' Barndorff-Nielsen, O. E. and Jorgensen, B. (1991).
#' Some parametric models on the simplex.
#' *Journal of Multivariate Analysis*, **39**(1), 106--116.
#' \doi{10.1016/0047-259X(91)90008-P}
#'
#' Ospina, R. and Ferrari, S. L. P. (2010).
#' Inflated beta distributions.
#' *Statistical Papers*, **51**(1), 111--126.
#' \doi{10.1007/s00362-008-0125-4}
#'
#' Ospina, R. and Ferrari, S. L. P. (2012).
#' A general class of zero-or-one inflated beta regression models.
#' *Computational Statistics & Data Analysis*, **56**(6), 1609--1623.
#' \doi{10.1016/j.csda.2011.10.005}
#'
#' @seealso [fastsimplexreg()], [summary.simplex_zois()],
#'   [predict.simplex_zois()], [residuals.simplex_zois()],
#'   [simulate.simplex_zois()], [plot.simplex_zois()]
#'
#' @examples
#' set.seed(42)
#' n <- 300
#' dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
#' mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
#' phi <- exp(-0.3 + 0.3 * dat$z1)
#' eta0 <- -1.8 - 0.5 * dat$x1
#' eta1 <- -2.0 + 0.4 * dat$x1
#' denom <- 1 + exp(eta0) + exp(eta1)
#' pi0 <- exp(eta0) / denom
#' pi1 <- exp(eta1) / denom
#' u <- runif(n)
#' dat$y <- ifelse(u < pi0, 0, ifelse(u > 1 - pi1, 1, rsimplex(n, mu, phi)))
#'
#' fit <- fastsimplexzois(y ~ x1 | z1 | x1 | x1, data = dat, n_threads = 1L)
#' summary(fit)
#' head(predict(fit, type = "all"))
#'
#' @export
fastsimplexzois <- function(
    formula,
    data,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    link.phi = c("log", "sqrt", "identity"),
    weights = NULL,
    type = c("ML", "REML"),
    maxit = 300L,
    rel_tol = 1e-9,
    grad_tol = 1e-6,
    n_threads = 1L,
    inference = TRUE,
    information = c("observed", "expected"),
    trace = FALSE,
    subset = NULL,
    na.action = stats::na.omit,
    model = TRUE,
    x = FALSE,
    y = TRUE,
    control = NULL) {

  if (!is.null(control)) {
    control <- .simplex_check_control_obj(control)
    if (missing(maxit)) maxit <- control$maxit
    if (missing(rel_tol)) rel_tol <- control$rel_tol
    if (missing(grad_tol)) grad_tol <- control$grad_tol
    if (missing(n_threads)) n_threads <- control$n_threads
    if (missing(inference)) inference <- control$inference
    if (missing(information)) information <- control$information
    if (missing(trace)) trace <- control$trace
  }

  link_spec <- .normalize_simplex_link(link)
  disp_spec <- .normalize_disp_link(link.phi)
  type <- match.arg(type)
  information <- match.arg(information)
  n_threads <- .simplex_check_threads(n_threads)
  ctrl <- .simplex_check_control(
    maxit = maxit,
    rel_tol = rel_tol,
    grad_tol = grad_tol
  )

  if (!is.logical(inference) || length(inference) != 1L || is.na(inference)) {
    stop("'inference' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }
  if (!is.logical(trace) || length(trace) != 1L || is.na(trace)) {
    stop("'trace' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }

  data <- .simplex_check_data(data)
  env <- parent.frame()
  subset_idx <- .simplex_eval_subset(substitute(subset), data, env)
  weights_val <- .simplex_eval_col(substitute(weights), data, env, "weights",
                                   required = FALSE)

  design <- .build_simplex_zois_matrices(
    formula = formula,
    data = data,
    weights_val = weights_val,
    subset = subset_idx,
    na.action = na.action
  )

  response <- design$y
  n <- length(response)
  obs_names <- rownames(design$model)
  idx_int <- design$idx_int
  has_zero <- design$has_zero
  has_one <- design$has_one

  # 1. Exact interior simplex submodel fit over y in (0, 1).
  int_fit <- fastsimplexreg.fit(
    y = response[idx_int],
    X = design$X[idx_int, , drop = FALSE],
    Z = design$Z[idx_int, , drop = FALSE],
    link = link_spec$name,
    link.phi = disp_spec$name,
    type = type,
    weights = if (is.null(design$weights)) NULL else design$weights[idx_int],
    maxit = ctrl$maxit,
    rel_tol = ctrl$rel_tol,
    grad_tol = ctrl$grad_tol,
    n_threads = n_threads,
    inference = inference,
    information = information,
    offset_mu = if (is.null(design$offset_mu)) NULL else design$offset_mu[idx_int],
    offset_phi = if (is.null(design$offset_phi)) NULL else design$offset_phi[idx_int],
    trace = trace
  )

  p_full <- ncol(design$X)
  q_full <- ncol(design$Z)
  alias_int <- int_fit$aliased
  alias_x <- alias_int[seq_len(p_full)]
  alias_z <- alias_int[p_full + seq_len(q_full)]
  theta_int_est <- int_fit$par[!alias_int]

  # Conditional interior mean and dispersion evaluated for all n rows.
  pred_int <- simplex_predict_cpp(
    theta = as.numeric(theta_int_est),
    X = design$X[, !alias_x, drop = FALSE],
    Z = design$Z[, !alias_z, drop = FALSE],
    mean_link = link_spec$id,
    off_mu_ = design$offset_mu,
    off_phi_ = design$offset_phi,
    n_threads = n_threads,
    disp_link = disp_spec$id
  )
  mu_hat <- as.numeric(pred_int$mu)
  phi_hat <- as.numeric(pred_int$phi)
  eta_mu_hat <- as.numeric(pred_int$eta_mu)
  eta_phi_hat <- as.numeric(pred_int$eta_phi)

  # 2. Exact boundary binary/multinomial logit fit over all n rows.
  if (has_zero || has_one) {
    # A class without positive-weight observations is not modeled.
    y_cat <- integer(n)
    if (has_zero) y_cat[design$is_zero] <- 1L
    if (has_one) y_cat[design$is_one] <- 2L

    alias_0 <- if (has_zero) .simplex_aliased_weighted(design$X0, design$weights) else logical(0)
    alias_1 <- if (has_one) .simplex_aliased_weighted(design$X1, design$weights) else logical(0)

    if (any(alias_0) || any(alias_1)) {
      dropped <- c(
        if (has_zero && any(alias_0)) paste0("(zero)_", colnames(design$X0)[alias_0]),
        if (has_one && any(alias_1)) paste0("(one)_", colnames(design$X1)[alias_1])
      )
      warning("Boundary design is rank deficient: ",
              paste(dropped, collapse = ", "),
              " cannot be estimated. Coefficient(s) reported as NA.",
              call. = FALSE)
    }
    if (has_zero && all(alias_0)) {
      stop("Every column of the zero-inflation design is aliased; no estimable parameters.",
           call. = FALSE)
    }
    if (has_one && all(alias_1)) {
      stop("Every column of the one-inflation design is aliased; no estimable parameters.",
           call. = FALSE)
    }

    X0_est <- if (has_zero) design$X0[, !alias_0, drop = FALSE] else matrix(0.0, 0L, 0L)
    X1_est <- if (has_one) design$X1[, !alias_1, drop = FALSE] else matrix(0.0, 0L, 0L)
    storage.mode(X0_est) <- "double"
    storage.mode(X1_est) <- "double"

    bnd_fit <- simplex_boundary_logit_cpp(
      y_cat = as.integer(y_cat),
      X0 = X0_est,
      X1 = X1_est,
      has_zero = has_zero,
      has_one = has_one,
      maxit = ctrl$maxit,
      tol = min(ctrl$grad_tol, 1e-10),
      off0_ = design$offset_zero,
      off1_ = design$offset_one,
      weights_ = design$weights
    )

    bnd_converged <- as.integer(bnd_fit$convergence) == 0L
    if (!bnd_converged) {
      warning("fastsimplexzois() boundary logit submodel did not converge ",
              "(code ", bnd_fit$convergence, ": ", bnd_fit$message,
              "). Boundary estimates and standard errors may be unreliable.",
              call. = FALSE)
    }

    bnd_names_est <- c(
      if (has_zero) paste0("(zero)_", colnames(X0_est)) else character(0),
      if (has_one) paste0("(one)_", colnames(X1_est)) else character(0)
    )
    bnd_par_est <- stats::setNames(as.numeric(bnd_fit$par), bnd_names_est)
    bnd_hess <- bnd_fit$hessian
    dimnames(bnd_hess) <- list(bnd_names_est, bnd_names_est)

    bnd_vc <- NULL
    bnd_se_est <- stats::setNames(rep(NA_real_, length(bnd_names_est)), bnd_names_est)
    bnd_vcov_pseudo <- NA
    bnd_vcov_rank <- NA_integer_
    bnd_vcov_condition <- NA_real_

    if (isTRUE(inference) && bnd_converged) {
      bnd_inf <- .simplex_vcov(
        bnd_hess, bnd_names_est,
        what = "fastsimplexzois() [boundary]"
      )
      bnd_vc <- bnd_inf$vcov
      bnd_se_est <- bnd_inf$se
      bnd_vcov_pseudo <- bnd_inf$pseudo
      bnd_vcov_rank <- bnd_inf$rank
      bnd_vcov_condition <- bnd_inf$condition
    }

    p0_full <- if (has_zero) ncol(design$X0) else 0L
    p1_full <- if (has_one) ncol(design$X1) else 0L
    bnd_names_full <- c(
      if (has_zero) paste0("(zero)_", colnames(design$X0)) else character(0),
      if (has_one) paste0("(one)_", colnames(design$X1)) else character(0)
    )
    alias_bnd <- stats::setNames(c(alias_0, alias_1), bnd_names_full)

    bnd_par_full <- stats::setNames(rep(NA_real_, length(bnd_names_full)), bnd_names_full)
    bnd_par_full[!alias_bnd] <- bnd_par_est
    bnd_se_full <- stats::setNames(rep(NA_real_, length(bnd_names_full)), bnd_names_full)
    bnd_se_full[!alias_bnd] <- bnd_se_est

    coef_zero <- if (has_zero) {
      stats::setNames(bnd_par_full[seq_len(p0_full)], colnames(design$X0))
    } else {
      NULL
    }
    coef_one <- if (has_one) {
      stats::setNames(bnd_par_full[p0_full + seq_len(p1_full)], colnames(design$X1))
    } else {
      NULL
    }

    pi0_hat <- as.numeric(bnd_fit$pi0)
    pi1_hat <- as.numeric(bnd_fit$pi1)
    k0 <- if (has_zero) ncol(X0_est) else 0L
    n_sep <- c(
      zero = if (has_zero) {
        .zois_n_separated(pi0_hat, as.numeric(bnd_fit$eta0), X0_est, bnd_hess,
                          seq_len(k0), design$weights)
      } else 0L,
      one = if (has_one) {
        .zois_n_separated(pi1_hat, as.numeric(bnd_fit$eta1), X1_est, bnd_hess,
                          k0 + seq_len(ncol(X1_est)), design$weights)
      } else 0L
    )
    if (any(n_sep > 0L)) {
      parts <- c(zero = "P(Y = 0)", one = "P(Y = 1)")[n_sep > 0L]
      warning("fastsimplexzois(): fitted ", paste(parts, collapse = " and "),
              " numerically 0 or 1 for ", paste(n_sep[n_sep > 0L], collapse = " and "),
              " observation(s). The boundary submodel appears to be ",
              "(quasi-)separated by its covariates: its coefficients and ",
              "standard errors are then not reliable. Use fewer boundary covariates or a bias-reduced ",
              "(Firth) logistic fit for that part.", call. = FALSE)
    }
    eta0_hat <- if (has_zero) stats::setNames(as.numeric(bnd_fit$eta0), obs_names) else NULL
    eta1_hat <- if (has_one) stats::setNames(as.numeric(bnd_fit$eta1), obs_names) else NULL
    logLik_bnd <- -as.numeric(bnd_fit$value)
    df_bnd <- length(bnd_par_est)
    bnd_conv <- as.integer(bnd_fit$convergence)
    bnd_msg <- as.character(bnd_fit$message)
    bnd_iter <- as.integer(bnd_fit$iterations)
  } else {
    alias_bnd <- logical(0)
    bnd_par_full <- numeric(0)
    bnd_se_full <- numeric(0)
    bnd_vc <- NULL
    bnd_hess <- NULL
    bnd_vcov_pseudo <- FALSE
    bnd_vcov_rank <- 0L
    bnd_vcov_condition <- 1.0
    coef_zero <- NULL
    coef_one <- NULL
    pi0_hat <- rep(0.0, n)
    pi1_hat <- rep(0.0, n)
    eta0_hat <- NULL
    eta1_hat <- NULL
    n_sep <- c(zero = 0L, one = 0L)
    logLik_bnd <- 0.0
    df_bnd <- 0L
    bnd_conv <- 0L
    bnd_msg <- "No boundary observations."
    bnd_iter <- 0L
  }

  # 3. Combine interior and boundary estimates, logLik, and block-diagonal vcov.
  par_full <- c(int_fit$par, bnd_par_full)
  se_full <- c(int_fit$standard_errors, bnd_se_full)
  aliased_full <- c(alias_int, alias_bnd)

  vc_full <- NULL
  vcov_rank <- NA_integer_
  vcov_pseudo <- NA
  vcov_condition <- NA_real_

  if (isTRUE(inference)) {
    if (!has_zero && !has_one) {
      vc_full <- int_fit$vcov
      vcov_rank <- int_fit$vcov_rank
      vcov_pseudo <- int_fit$vcov_pseudo
      vcov_condition <- int_fit$vcov_condition
    } else if (!is.null(int_fit$vcov) && !is.null(bnd_vc)) {
      k_int <- nrow(int_fit$vcov)
      k_bnd <- nrow(bnd_vc)
      k_tot <- k_int + k_bnd
      est_names_all <- c(rownames(int_fit$vcov), rownames(bnd_vc))
      vc_full <- matrix(0.0, nrow = k_tot, ncol = k_tot,
                        dimnames = list(est_names_all, est_names_all))
      vc_full[seq_len(k_int), seq_len(k_int)] <- int_fit$vcov
      vc_full[k_int + seq_len(k_bnd), k_int + seq_len(k_bnd)] <- bnd_vc
      vcov_rank <- if (!is.na(int_fit$vcov_rank) && !is.na(bnd_vcov_rank)) {
        as.integer(int_fit$vcov_rank + bnd_vcov_rank)
      } else {
        NA_integer_
      }
      vcov_pseudo <- isTRUE(int_fit$vcov_pseudo) || isTRUE(bnd_vcov_pseudo)
      vcov_condition <- suppressWarnings(
        max(int_fit$vcov_condition, bnd_vcov_condition, na.rm = TRUE)
      )
      if (!is.finite(vcov_condition)) vcov_condition <- NA_real_
    }
  }

  logLik_int <- as.numeric(int_fit$logLik)
  logLik_total <- logLik_int + logLik_bnd
  df_int <- sum(!alias_int)
  df_total <- as.integer(df_int + df_bnd)
  aic_total <- -2 * logLik_total + 2 * df_total
  # Zero-weight observations are not counted, as in stats::glm().
  n_pos <- if (is.null(design$weights)) n else sum(design$weights > 0)
  bic_total <- -2 * logLik_total + log(n_pos) * df_total

  overall_fitted <- pi1_hat + (1 - pi0_hat - pi1_hat) * mu_hat
  resid_hat <- response - overall_fitted

  int_conv <- as.integer(int_fit$convergence)
  conv_total <- if (int_conv == 0L && bnd_conv == 0L) {
    0L
  } else if (int_conv != 0L) {
    int_conv
  } else {
    bnd_conv
  }
  msg_total <- if (conv_total == 0L) {
    "Converged."
  } else {
    paste0(
      "Interior: ", int_fit$message,
      if (has_zero || has_one) paste0(" | Boundary: ", bnd_msg) else ""
    )
  }

  na_act <- attr(design$model, "na.action")

  out <- list(
    call = match.call(),
    formula = design$formula,
    link = list(
      mean = link_spec$name,
      dispersion = disp_spec$name,
      zero = if (has_zero) .zois_link_label(has_zero, has_one) else NULL,
      one = if (has_one) .zois_link_label(has_zero, has_one) else NULL
    ),
    type = type,
    has_zero = has_zero,
    has_one = has_one,
    n_boundary = c(
      zero = as.integer(design$n_zero),
      interior = as.integer(design$n_int),
      one = as.integer(design$n_one)
    ),
    coefficients = list(
      mean = int_fit$coefficients$mean,
      dispersion = int_fit$coefficients$dispersion,
      zero = coef_zero,
      one = coef_one
    ),
    par = par_full,
    aliased = aliased_full,
    standard_errors = se_full,
    vcov = vc_full,
    vcov_rank = vcov_rank,
    vcov_pseudo = vcov_pseudo,
    vcov_condition = vcov_condition,
    hessian = list(interior = int_fit$hessian, boundary = bnd_hess),
    inference = isTRUE(inference),
    information = information,
    fitted.values = stats::setNames(overall_fitted, obs_names),
    mu = stats::setNames(mu_hat, obs_names),
    dispersion.values = stats::setNames(phi_hat, obs_names),
    pi0 = stats::setNames(pi0_hat, obs_names),
    pi1 = stats::setNames(pi1_hat, obs_names),
    linear.predictors = list(
      mean = stats::setNames(eta_mu_hat, obs_names),
      dispersion = stats::setNames(eta_phi_hat, obs_names),
      zero = eta0_hat,
      one = eta1_hat
    ),
    residuals = stats::setNames(resid_hat, obs_names),
    logLik = logLik_total,
    logLik_components = c(interior = logLik_int, boundary = logLik_bnd),
    AIC = aic_total,
    BIC = bic_total,
    nobs = as.integer(n_pos),
    df = df_total,
    df.residual = as.integer(n_pos - df_total),
    convergence = conv_total,
    convergence_components = c(interior = int_conv, boundary = bnd_conv),
    message = msg_total,
    iterations = c(
      interior = as.integer(int_fit$iterations),
      boundary = bnd_iter
    ),
    n_saturated = as.integer(int_fit$n_saturated),
    n_separated = n_sep,
    prior.weights = if (is.null(design$weights)) NULL
                    else stats::setNames(design$weights, obs_names),
    offset = list(
      mean = design$offset_mu,
      dispersion = design$offset_phi,
      zero = design$offset_zero,
      one = design$offset_one
    ),
    terms = list(
      mean = design$terms_mean,
      dispersion = design$terms_dispersion,
      zero = design$terms_zero,
      one = design$terms_one
    ),
    design = design[c(
      "terms_mean", "terms_dispersion", "terms_zero", "terms_one",
      "xlevels_mean", "xlevels_dispersion", "xlevels_zero", "xlevels_one",
      "contrasts_mean", "contrasts_dispersion", "contrasts_zero", "contrasts_one",
      "has_dispersion_formula", "has_zero_formula", "has_one_formula"
    )],
    n_threads = n_threads,
    na.action = na_act
  )

  if (isTRUE(model)) out$model <- design$model
  if (isTRUE(x)) {
    out$x <- list(
      mean = design$X,
      dispersion = design$Z,
      zero = design$X0,
      one = design$X1
    )
  }
  if (isTRUE(y)) out$y <- response

  structure(out, class = "simplex_zois")
}
