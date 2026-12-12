# mixed-methods.R
# S3 methods for objects of class "simplex_fast_mixed" produced by
# fastsimplexregmixed().

# Re-export the nlme generics so that fixef(), ranef() and VarCorr() are usable
# directly from fastsimplexreg without attaching nlme, while still dispatching
# to nlme's own methods for lme/nlme objects.

#' @importFrom nlme fixef
#' @export
nlme::fixef

#' @importFrom nlme ranef
#' @export
nlme::ranef

#' @importFrom nlme VarCorr
#' @export
nlme::VarCorr

#' Number of Groups in a Mixed-Model Fit
#'
#' Generic and methods returning the number of groups (clusters) of the single
#' grouping factor in a fitted `"simplex_fast_mixed"` model. Groups whose
#' observations all have zero prior weight are not counted.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return An integer, the number of groups.
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' ngrps(fit)
#' @export
ngrps <- function(object, ...) UseMethod("ngrps")

#' @rdname ngrps
#' @export
ngrps.default <- function(object, ...) {
  if (isNamespaceLoaded("lme4")) {
    return(lme4::ngrps(object, ...))
  }
  stop("No applicable 'ngrps' method for object of class ",
       paste(class(object), collapse = ", "), ".", call. = FALSE)
}

#' @rdname ngrps
#' @export
#' @rawNamespace S3method(lme4::ngrps, simplex_fast_mixed)
ngrps.simplex_fast_mixed <- function(object, ...) object$ngrps


#' Extractor Methods for Simplex Mixed-Model Fits
#'
#' @description
#' Standard extractor methods for objects of class `"simplex_fast_mixed"`
#' produced by [fastsimplexregmixed()].
#'
#' \describe{
#'   \item{`coef`, `fixef`}{Fixed-effect coefficients (`model = "all"`, `"mean"`
#'     or `"dispersion"`). `"all"` returns the mean block followed by the
#'     dispersion block with `(phi)_` prefixes. Aliased coefficients are `NA`.
#'     `fixef()` is an alias for `coef()` matching \pkg{nlme}/\pkg{lme4}
#'     conventions. Random effects are obtained with `ranef()`.}
#'   \item{`vcov`}{Covariance matrix of the estimable parameters.
#'     `model = "fixed"` (default) returns the fixed-effects block conforming to
#'     `coef()`; `model = "all"` returns the full matrix including the packed
#'     log-Cholesky variance components `omega`; `"mean"` and `"dispersion"`
#'     return the respective submodel blocks.}
#'   \item{`logLik`}{Marginal log-likelihood at the estimates (maximized for
#'     `type = "ML"`; evaluated at the REML estimates for `type = "REML"`),
#'     with `df` the number of estimable parameters (aliased coefficients
#'     excluded, variance components included) and `nobs`.}
#'   \item{`nobs`}{Number of observations with positive prior weight; it is the
#'     sample size of `BIC` and of the residual degrees of freedom.}
#'   \item{`ngrps`}{Number of groups with at least one such observation.}
#'   \item{`fitted`}{Fitted means (conditional on the empirical-Bayes random
#'     effects) or fitted dispersions.}
#'   \item{`residuals`}{Conditional residuals: `"quantile"` (default; Dunn and
#'     Smyth, 1996), `"response"`, `"pearson"`, `"deviance"`, `"stdPerr"`,
#'     `"stdscor"` or `"adjvar"`. With prior weights \eqn{w_i}, the `"pearson"`,
#'     `"deviance"`, `"stdPerr"` and `"stdscor"` residuals include the factor
#'     \eqn{\sqrt{w_i}}, as in `glm` and \pkg{lme4} fits; the `"response"`,
#'     `"quantile"` and `"adjvar"` residuals are unweighted.}
#'   \item{`ranef`}{Empirical-Bayes random-effect modes (`method = "mode"`,
#'     default) or adaptive Gauss-Hermite posterior means (`method = "mean"`),
#'     returned as a groups-by-`q` matrix; with `postVar = TRUE`, posterior
#'     covariances are attached as the `"postVar"` attribute. A group whose
#'     observations all have zero weight has random effect zero and covariance
#'     \eqn{\hat\Sigma}.}
#'   \item{`VarCorr`}{The estimated random-effect covariance matrix
#'     \eqn{\Sigma}, with standard deviations and correlations.}
#'   \item{`confint`}{Wald (`method = "wald"`, default) or profile-likelihood
#'     (`method = "profile"`) confidence intervals over the full parameter
#'     vector `c(beta, gamma, omega)` (with variance components on the
#'     unconstrained log-Cholesky scale). For `type = "REML"` fits the profile
#'     intervals use the marginal (ML) log-likelihood, with a warning.}
#'   \item{`weights`}{Prior observation weights (padded under `na.exclude`),
#'     or `NULL` for unweighted fits.}
#'   \item{`deviance`}{The unscaled deviance \eqn{\sum_i d(y_i;\hat\mu_i)}
#'     (default) or `type = "scaled"` (\eqn{\sum_i d(y_i;\hat\mu_i)/\hat\phi_i}),
#'     evaluated at the conditional fitted means.}
#'   \item{`anova`}{Compares two or more nested `"simplex_fast_mixed"` and/or
#'     `"simplex_fast"` fits via marginal likelihood-ratio tests. When
#'     `boundary = TRUE` (default) and a consecutive pair differs solely by
#'     adding one random effect (unchanged fixed-effect degrees of freedom),
#'     computes the boundary-adjusted chi-bar-squared p-value of Self and Liang
#'     (1987) and Stram and Lee (1994). `type = "REML"` fits can be compared
#'     only with other `type = "REML"` mixed fits that share the response, the
#'     weights, the mean link, `nAGQ` and the fixed-effect mean design
#'     (including its offset); the
#'     REML log-likelihoods are then used. Any other comparison involving a
#'     REML mixed fit stops with a request to refit with `type = "ML"`.}
#'   \item{`extractAIC`}{Returns `c(edf, AIC)` with penalty `k` (default `2`), with
#'     the same warning as `AIC` and `BIC` for `type = "REML"` fits.}
#'   \item{`model.matrix`}{The mean (`model = "mean"`), dispersion
#'     (`"dispersion"`) or random-effects (`"random"`) design matrix. Requires
#'     `x = TRUE` or `model = TRUE` at fitting time.}
#'   \item{`terms`}{The `"terms"` object of the mean, dispersion or
#'     random-effects part.}
#'   \item{`formula`}{Returns the (multi-part) fixed-effects model formula.}
#'   \item{`model.frame`}{Returns the stored model frame (requires
#'     `model = TRUE` at fitting time).}
#'   \item{`update`}{Refits the model with a modified formula and/or arguments,
#'     preserving the multi-part (`|`) \pkg{Formula} structure.}
#'   \item{`simulate`}{Draws `nsim` response vectors with [rsimplex()], either
#'     conditional on the estimated random effects (`re.form = NULL`, default)
#'     or unconditionally by simulating fresh cluster random effects from
#'     \eqn{N_q(0, \hat\Sigma)} (`re.form = NA`, `~0` or `~-1`). For fits with
#'     `na.action = na.exclude` the omitted observations are rows of `NA`, as
#'     in [fitted()] and [residuals()].}
#' }
#'
#' @param object,x,formula,fit A fitted `"simplex_fast_mixed"` object (the
#'   argument name matches the corresponding generic).
#' @param formula. For `update`, a change to the model formula, following the
#'   conventions of [stats::update.formula()].
#' @param evaluate For `update`, logical; if `TRUE` (default) the updated call
#'   is evaluated and the refitted model returned, otherwise the updated call is
#'   returned unevaluated.
#' @param model For `coef` and `fixef`, one of `"all"`, `"mean"` or
#'   `"dispersion"`; for `vcov`, one of `"fixed"` (default), `"all"`, `"mean"`
#'   or `"dispersion"`; for `fitted`, one of `"mean"` or `"dispersion"`; for
#'   `model.matrix` and `terms`, one of `"mean"`, `"dispersion"` or `"random"`.
#' @param type For `residuals`, one of `"quantile"`, `"response"`, `"pearson"`,
#'   `"deviance"`, `"stdPerr"`, `"stdscor"` or `"adjvar"`. For `deviance`,
#'   `"unscaled"` (default) or `"scaled"`.
#' @param postVar For `ranef`, logical; attach posterior covariances. Modes and
#'   covariances are evaluated at the estimates stored in the fit. A cluster
#'   whose conditional mode is not found has `NA` in both, with a warning.
#' @param method For `ranef`, `"mode"` (default, empirical-Bayes posterior
#'   modes) or `"mean"` (adaptive Gauss-Hermite posterior means). For
#'   `confint`, `"wald"` (default) or `"profile"`.
#' @param parm For `confint`, which parameters to report: numeric positions
#'   (including negative indices) or names, over the full vector
#'   `c(beta, gamma, omega)`. Defaults to all.
#' @param level For `confint`, the confidence level.
#' @param test For `anova`, character string specifying the test statistic:
#'   `"Chisq"` (default) or `"none"`.
#' @param boundary For `anova`, logical; when `TRUE` (default), applies the
#'   asymptotic 50:50 chi-bar-squared mixture p-value (\eqn{\frac{1}{2}\chi^2_0 +
#'   \frac{1}{2}\chi^2_1} when comparing fixed vs. one random effect, or
#'   \eqn{\frac{1}{2}\chi^2_{q_0} + \frac{1}{2}\chi^2_{q_0+1}} when comparing
#'   \eqn{q_0} vs. \eqn{q_0 + 1} random effects with identical fixed-effect
#'   degrees of freedom) instead of the standard \eqn{\chi^2} reference
#'   distribution.
#' @param scale For `extractAIC`, unused scale parameter retained for generic
#'   compatibility.
#' @param k For `extractAIC`, numeric penalty per parameter (defaults to `2`).
#' @param sigma For `VarCorr`, present to match the signature of
#'   [nlme::VarCorr()]. Supplying anything other than `1` raises a warning and
#'   is ignored.
#' @param nsim For `simulate`, the number of response vectors to draw.
#' @param seed For `simulate`, an optional seed, handled as in
#'   [stats::simulate()].
#' @param re.form For `simulate`, controls how random effects are handled:
#'   `NULL` (default) simulates conditionally on the estimated random effects,
#'   while `NA`, `~0` or `~-1` simulates unconditionally by drawing fresh
#'   cluster random effects from \eqn{N_q(0, \hat\Sigma)}.
#' @param ... Additional arguments passed to methods (for `anova`, additional
#'   fitted `"simplex_fast_mixed"` or `"simplex_fast"` models to compare).
#'
#' @return `coef`, `fixef`, `fitted` and `residuals` return numeric vectors;
#'   `vcov`, `confint` and `model.matrix` return matrices; `ranef` returns a
#'   matrix; `VarCorr` returns the covariance matrix with `stddev`/`correlation`
#'   attributes; `logLik` returns a `"logLik"` object; `deviance` returns a
#'   single number; `extractAIC` returns a length-2 numeric vector; `anova`
#'   returns an `"anova"` data frame; `terms`, `formula` and `model.frame`
#'   return the corresponding model-description objects; `update` returns a
#'   refitted `"simplex_fast_mixed"` object or unevaluated call; `simulate`
#'   returns a `data.frame` with `nsim` columns (`sim_1`, `sim_2`, ...).
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, **5**(3), 236--244.
#' \doi{10.1080/10618600.1996.10474708}
#'
#' Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. *Journal of the American Statistical Association*, **82**(398),
#' 605--610. \doi{10.1080/01621459.1987.10478472}
#'
#' Stram, D. O. and Lee, J. W. (1994). Variance components testing in the
#' longitudinal mixed effects model. *Biometrics*, **50**(4), 1171--1177.
#' \doi{10.2307/2533455}
#'
#' @seealso [fastsimplexregmixed()]
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit0 <- fastsimplexregmixed(y ~ 1, random = ~ 1 | g, data = dat,
#'                             nAGQ = 7, n_threads = 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#'
#' coef(fit)
#' vcov(fit)
#' vcov(fit, model = "all")
#' VarCorr(fit)
#' head(ranef(fit))
#' confint(fit)
#' anova(fit0, fit)
#' ngrps(fit)
#' deviance(fit)
#' formula(fit)
#' head(model.matrix(fit, "random"))
#' head(simulate(fit, nsim = 2, seed = 1))
#' @name simplex_fast_mixed-methods
#' @rdname simplex_fast_mixed-methods
#' @export
coef.simplex_fast_mixed <- function(object, model = c("all", "mean", "dispersion"), ...) {
  model <- match.arg(model)
  mean_coef <- object$coefficients$mean
  disp_coef <- object$coefficients$dispersion
  switch(
    model,
    all = stats::setNames(c(mean_coef, disp_coef),
                          .simplex_par_names(names(mean_coef), names(disp_coef))),
    mean = mean_coef,
    dispersion = disp_coef
  )
}


#' @rdname simplex_fast_mixed-methods
#' @importFrom nlme fixef
#' @export
fixef.simplex_fast_mixed <- function(object, model = c("all", "mean", "dispersion"), ...) {
  coef.simplex_fast_mixed(object, model = match.arg(model), ...)
}


#' @rdname simplex_fast_mixed-methods
#' @export
vcov.simplex_fast_mixed <- function(
    object,
    model = c("fixed", "all", "mean", "dispersion"),
    ...) {
  if (is.null(object$vcov)) {
    .simplex_vcov_error(object)
  }
  model <- match.arg(model)
  if (model == "all") return(object$vcov)

  keep <- .simplex_mixed_keep(object)
  p_est <- sum(keep$x)
  r_est <- sum(keep$w)

  if (model == "fixed") {
    idx <- seq_len(p_est + r_est)
    return(object$vcov[idx, idx, drop = FALSE])
  }
  if (model == "mean") {
    return(object$vcov[seq_len(p_est), seq_len(p_est), drop = FALSE])
  }
  idx <- p_est + seq_len(r_est)
  vc <- object$vcov[idx, idx, drop = FALSE]
  dn <- names(object$coefficients$dispersion)[keep$w]
  dimnames(vc) <- list(dn, dn)
  vc
}


#' @rdname simplex_fast_mixed-methods
#' @export
weights.simplex_fast_mixed <- function(object, ...) {
  if (is.null(object$prior.weights)) return(NULL)
  .simplex_pad(object, object$prior.weights)
}


#' @rdname simplex_fast_mixed-methods
#' @export
confint.simplex_fast_mixed <- function(object, parm, level = 0.95,
                                       method = c("wald", "profile"), ...) {
  method <- match.arg(method)
  if (method == "wald") {
    if (is.null(object$vcov)) {
      .simplex_vcov_error(object)
    }
    return(.simplex_confint(object$par, object$standard_errors, parm, level,
                            missing(parm)))
  }
  spec <- .simplex_resolve_parm(object$par, parm, level, missing(parm))
  ci <- .simplex_profile_ci_mixed(object, spec$idx, level)
  colnames(ci) <- spec$col_names
  rownames(ci) <- spec$row_names
  ci
}


#' @rdname simplex_fast_mixed-methods
#' @export
logLik.simplex_fast_mixed <- function(object, ...) {
  out <- object$logLik
  attr(out, "df") <- object$df
  attr(out, "nobs") <- object$nobs
  class(out) <- "logLik"
  out
}


#' @rdname simplex_fast_mixed-methods
#' @export
nobs.simplex_fast_mixed <- function(object, ...) object$nobs


#' @rdname simplex_fast_mixed-methods
#' @export
fitted.simplex_fast_mixed <- function(object, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  .simplex_pad(object,
               if (model == "mean") object$fitted.values
               else object$dispersion.values)
}


#' @rdname simplex_fast_mixed-methods
#' @export
residuals.simplex_fast_mixed <- function(
    object,
    type = c("quantile", "response", "pearson", "deviance",
             "stdPerr", "stdscor", "adjvar"),
    ...) {
  type <- match.arg(type)
  .simplex_pad(object, .simplex_resid_raw(object, type))
}


#' @rdname simplex_fast_mixed-methods
#' @export
deviance.simplex_fast_mixed <- function(object, type = c("unscaled", "scaled"), ...) {
  .simplex_deviance(object, match.arg(type))
}


#' @rdname simplex_fast_mixed-methods
#' @export
anova.simplex_fast_mixed <- function(object, ..., test = c("Chisq", "none"),
                                     boundary = TRUE) {
  .simplex_anova(list(object, ...), test = match.arg(test),
                 boundary = boundary)
}


#' @rdname simplex_fast_mixed-methods
#' @export
extractAIC.simplex_fast_mixed <- function(fit, scale = 0, k = 2, ...) {
  .simplex_reml_ic_warning(fit, "extractAIC()")
  edf <- .simplex_n_est(fit)
  c(edf, -2 * fit$logLik + k * edf)
}


#' @rdname simplex_fast_mixed-methods
#' @export
model.matrix.simplex_fast_mixed <- function(
    object,
    model = c("mean", "dispersion", "random"),
    ...) {
  model <- match.arg(model)
  if (!is.null(object$x)) {
    return(object$x[[model]])
  }
  if (is.null(object$model)) {
    stop("Design matrix not stored. Refit with x = TRUE or model = TRUE.",
         call. = FALSE)
  }
  d <- object$design
  stats::model.matrix(stats::delete.response(d[[paste0("terms_", model)]]),
                      data = object$model,
                      contrasts.arg = d[[paste0("contrasts_", model)]],
                      xlev = d[[paste0("xlevels_", model)]])
}


#' @rdname simplex_fast_mixed-methods
#' @export
terms.simplex_fast_mixed <- function(x, model = c("mean", "dispersion", "random"), ...) {
  model <- match.arg(model)
  x$terms[[model]]
}


#' @rdname simplex_fast_mixed-methods
#' @export
formula.simplex_fast_mixed <- function(x, ...) {
  stats::formula(x$formula)
}


#' @rdname simplex_fast_mixed-methods
#' @export
model.frame.simplex_fast_mixed <- function(formula, ...) {
  if (is.null(formula$model)) {
    stop("Model frame not stored. Refit with model = TRUE.", call. = FALSE)
  }
  formula$model
}


#' @rdname simplex_fast_mixed-methods
#' @export
update.simplex_fast_mixed <- function(object, formula., ..., evaluate = TRUE) {
  call <- object$call
  if (is.null(call)) {
    stop("The fitted object does not contain a call to update.", call. = FALSE)
  }
  extras <- match.call(expand.dots = FALSE)$`...`

  if (!missing(formula.)) {
    call$formula <- stats::update(object$formula, formula.)
  }

  if (length(extras)) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }

  if (evaluate) eval(call, parent.frame()) else call
}


#' @rdname simplex_fast_mixed-methods
#' @export
simulate.simplex_fast_mixed <- function(object, nsim = 1, seed = NULL,
                                        re.form = NULL, ...) {
  population <- .simplex_is_population_re_form(re.form)
  if (!population) {
    return(.simplex_pad_sim(object, .simplex_simulate(object, nsim, seed)))
  }

  nsim <- as.integer(nsim)
  if (length(nsim) != 1L || is.na(nsim) || nsim < 1L) {
    stop("'nsim' must be a single positive integer.", call. = FALSE)
  }

  X <- stats::model.matrix(object, model = "mean")
  Z <- stats::model.matrix(object, model = "random")
  keep_col <- .simplex_mixed_keep(object)
  X_est <- X[, keep_col$x, drop = FALSE]
  beta_est <- unname(object$coefficients$mean[keep_col$x])
  eta_fix <- as.numeric(X_est %*% beta_est)
  if (!is.null(object$offset$mean)) {
    eta_fix <- eta_fix + as.numeric(object$offset$mean)
  }

  # All rows and clusters of the fit, including those with zero weight.
  n <- length(object$groups)
  J <- nlevels(object$groups)
  q <- as.integer(object$q)
  grp_idx <- as.integer(object$groups)
  Dt <- t(object$D)
  phi <- unname(object$dispersion.values)
  link_id <- unname(.simplex_links[[object$link$mean]])
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)

  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }

  cols <- lapply(seq_len(nsim), function(...) {
    B_star <- matrix(stats::rnorm(J * q), nrow = J, ncol = q) %*% Dt
    eta_star <- eta_fix + rowSums(Z * B_star[grp_idx, , drop = FALSE])
    mu_star <- simplex_linkinv_cpp(eta_star, mean_link = link_id, n_threads = nt)
    rsimplex(n, mu = mu_star, phi = phi)
  })
  names(cols) <- paste0("sim_", seq_len(nsim))
  rnames <- if (!is.null(object$model) && nrow(object$model) == n) {
    rownames(object$model)
  } else if (!is.null(names(object$fitted.values)) &&
             length(names(object$fitted.values)) == n) {
    names(object$fitted.values)
  } else {
    seq_len(n)
  }
  val <- structure(cols, class = "data.frame", row.names = rnames)
  attr(val, "seed") <- RNGstate
  .simplex_pad_sim(object, val)
}


#' @rdname simplex_fast_mixed-methods
#' @importFrom nlme ranef
#' @export
ranef.simplex_fast_mixed <- function(object, postVar = FALSE,
                                     method = c("mode", "mean"), ...) {
  method <- match.arg(method)
  if (method == "mode") {
    out <- object$ranef
    if (isTRUE(postVar)) {
      attr(out, "postVar") <- object$ranef.postvar
    }
    return(out)
  }

  X <- stats::model.matrix(object, model = "mean")
  W <- stats::model.matrix(object, model = "dispersion")
  Z <- stats::model.matrix(object, model = "random")
  y <- .simplex_response(object)

  keep <- .simplex_mixed_keep(object)
  X_est <- X[, keep$x, drop = FALSE]
  W_est <- W[, keep$w, drop = FALSE]

  # Scaled columns of the rows with positive weight, as in the fit.
  w <- object$prior.weights
  sc <- .mixed_scaling(.column_rms(X_est, w), .column_rms(W_est, w),
                       .column_rms(Z, w))
  ord <- object$order$ord
  if (!is.null(w)) ord <- ord[w[ord] > 0]
  J_all <- nlevels(object$groups)
  q <- as.integer(object$q)
  sizes <- tabulate(as.integer(object$groups)[ord], nbins = J_all)
  has_data <- sizes > 0L
  rows <- function(M, s) {
    M <- unname(M[ord, , drop = FALSE]) / rep(s, each = length(ord))
    storage.mode(M) <- "double"
    M
  }
  take <- function(v) if (is.null(v)) NULL else .as_double_fast(v[ord])

  m <- length(object$omega)
  est_mask <- c(keep$x, keep$w, rep(TRUE, m))
  theta_est <- sc$shift + sc$mult * as.numeric(object$par[est_mask])

  res <- simplex_mixed_ranef_aghq_cpp(
    theta = .as_double_fast(theta_est),
    y = .as_double_fast(y[ord]),
    X = rows(X_est, sc$x),
    Z = rows(Z, sc$z),
    W = rows(W_est, sc$w),
    starts = as.integer(c(0L, cumsum(sizes[has_data]))),
    q = q,
    mean_link = unname(.simplex_links[[object$link$mean]]),
    nAGQ = as.integer(object$nAGQ),
    n_threads = if (is.null(object$n_threads)) 1L else as.integer(object$n_threads),
    inner_maxit = if (is.null(object$inner_maxit)) 50L else as.integer(object$inner_maxit),
    inner_tol = if (is.null(object$inner_tol)) 1e-8 else as.numeric(object$inner_tol),
    off_mu_ = take(object$offset$mean),
    off_phi_ = take(object$offset$dispersion),
    weights_ = take(w)
  )

  .warn_mode_failed(res$mode)
  # A cluster without positive weights keeps the prior: mean zero, covariance Sigma.
  out <- matrix(0, J_all, q,
                dimnames = list(levels(object$groups), colnames(object$ranef)))
  out[has_data, ] <- res$b / rep(sc$z, each = sum(has_data))
  if (isTRUE(postVar)) {
    pv <- array(object$Sigma, c(q, q, J_all))
    pv[, , has_data] <- as.numeric(res$postvar) / as.numeric(outer(sc$z, sc$z))
    attr(out, "postVar") <- pv
  }
  out
}


#' @rdname simplex_fast_mixed-methods
#' @importFrom nlme VarCorr
#' @export
VarCorr.simplex_fast_mixed <- function(x, sigma = 1, ...) {
  if (!isTRUE(all.equal(unname(sigma), 1))) {
    warning("VarCorr(): 'sigma' has no meaning for a simplex mixed model -- ",
            "the covariance Sigma is reported on its own scale and the supplied ",
            "value is ignored.", call. = FALSE)
  }
  Sigma <- x$Sigma
  sd <- sqrt(diag(Sigma))
  corr <- suppressWarnings(stats::cov2cor(Sigma))
  structure(Sigma, stddev = sd, correlation = corr, group = x$group_name,
            class = "VarCorr.simplex_fast_mixed")
}


#' Print a Simplex Mixed-Model Variance-Covariance Matrix
#'
#' Prints the random-effect covariance matrix returned by
#' [VarCorr.simplex_fast_mixed()], together with the standard deviations and,
#' for more than one random effect, the correlation matrix.
#'
#' @param x An object of class `"VarCorr.simplex_fast_mixed"`, as returned by
#'   [VarCorr.simplex_fast_mixed()].
#' @param digits Number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The object `x`, invisibly.
#'
#' @seealso [VarCorr.simplex_fast_mixed()]
#' @examples
#' set.seed(1)
#' J <- 20; nj <- 5; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.5)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.2 - 0.5 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 5, n_threads = 1)
#' print(VarCorr(fit))
#' @export
print.VarCorr.simplex_fast_mixed <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  sd <- attr(x, "stddev")
  corr <- attr(x, "correlation")
  cat("Random effects covariance (group: ", attr(x, "group"), ")\n", sep = "")
  tab <- cbind(Variance = diag(unclass(x)), `Std.Dev.` = sd)
  print(round(tab, digits))
  if (length(sd) > 1L) {
    cat("\nCorrelations:\n")
    print(round(corr, digits))
  }
  invisible(x)
}


# Internal: validate `re.form` and return TRUE for population-level (NA/~0/~-1)
# or FALSE for conditional (NULL).
.simplex_is_population_re_form <- function(re.form) {
  if (is.null(re.form)) return(FALSE)
  if (length(re.form) == 1L && is.na(re.form)) return(TRUE)
  if (inherits(re.form, "formula") && length(re.form) == 2L &&
      deparse1(re.form[[2L]]) %in% c("0", "-1")) {
    return(TRUE)
  }
  stop("'re.form' must be NULL (conditional predictions) or NA / ~0 / ~-1 ",
       "(population-level predictions).", call. = FALSE)
}


# Internal: logical masks of the non-aliased columns of the mean (x) and
# dispersion (w) designs of a mixed fit.
.simplex_mixed_keep <- function(object) {
  p <- length(object$coefficients$mean)
  r <- length(object$coefficients$dispersion)
  al <- object[["aliased"]]
  if (is.null(al)) al <- rep(FALSE, p + r)
  list(x = !al[seq_len(p)], w = !al[p + seq_len(r)])
}


#' Predictions from a Simplex Mixed-Model Fit
#'
#' Computes predictions from a fitted `"simplex_fast_mixed"` model, either on
#' the data used for fitting or on new data. Predictions are conditional on
#' the estimated random effects by default; `re.form` requests
#' population-level predictions (random effects set to zero), and
#' `type = "marginal"` computes the population marginal expectation
#' \eqn{E_b\{g^{-1}(x_i^\top \beta + z_i^\top b)\}} by Gauss-Hermite
#' quadrature over \eqn{b \sim N_q(0, \hat\Sigma)}. When `newdata` is supplied,
#' the stored `terms` (including `predvars`), `xlevels` and `contrasts` are
#' reused so that design matrices are built consistently with the fit.
#'
#' @param object A fitted `"simplex_fast_mixed"` object.
#' @param newdata Optional new data. When `NULL`, in-sample predictions are
#'   returned.
#' @param type Type of prediction: `"response"`/`"mean"`, `"marginal"`
#'   (population marginal expectation integrating out the random effects),
#'   `"dispersion"`, `"link"` or `"both"`.
#' @param re.form Controls the random effects. `NULL` (default) includes the
#'   estimated random effects for groups seen in the fit; `NA`, `~0` or `~-1`
#'   gives population-level predictions (random effects set to zero). Any other
#'   value raises an error. Ignored when `type = "marginal"`.
#' @param nGH Integer number of Gauss-Hermite quadrature nodes used when
#'   `type = "marginal"` (default `21L`, at most `200L`).
#' @param ... Additional arguments, currently ignored.
#'
#' @return A numeric vector, list or `data.frame`, depending on `type`.
#'
#' @seealso [fastsimplexregmixed()]
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' head(predict(fit))
#' head(predict(fit, re.form = NA))
#' head(predict(fit, type = "marginal"))
#' @export
predict.simplex_fast_mixed <- function(
    object,
    newdata = NULL,
    type = c("response", "mean", "marginal", "dispersion", "link", "both"),
    re.form = NULL,
    nGH = 21L,
    ...) {
  type <- match.arg(type)

  d <- object$design
  keep_col <- .simplex_mixed_keep(object)
  beta_est <- unname(object$coefficients$mean[keep_col$x])
  gamma_est <- unname(object$coefficients$dispersion[keep_col$w])
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
  link_id <- unname(.simplex_links[[object$link$mean]])

  if (type == "marginal") {
    nGH <- as.integer(nGH)
    if (length(nGH) != 1L || is.na(nGH) || nGH < 1L || nGH > 200L) {
      stop("'nGH' must be a single positive integer, at most 200.", call. = FALSE)
    }
    if (is.null(newdata)) {
      if (!is.null(object$x)) {
        X <- object$x$mean
        Z <- object$x$random
      } else if (!is.null(object$model)) {
        X <- stats::model.matrix(stats::delete.response(d$terms_mean),
                                 data = object$model,
                                 contrasts.arg = d$contrasts_mean,
                                 xlev = d$xlevels_mean)
        Z <- stats::model.matrix(stats::delete.response(d$terms_random),
                                 data = object$model,
                                 contrasts.arg = d$contrasts_random,
                                 xlev = d$xlevels_random)
      } else {
        stop("Marginal predictions need the design matrices. Refit with ",
             "model = TRUE or x = TRUE, or supply 'newdata'.", call. = FALSE)
      }
      X_est <- X[, keep_col$x, drop = FALSE]
      storage.mode(X_est) <- "double"
      storage.mode(Z) <- "double"
      mu_m <- simplex_mixed_marginal_predict_cpp(
        beta = beta_est,
        X = X_est,
        Z = Z,
        D = object$D,
        mean_link = link_id,
        nGH = nGH,
        off_mu_ = object$offset$mean,
        n_threads = nt
      )
      obs_nms <- names(object$fitted.values)
      return(.simplex_pad(object, stats::setNames(as.numeric(mu_m), obs_nms)))
    }

    newdata <- .simplex_check_data(newdata)
    nms <- rownames(newdata)
    parts <- c("mean", "random")
    terms_list <- stats::setNames(
      lapply(parts, function(nm) d[[paste0("terms_", nm)]]),
      parts
    )
    contrasts_list <- lapply(parts, function(nm) d[[paste0("contrasts_", nm)]])
    xlev_list <- lapply(parts, function(nm) d[[paste0("xlevels_", nm)]])
    des <- .simplex_predict_design(newdata, terms_list, contrasts_list, xlev_list)
    if (des$n == 0L || !any(des$keep)) {
      return(stats::setNames(rep(NA_real_, des$n), nms))
    }
    X_est <- des$matrices$mean[, keep_col$x, drop = FALSE]
    Z_est <- des$matrices$random
    storage.mode(X_est) <- "double"
    storage.mode(Z_est) <- "double"
    off_mu <- .simplex_check_offset(
      .simplex_offset(d$terms_mean, des$frames$mean),
      nrow(X_est), "mean"
    )
    mu_m <- simplex_mixed_marginal_predict_cpp(
      beta = beta_est,
      X = X_est,
      Z = Z_est,
      D = object$D,
      mean_link = link_id,
      nGH = nGH,
      off_mu_ = off_mu,
      n_threads = nt
    )
    return(stats::setNames(.simplex_expand(as.numeric(mu_m), des$keep), nms))
  }

  population <- .simplex_is_population_re_form(re.form)
  need_mean <- type %in% c("response", "mean", "link", "both")
  need_disp <- type %in% c("dispersion", "link", "both")

  if (is.null(newdata)) {
    phi <- .simplex_pad(object, object$dispersion.values)
    eta_phi <- .simplex_pad(object, object$linear.predictors$dispersion)

    if (!population) {
      mu <- .simplex_pad(object, object$fitted.values)
      eta_mu <- .simplex_pad(object, object$linear.predictors$mean)
    } else if (need_mean) {
      if (!is.null(object$x)) {
        X <- object$x$mean
      } else if (!is.null(object$model)) {
        X <- stats::model.matrix(stats::delete.response(d$terms_mean),
                                 data = object$model,
                                 contrasts.arg = d$contrasts_mean,
                                 xlev = d$xlevels_mean)
      } else {
        stop("Population-level predictions need the design. Refit with ",
             "model = TRUE or x = TRUE, or supply 'newdata'.", call. = FALSE)
      }
      X_est <- X[, keep_col$x, drop = FALSE]
      storage.mode(X_est) <- "double"
      empty_mat <- matrix(0, 0L, 0L)
      pred_pop <- simplex_mixed_predict_new_cpp(
        theta = beta_est,
        X = X_est, Z = empty_mat, W = empty_mat,
        b = empty_mat, grp_idx = integer(0),
        mean_link = link_id, include_re = FALSE,
        off_mu_ = object$offset$mean, off_phi_ = NULL,
        n_threads = nt, which = 1L
      )
      obs_nms <- names(object$fitted.values)
      mu <- .simplex_pad(object, stats::setNames(as.numeric(pred_pop$mu), obs_nms))
      eta_mu <- .simplex_pad(object, stats::setNames(as.numeric(pred_pop$eta_mu), obs_nms))
    }
  } else {
    newdata <- .simplex_check_data(newdata)
    nms <- rownames(newdata)
    has_disp <- isTRUE(d$has_dispersion_formula)

    if (!need_mean && !has_disp) {
      return(stats::setNames(rep(exp(gamma_est[1L]), nrow(newdata)), nms))
    }

    parts <- character(0)
    if (need_mean) parts <- c(parts, "mean")
    if (need_disp && has_disp) parts <- c(parts, "dispersion")
    if (need_mean && !population) parts <- c(parts, "random")
    terms_list <- stats::setNames(
      lapply(parts, function(nm) d[[paste0("terms_", nm)]]),
      parts
    )
    contrasts_list <- lapply(parts, function(nm) d[[paste0("contrasts_", nm)]])
    xlev_list <- lapply(parts, function(nm) d[[paste0("xlevels_", nm)]])
    extra <- if (need_mean && !population) d$group_name else character(0)

    des <- .simplex_predict_design(newdata, terms_list, contrasts_list,
                                   xlev_list, extra_vars = extra)

    if (des$n == 0L || !any(des$keep)) {
      na_vec <- stats::setNames(rep(NA_real_, des$n), nms)
      mu <- phi <- eta_mu <- eta_phi <- na_vec
    } else {
      empty_mat <- matrix(0, 0L, 0L)
      X_est <- empty_mat
      W_est <- empty_mat
      Z_est <- empty_mat
      b_mat <- empty_mat
      grp_idx <- integer(0)
      off_mu <- NULL
      off_phi <- NULL

      if (need_mean) {
        X_est <- des$matrices$mean[, keep_col$x, drop = FALSE]
        off_mu <- .simplex_check_offset(
          .simplex_offset(d$terms_mean, des$frames$mean),
          nrow(X_est), "mean"
        )
        if (!population) {
          Z_est <- des$matrices$random
          b_mat <- object$ranef
          grp <- as.character(newdata[[d$group_name]])[des$keep]
          known <- match(grp, rownames(object$ranef))
          unseen <- is.na(known)
          if (any(unseen)) {
            warning("predict(): ", sum(unseen), " row(s) of 'newdata' belong to ",
                    "group level(s) not seen in the fit; their random effect is ",
                    "taken to be zero.", call. = FALSE)
          }
          grp_idx <- ifelse(unseen, -1L, as.integer(known) - 1L)
        }
      }

      if (need_disp) {
        if (has_disp) {
          W_est <- des$matrices$dispersion[, keep_col$w, drop = FALSE]
          off_phi <- .simplex_check_offset(
            .simplex_offset(d$terms_dispersion, des$frames$dispersion),
            nrow(W_est), "dispersion"
          )
        } else {
          W_est <- matrix(1.0, nrow = nrow(X_est), ncol = 1L)
        }
      }

      if (need_mean && need_disp) {
        which_id <- 0L
        th <- c(beta_est, gamma_est)
      } else if (need_mean) {
        which_id <- 1L
        th <- beta_est
      } else {
        which_id <- 2L
        th <- gamma_est
      }

      pred <- simplex_mixed_predict_new_cpp(
        theta = th,
        X = X_est, Z = Z_est, W = W_est,
        b = b_mat, grp_idx = grp_idx,
        mean_link = link_id,
        include_re = (need_mean && !population),
        off_mu_ = off_mu, off_phi_ = off_phi,
        n_threads = nt,
        which = which_id
      )

      if (need_mean) {
        mu <- stats::setNames(.simplex_expand(as.numeric(pred$mu), des$keep), nms)
        eta_mu <- stats::setNames(.simplex_expand(as.numeric(pred$eta_mu), des$keep), nms)
      }
      if (need_disp) {
        phi <- stats::setNames(.simplex_expand(as.numeric(pred$phi), des$keep), nms)
        eta_phi <- stats::setNames(.simplex_expand(as.numeric(pred$eta_phi), des$keep), nms)
      }
    }
  }

  switch(
    type,
    response = mu,
    mean = mu,
    dispersion = phi,
    link = list(mean = eta_mu, dispersion = eta_phi),
    both = data.frame(mu = unname(mu), phi = unname(phi), row.names = names(mu))
  )
}


#' Diagnostic Plots for a Simplex Mixed-Model Fit
#'
#' Diagnostic plots built with \pkg{ggplot2}, sharing the panels of
#' [plot.simplex_fast()] based on conditional residuals.
#'
#' @param x A fitted `"simplex_fast_mixed"` object.
#' @param which Integer subset of `1:4` selecting panels.
#' @param type Type of residual used in panels 1-3: `"quantile"` (default),
#'   `"deviance"`, `"pearson"`, `"response"`, `"stdPerr"`, `"stdscor"` or
#'   `"adjvar"`. See [residuals.simplex_fast_mixed()].
#' @param smooth Logical; add a LOESS smoother.
#' @param ... Additional arguments, currently ignored.
#'
#' @return Invisibly, a `ggplot`/\pkg{patchwork} object or a list of `ggplot`s.
#' @seealso [fastsimplexregmixed()], [plot.simplex_fast()]
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' if (requireNamespace("ggplot2", quietly = TRUE)) p <- plot(fit, which = 1:2)
#' @export
plot.simplex_fast_mixed <- function(
    x,
    which = 1:4,
    type = c("quantile", "deviance", "pearson", "response",
             "stdPerr", "stdscor", "adjvar"),
    smooth = TRUE,
    ...) {
  .simplex_diag_plot(x, which = which, type = match.arg(type), smooth = smooth)
}


#' Print a Simplex Mixed-Model Fit
#'
#' Compactly prints a fitted `"simplex_fast_mixed"` object: the formula, the
#' random-effects specification, links, number of observations and groups,
#' fit statistics, convergence status, fixed-effect coefficients and the
#' estimated random-effect covariance.
#'
#' @param x A fitted `"simplex_fast_mixed"` object.
#' @param digits Number of significant digits.
#' @param ... Additional arguments, currently ignored.
#' @return The object `x`, invisibly.
#' @seealso [fastsimplexregmixed()], [summary.simplex_fast_mixed()]
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' print(fit)
#' @export
print.simplex_fast_mixed <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nFast simplex mixed model with variable dispersion\n")
  cat("Formula: "); print(stats::formula(x$formula), showEnv = FALSE)
  cat("Random:  "); print(x$random, showEnv = FALSE)
  cat("Mean link:", x$link$mean, "| Dispersion link:", x$link$dispersion, "\n")
  if (identical(x$estimation_type, "REML")) {
    cat("Estimation: REML\n")
  }
  cat("Observations:", x$nobs, "| Groups:", x$ngrps, "| nAGQ:", x$nAGQ, "\n")
  cat("Log-likelihood:", formatC(x$logLik, digits = digits, format = "fg"),
      "| AIC:", formatC(x$AIC, digits = digits, format = "fg"),
      "| BIC:", formatC(x$BIC, digits = digits, format = "fg"), "\n")
  if (identical(x$estimation_type, "REML") && !is.null(x$reml_logLik)) {
    cat("REML log-likelihood:", formatC(x$reml_logLik, digits = digits, format = "fg"), "\n")
  }
  cat("Convergence:", x$convergence, "-", x$message, "\n\n")

  cat("Mean coefficients [", x$link$mean, " link]:\n", sep = "")
  print(round(x$coefficients$mean, digits))
  cat("\nDispersion coefficients [log link]:\n")
  print(round(x$coefficients$dispersion, digits))
  cat("\nRandom-effect covariance (group: ", x$group_name, "):\n", sep = "")
  print(round(x$Sigma, digits))
  invisible(x)
}


#' Summarize a Simplex Mixed-Model Fit
#'
#' Produces a summary of a fitted `"simplex_fast_mixed"` object, including
#' coefficient tables with standard errors, Wald z-statistics and p-values for
#' the fixed-effect mean and dispersion submodels, together with the
#' estimated random-effect covariance.
#'
#' @param object A fitted `"simplex_fast_mixed"` object.
#' @param x A `"summary.simplex_fast_mixed"` object.
#' @param digits Number of significant digits.
#' @param ... Additional arguments, currently ignored.
#' @return An object of class `"summary.simplex_fast_mixed"`, containing the
#'   fixed-effect coefficient tables (`mean` and `dispersion`), the
#'   random-effect variance-covariance summary (`varcorr`), quantile residuals,
#'   fit statistics (`logLik`, `AIC`, `BIC` and `pseudo.r.squared`, the squared
#'   correlation between \eqn{g(y)} and the conditional linear predictor
#'   \eqn{\hat\eta_\mu} following Ferrari and Cribari-Neto, 2004), the
#'   `estimation_type` and, for REML fits, `reml_logLik`, and optimizer
#'   diagnostics. The `print` method returns its argument invisibly.
#' @seealso [fastsimplexregmixed()]
#'
#' @examples
#' set.seed(1)
#' J <- 40; nj <- 8; n <- J * nj
#' dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
#' fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' summary(fit)
#' @export
summary.simplex_fast_mixed <- function(object, ...) {
  p <- length(object$coefficients$mean)
  r <- length(object$coefficients$dispersion)
  est <- object$par
  se <- object$standard_errors
  z <- est / se
  pval <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  full <- cbind(Estimate = est, `Std. Error` = se, `z value` = z, `Pr(>|z|)` = pval)

  mean_tab <- full[seq_len(p), , drop = FALSE]
  disp_tab <- full[p + seq_len(r), , drop = FALSE]
  rownames(mean_tab) <- names(object$coefficients$mean)
  rownames(disp_tab) <- names(object$coefficients$dispersion)

  structure(
    list(
      call = object$call, formula = object$formula, random = object$random,
      link = object$link,
      coefficients = list(mean = mean_tab, dispersion = disp_tab),
      varcorr = VarCorr.simplex_fast_mixed(object),
      quantile.residuals = .simplex_resid_raw(object, "quantile"),
      pseudo.r.squared = object$pseudo.r.squared,
      logLik = object$logLik, AIC = object$AIC, BIC = object$BIC,
      estimation_type = object$estimation_type,
      reml_logLik = object$reml_logLik,
      nobs = object$nobs, ngrps = object$ngrps, nAGQ = object$nAGQ,
      vcov_rank = object$vcov_rank,
      vcov_pseudo = object$vcov_pseudo,
      vcov_condition = object$vcov_condition,
      n_saturated = object$n_saturated,
      aliased = object$aliased,
      npar = .simplex_n_est(object),
      inference = !isFALSE(object$inference),
      no_inference = is.null(object$vcov),
      convergence = object$convergence, message = object$message,
      iterations = object$iterations
    ),
    class = "summary.simplex_fast_mixed"
  )
}


#' @rdname summary.simplex_fast_mixed
#' @export
print.summary.simplex_fast_mixed <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n"); print(x$call)

  if (!is.null(x$convergence) && x$convergence != 0L) {
    cat("\n*** MODEL DID NOT CONVERGE (code ", x$convergence, ": ", x$message,
        ") -- results below are UNRELIABLE. ***\n", sep = "")
  }

  cat("\nQuantile residuals:\n")
  rq <- stats::quantile(x$quantile.residuals, c(0, 0.25, 0.5, 0.75, 1),
                        names = FALSE, na.rm = TRUE)
  names(rq) <- c("Min", "1Q", "Median", "3Q", "Max")
  print(round(rq, digits + 1L))

  cat("\nCoefficients (mean model with ", x$link$mean, " link):\n", sep = "")
  stats::printCoefmat(x$coefficients$mean, digits = digits, signif.legend = FALSE)
  cat("\nCoefficients (dispersion model with ", x$link$dispersion, " link):\n", sep = "")
  stats::printCoefmat(x$coefficients$dispersion, digits = digits)

  cat("\nRandom effects:\n")
  print(x$varcorr, digits = digits)

  cat("\nLog-likelihood:", formatC(x$logLik, digits = digits, format = "fg"),
      "| AIC:", formatC(x$AIC, digits = digits, format = "fg"),
      "| BIC:", formatC(x$BIC, digits = digits, format = "fg"), "\n")
  if (identical(x$estimation_type, "REML") && !is.null(x$reml_logLik)) {
    cat("Estimation: REML | REML log-likelihood:",
        formatC(x$reml_logLik, digits = digits, format = "fg"), "\n")
  }
  cat("Pseudo R-squared:", formatC(x$pseudo.r.squared, digits = digits, format = "fg"),
      "| Observations:", x$nobs, "| Groups:", x$ngrps, "| nAGQ:", x$nAGQ,
      "| Iterations:", x$iterations, "\n")
  .simplex_print_diagnostics(x)
  cat("Convergence:", x$convergence, "-", x$message, "\n")
  invisible(x)
}
