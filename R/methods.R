#' @title Extractor Methods for Simplex Regression Fits
#'
#' @description
#' Standard extractor, inference and diagnostic methods for objects of class
#' `"simplex_fast"` produced by [fastsimplexreg()]. They mirror the conventions
#' of the corresponding generics for linear and generalized linear models.
#'
#' \describe{
#'   \item{`coef`}{Returns the estimated coefficients. `model = "all"` returns
#'     the full vector, `"mean"` the mean submodel and `"dispersion"` the
#'     dispersion submodel.}
#'   \item{`vcov`}{Returns the variance-covariance matrix of the estimable
#'     parameters for `"all"` (default), `"mean"` or `"dispersion"`.}
#'   \item{`logLik`}{Returns the log-likelihood at the estimates, with
#'     attributes `df` (number of estimable parameters; aliased coefficients
#'     are not counted) and `nobs`, and class `"logLik"`. For `type = "ML"` it
#'     is the maximized log-likelihood; for `type = "REML"` it is the
#'     log-likelihood evaluated at the REML estimates, and the maximized
#'     restricted log-likelihood is stored as `reml_logLik`.}
#'   \item{`AIC`, `BIC`}{Information criteria computed from `logLik`. For
#'     REML fits they use the log-likelihood evaluated at the REML estimates,
#'     which is not maximized, and a warning asks to compare models with
#'     `type = "ML"` fits.}
#'   \item{`nobs`}{Returns the number of observations with positive prior
#'     weight, as [stats::nobs()] does for `glm` fits. It is also used by
#'     `df.residual` and `BIC`.}
#'   \item{`fitted`}{Returns the fitted means (`model = "mean"`) or fitted
#'     dispersions (`model = "dispersion"`).}
#'   \item{`residuals`}{Returns residuals:
#'     `"quantile"` (the default; Dunn and Smyth, 1996,
#'     \eqn{\Phi^{-1}\{F(y_i;\hat\mu_i,\hat\phi_i)\}}, deterministic for the
#'     continuous simplex distribution),
#'     `"response"` (\eqn{y - \hat\mu}),
#'     `"pearson"` (\eqn{(y - \hat\mu)/\sqrt{\hat\phi\,V(\hat\mu)}} with
#'     \eqn{V(\mu) = \{\mu(1-\mu)\}^3}),
#'     `"deviance"` (\eqn{\mathrm{sign}(y-\hat\mu)\sqrt{d(y;\hat\mu)/\hat\phi}}),
#'     `"stdPerr"` (standardized Pearson residuals using the exact simplex
#'     variance),
#'     `"stdscor"` (standardized score residuals), and
#'     `"adjvar"` (adjusted dependent variable on the mean link scale).
#'     With prior weights \eqn{w_i}, the Pearson, deviance, standardized
#'     Pearson and standardized score residuals are multiplied by
#'     \eqn{\sqrt{w_i}}, as in [stats::residuals.glm()], so that the squared
#'     deviance residuals sum to the scaled deviance. The quantile, response and
#'     adjusted-dependent residuals are not weighted.}
#'   \item{`confint`}{Returns Wald confidence intervals
#'     \eqn{\hat\theta \pm z_{1-\alpha/2}\,\mathrm{SE}(\hat\theta)}
#'     (`method = "wald"`, default) or profile-likelihood confidence intervals
#'     (`method = "profile"`).}
#'   \item{`weights`}{Returns the prior observation weights (padded under
#'     `na.exclude`), or `NULL` for unweighted fits.}
#'   \item{`deviance`}{Returns the unscaled deviance
#'     \eqn{\sum_i w_i\, d(y_i;\hat\mu_i)}, or `type = "scaled"` for
#'     \eqn{\sum_i w_i\, d(y_i;\hat\mu_i)/\hat\phi_i}, with \eqn{w_i} the
#'     prior weights (1 when absent).}
#'   \item{`anova`}{Compares two or more nested `"simplex_fast"` and/or
#'     `"simplex_fast_mixed"` fits via likelihood-ratio tests. When
#'     `boundary = TRUE` (default) and a consecutive pair differs solely by
#'     adding one random effect (unchanged fixed-effect degrees of freedom),
#'     computes the boundary-adjusted chi-bar-squared p-value of Self and Liang
#'     (1987) and Stram and Lee (1994). REML fits are compared through their
#'     restricted log-likelihoods `reml_logLik`, and only with other REML fits
#'     of the same kind (fixed-effects or mixed) that share the estimable mean
#'     design, response, prior weights, mean offset and mean link; any other
#'     combination involving a REML fit is an error asking to refit with
#'     `type = "ML"`.}
#'   \item{`extractAIC`}{Returns `c(edf, AIC)` with penalty `k` (default `2`),
#'     enabling compatibility with stepwise selection utilities.}
#'   \item{`hatvalues`}{Returns diagonal leverage values
#'     \eqn{h_{ii} = w_{\mu,i}\, x_i^\top (X^\top W_\mu X)^{-1} x_i}, with
#'     \eqn{W_\mu = \mathrm{diag}(w_{\mu,i})} the expected Fisher information
#'     weights of the mean submodel, \eqn{w_{\mu,i} = w_i (\mu_i')^2
#'     [1/\{\hat\phi_i \hat u_i^3\} + 3/\hat u_i]},
#'     \eqn{\hat u_i = \hat\mu_i(1 - \hat\mu_i)}, which include the prior
#'     weights \eqn{w_i}. They sum to the number of estimable mean
#'     coefficients. A mean saturated at the numerical boundary of the link
#'     has leverage 0, as it does not contribute to the score.}
#'   \item{`cooks.distance`}{Returns approximate Cook's distances
#'     \eqn{D_i = r_{S,i}^2 \, h_{ii} / \{p_{\mathrm{est}} (1 - h_{ii})^2\}}
#'     combining the (weighted) standardized score residuals and the
#'     leverages.}
#'   \item{`estfun`, `bread`}{\pkg{sandwich} methods returning the per-observation
#'     score matrix \eqn{\partial \ell_i / \partial \theta} and the inverse
#'     average information matrix \eqn{n\,\widehat{\mathrm{Var}}(\hat\theta)}
#'     for robust sandwich covariance estimation.}
#'   \item{`model.matrix`}{Returns the mean (`model = "mean"`) or dispersion
#'     (`model = "dispersion"`) design matrix. Requires `x = TRUE` or
#'     `model = TRUE` at fitting time.}
#'   \item{`terms`}{Returns the `"terms"` object for the mean or dispersion
#'     submodel.}
#'   \item{`formula`}{Returns the (multi-part) model formula.}
#'   \item{`model.frame`}{Returns the stored model frame (requires
#'     `model = TRUE` at fitting time).}
#'   \item{`update`}{Refits the model with a modified formula and/or arguments,
#'     preserving the multi-part (`|`) \pkg{Formula} structure.}
#' }
#'
#' @param object,x,formula,fit An object of class `"simplex_fast"` (the
#'   argument name matches the corresponding generic).
#' @param model For `hatvalues` and `cooks.distance`, an object of class
#'   `"simplex_fast"`. For `coef` and `vcov`, one of `"all"`, `"mean"` or
#'   `"dispersion"`; for `fitted`, `model.matrix` and `terms`, one of `"mean"`
#'   or `"dispersion"`.
#' @param formula. For `update`, a change to the model formula, following the
#'   conventions of [stats::update.formula()].
#' @param evaluate For `update`, logical; if `TRUE` (default) the updated call
#'   is evaluated and the refitted model returned, otherwise the updated call is
#'   returned unevaluated.
#' @param type For `residuals`, one of `"quantile"`, `"response"`, `"pearson"`,
#'   `"deviance"`, `"stdPerr"`, `"stdscor"` or `"adjvar"`. For `deviance`,
#'   `"unscaled"` (default) or `"scaled"`.
#' @param parm For `confint`, a specification of which parameters to report,
#'   either numeric indices (including negative indices) or parameter names.
#'   Defaults to all.
#' @param level For `confint`, the confidence level.
#' @param method For `confint`, `"wald"` (default) for Wald intervals or
#'   `"profile"` for profile-likelihood intervals.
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
#' @param k For `AIC` and `extractAIC`, numeric penalty per parameter (defaults
#'   to `2`).
#' @param ... Additional arguments passed to methods (for `anova`, additional
#'   fitted `"simplex_fast"` or `"simplex_fast_mixed"` models to compare).
#'
#' @return `coef`, `fitted`, `residuals`, `hatvalues`, `cooks.distance`, `AIC`,
#'   `BIC` and `nobs` return numeric vectors; `vcov`, `confint`, `model.matrix`, `estfun`
#'   and `bread` return matrices; `logLik` returns a `"logLik"` object;
#'   `deviance` returns a single number; `extractAIC` returns a length-2 numeric
#'   vector; `anova` returns an `"anova"` data frame; `terms`, `formula` and
#'   `model.frame` return the corresponding model-description objects; `update`
#'   returns a refitted `"simplex_fast"` object or an unevaluated call.
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, **5**(3), 236--244.
#' \doi{10.1080/10618600.1996.10474708}
#'
#' Jorgensen, B. (1997). *The Theory of Dispersion Models*.
#' Chapman & Hall, London.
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
#' Zhang, P., Qiu, Z. and Shi, C. (2016).
#' simplexreg: An R Package for Regression Analysis of Proportional Data Using
#' the Simplex Distribution.
#' *Journal of Statistical Software*, **71**(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' @seealso [fastsimplexreg()], [summary.simplex_fast()], [predict.simplex_fast()],
#'   [plot.simplex_fast()], [simulate.simplex_fast()]
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
#' mu <- simplex_linkinv(0.2 + 0.7 * dat$x1, link = "logit")
#' dat$y <- rsimplex(n, mu, exp(-0.5 + 0.4 * dat$z1))
#' fit0 <- fastsimplexreg(y ~ 1 | z1, data = dat, n_threads = 1L)
#' fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L, x = TRUE)
#' coef(fit)
#' coef(fit, model = "mean")
#' vcov(fit, model = "mean")
#' logLik(fit)
#' AIC(fit)
#' anova(fit0, fit)
#' nobs(fit)
#' deviance(fit)
#' head(fitted(fit))
#' head(residuals(fit, type = "stdscor"))
#' head(hatvalues(fit))
#' head(cooks.distance(fit))
#' confint(fit)
#' head(model.matrix(fit, model = "mean"))
#' formula(fit)
#'
#' @name simplex_fast-methods
#' @rdname simplex_fast-methods
#' @export
coef.simplex_fast <- function(object, model = c("all", "mean", "dispersion"), ...) {
  model <- match.arg(model)
  switch(
    model,
    all = object$par,
    mean = object$coefficients$mean,
    dispersion = object$coefficients$dispersion
  )
}


#' @rdname simplex_fast-methods
#' @export
vcov.simplex_fast <- function(object, model = c("all", "mean", "dispersion"), ...) {
  if (is.null(object$vcov)) {
    .simplex_vcov_error(object)
  }
  model <- match.arg(model)
  if (model == "all") return(object$vcov)

  p_full <- length(object$coefficients$mean)
  q_full <- length(object$coefficients$dispersion)
  al <- object[["aliased"]]
  if (is.null(al)) al <- rep(FALSE, p_full + q_full)
  keep_x <- !al[seq_len(p_full)]
  keep_z <- !al[p_full + seq_len(q_full)]
  p_est <- sum(keep_x)
  q_est <- sum(keep_z)

  if (model == "mean") {
    return(object$vcov[seq_len(p_est), seq_len(p_est), drop = FALSE])
  }
  idx <- p_est + seq_len(q_est)
  vc <- object$vcov[idx, idx, drop = FALSE]
  dn <- names(object$coefficients$dispersion)[keep_z]
  dimnames(vc) <- list(dn, dn)
  vc
}


#' @rdname simplex_fast-methods
#' @export
logLik.simplex_fast <- function(object, ...) {
  out <- object$logLik
  attr(out, "df") <- .simplex_n_est(object)
  attr(out, "nobs") <- object$nobs
  class(out) <- "logLik"
  out
}


#' @rdname simplex_fast-methods
#' @export
nobs.simplex_fast <- function(object, ...) object$nobs


# Internal: AIC/BIC of a REML fit use the ML log-likelihood evaluated at the
# REML estimates, which is not maximized, so values are not comparable between
# models with different mean designs. `...` takes further models to be compared.
.simplex_reml_ic_warning <- function(object, what, ...) {
  is_reml <- function(o) {
    inherits(o, c("simplex_fast", "simplex_fast_mixed", "simplex_zois")) &&
      (identical(o$estimation_type, "REML") || identical(o$type, "REML"))
  }
  reml <- any(vapply(list(object, ...), is_reml, logical(1)))
  if (reml) {
    warning(what, " of a REML fit uses the log-likelihood evaluated at the REML ",
            "estimates, not a maximized log-likelihood; compare models using ",
            "fits with type = \"ML\".", call. = FALSE)
  }
  invisible(reml)
}


#' @rdname simplex_fast-methods
#' @importFrom stats AIC BIC
#' @export
AIC.simplex_fast <- function(object, ..., k = 2) {
  .simplex_reml_ic_warning(object, "AIC", ...)
  NextMethod()
}


#' @rdname simplex_fast-methods
#' @export
BIC.simplex_fast <- function(object, ...) {
  .simplex_reml_ic_warning(object, "BIC", ...)
  NextMethod()
}


#' @rdname simplex_fast_mixed-methods
#' @export
AIC.simplex_fast_mixed <- function(object, ..., k = 2) {
  .simplex_reml_ic_warning(object, "AIC", ...)
  NextMethod()
}


#' @rdname simplex_fast_mixed-methods
#' @export
BIC.simplex_fast_mixed <- function(object, ...) {
  .simplex_reml_ic_warning(object, "BIC", ...)
  NextMethod()
}


#' @rdname simplex_fast-methods
#' @export
fitted.simplex_fast <- function(object, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  .simplex_pad(object,
               if (model == "mean") object$fitted.values
               else object$dispersion.values)
}


#' @rdname simplex_fast-methods
#' @export
residuals.simplex_fast <- function(
    object,
    type = c("quantile", "response", "pearson", "deviance",
             "stdPerr", "stdscor", "adjvar"),
    ...) {
  type <- match.arg(type)
  .simplex_pad(object, .simplex_resid_raw(object, type))
}


#' @rdname simplex_fast-methods
#' @export
deviance.simplex_fast <- function(object,
                                  type = c("unscaled", "scaled"), ...) {
  .simplex_deviance(object, match.arg(type))
}


# Internal: simplex deviance of a fit from its fitted values, computed in C++.
.simplex_deviance <- function(object, type) {
  mu <- object$fitted.values
  y <- .simplex_response(object)
  phi <- object$dispersion.values
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
  simplex_deviance_cpp(
    y = .as_double_fast(y),
    mu = .as_double_fast(mu),
    phi = .as_double_fast(phi),
    scaled = (type == "scaled"),
    n_threads = nt,
    weights_ = object$prior.weights
  )
}


#' @rdname simplex_fast-methods
#' @export
anova.simplex_fast <- function(object, ..., test = c("Chisq", "none"),
                               boundary = TRUE) {
  .simplex_anova(list(object, ...), test = match.arg(test),
                 boundary = boundary)
}


#' @rdname simplex_fast-methods
#' @export
extractAIC.simplex_fast <- function(fit, scale = 0, k = 2, ...) {
  .simplex_reml_ic_warning(fit, "extractAIC()")
  edf <- .simplex_n_est(fit)
  c(edf, -2 * fit$logLik + k * edf)
}


# Internal: unpadded leverage diagonal for simplex_fast objects.
.simplex_hatvalues_raw <- function(model) {
  X <- stats::model.matrix(model, model = "mean")
  p_full <- ncol(X)
  al <- model[["aliased"]]
  if (!is.null(al) && any(al[seq_len(p_full)])) {
    X <- X[, !al[seq_len(p_full)], drop = FALSE]
  }
  storage.mode(X) <- "double"
  nt <- if (is.null(model$n_threads)) 1L else as.integer(model$n_threads)
  disp_name <- if (is.null(model$link$dispersion)) "log" else model$link$dispersion
  disp_id <- .normalize_disp_link(disp_name)$id
  h <- simplex_hatvalues_cpp(
    eta_mu = .as_double_fast(model$linear.predictors$mean),
    eta_phi = .as_double_fast(model$linear.predictors$dispersion),
    X = X,
    mean_link = unname(.simplex_links[[model$link$mean]]),
    n_threads = nt,
    disp_link = disp_id,
    weights_ = model$prior.weights
  )
  stats::setNames(as.numeric(h), names(model$fitted.values))
}


#' @rdname simplex_fast-methods
#' @export
hatvalues.simplex_fast <- function(model, ...) {
  .simplex_pad(model, .simplex_hatvalues_raw(model))
}


#' @rdname simplex_fast-methods
#' @export
cooks.distance.simplex_fast <- function(model, ...) {
  h <- .simplex_hatvalues_raw(model)
  r_s <- .simplex_resid_raw(model, "stdscor")
  p_full <- length(model$coefficients$mean)
  al <- model[["aliased"]]
  p_est <- if (is.null(al)) p_full else sum(!al[seq_len(p_full)])
  d <- (r_s^2 * h) / (p_est * (1 - h)^2)
  .simplex_pad(model, stats::setNames(as.numeric(d), names(model$fitted.values)))
}


#' @rdname simplex_fast-methods
#' @exportS3Method sandwich::estfun
estfun.simplex_fast <- function(x, ...) {
  X <- stats::model.matrix(x, model = "mean")
  Z <- stats::model.matrix(x, model = "dispersion")
  p_full <- ncol(X)
  q_full <- ncol(Z)
  al <- x[["aliased"]]
  if (!is.null(al) && any(al)) {
    X <- X[, !al[seq_len(p_full)], drop = FALSE]
    Z <- Z[, !al[p_full + seq_len(q_full)], drop = FALSE]
    theta_est <- x$par[!al]
  } else {
    theta_est <- x$par
  }
  storage.mode(X) <- "double"
  storage.mode(Z) <- "double"

  y <- .simplex_response(x)
  nt <- if (is.null(x$n_threads)) 1L else as.integer(x$n_threads)
  disp_name <- if (is.null(x$link$dispersion)) "log" else x$link$dispersion
  disp_id <- .normalize_disp_link(disp_name)$id
  S <- simplex_score_obs_cpp(
    theta = .as_double_fast(theta_est),
    y = .as_double_fast(y),
    X = X,
    Z = Z,
    mean_link = unname(.simplex_links[[x$link$mean]]),
    n_threads = nt,
    off_mu_ = x$offset$mean,
    off_phi_ = x$offset$dispersion,
    disp_link = disp_id,
    weights_ = x$prior.weights
  )
  dimnames(S) <- list(names(x$fitted.values), names(theta_est))
  S
}


#' @rdname simplex_fast-methods
#' @exportS3Method sandwich::bread
bread.simplex_fast <- function(x, ...) {
  # sandwich() averages over the rows of estfun(), including zero-weight rows.
  stats::vcov(x) * length(x$fitted.values)
}


#' @rdname simplex_fast-methods
#' @export
model.matrix.simplex_fast <- function(object, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  key <- if (model == "mean") "mean" else "dispersion"

  if (!is.null(object$x)) {
    return(object$x[[key]])
  }
  if (is.null(object$model)) {
    stop(
      "Design matrix not stored. Refit with x = TRUE or model = TRUE.",
      call. = FALSE
    )
  }

  if (model == "mean") {
    mm <- stats::model.matrix(
      object$terms$mean,
      data = object$model,
      contrasts.arg = object$design$contrasts_mean
    )
  } else if (isTRUE(object$design$has_dispersion_formula)) {
    mm <- stats::model.matrix(
      object$terms$dispersion,
      data = object$model,
      contrasts.arg = object$design$contrasts_dispersion
    )
  } else {
    mm <- matrix(
      1.0,
      nrow = length(object$fitted.values),
      ncol = 1L,
      dimnames = list(rownames(object$model), "(Intercept)")
    )
  }
  mm
}


#' @rdname simplex_fast-methods
#' @export
terms.simplex_fast <- function(x, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  x$terms[[model]]
}


#' @rdname simplex_fast-methods
#' @export
formula.simplex_fast <- function(x, ...) {
  stats::formula(x$formula)
}


#' @rdname simplex_fast-methods
#' @export
model.frame.simplex_fast <- function(formula, ...) {
  if (is.null(formula$model)) {
    stop("Model frame not stored. Refit with model = TRUE.", call. = FALSE)
  }
  formula$model
}


#' @rdname simplex_fast-methods
#' @export
update.simplex_fast <- function(object, formula., ..., evaluate = TRUE) {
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


#' @rdname simplex_fast-methods
#' @export
weights.simplex_fast <- function(object, ...) {
  if (is.null(object$prior.weights)) return(NULL)
  .simplex_pad(object, object$prior.weights)
}


#' @rdname simplex_fast-methods
#' @export
confint.simplex_fast <- function(object, parm, level = 0.95,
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
  ci <- .simplex_profile_ci_fixed(object, spec$idx, level)
  colnames(ci) <- spec$col_names
  rownames(ci) <- spec$row_names
  ci
}


#' @title Predictions from a Simplex Regression Fit
#'
#' @description
#' Computes predictions from a fitted `"simplex_fast"` model, either on the
#' data used for fitting or on new data. When `newdata` is supplied, the stored
#' `terms` (including `predvars` for data-dependent bases such as `poly()`,
#' `scale()` and `splines::ns()`), `xlevels` and `contrasts` are reused so that
#' design matrices are built consistently with the fit. Only the submodel
#' required by `type` is evaluated on `newdata`.
#'
#' @param object An object of class `"simplex_fast"`.
#' @param newdata Optional `data.frame` of new observations. When `NULL`, the
#'   fitted values are returned.
#' @param type Type of prediction: `"response"` or `"mean"` (fitted mean
#'   \eqn{\mu}), `"dispersion"` (fitted \eqn{\phi}), `"link"` (a list with the
#'   linear predictors `mean` and `dispersion`) or `"both"` (a `data.frame`
#'   with columns `mu` and `phi`).
#' @param ... Additional arguments, currently ignored.
#'
#' @return A numeric vector, a list or a `data.frame`, depending on `type`.
#'
#' @seealso [fastsimplexreg()]
#'
#' @examples
#' set.seed(2)
#' n <- 300
#' dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
#' mu <- simplex_linkinv(0.1 + 0.6 * dat$x1, link = "logit")
#' dat$y <- rsimplex(n, mu, exp(-0.5 + 0.3 * dat$z1))
#' fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
#' head(predict(fit, type = "response"))
#' head(predict(fit, newdata = dat[1:5, ], type = "both"))
#'
#' @export
predict.simplex_fast <- function(
    object,
    newdata = NULL,
    type = c("response", "mean", "dispersion", "link", "both"),
    ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    mu <- .simplex_pad(object, object$fitted.values)
    phi <- .simplex_pad(object, object$dispersion.values)
    eta_mu <- .simplex_pad(object, object$linear.predictors$mean)
    eta_phi <- .simplex_pad(object, object$linear.predictors$dispersion)
  } else {
    newdata <- .simplex_check_data(newdata)
    nms <- rownames(newdata)
    has_disp <- isTRUE(object$design$has_dispersion_formula)
    need_mean <- type %in% c("response", "mean", "link", "both")
    need_disp <- type %in% c("dispersion", "link", "both")

    p_full <- length(object$coefficients$mean)
    q_full <- length(object$coefficients$dispersion)
    al <- object[["aliased"]]
    keep_x <- if (is.null(al)) rep(TRUE, p_full) else !al[seq_len(p_full)]
    keep_z <- if (is.null(al)) rep(TRUE, q_full) else !al[p_full + seq_len(q_full)]
    beta_est <- unname(object$coefficients$mean[keep_x])
    gamma_est <- unname(object$coefficients$dispersion[keep_z])
    nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
    link_id <- unname(.simplex_links[[object$link$mean]])
    disp_name <- if (is.null(object$link$dispersion)) "log" else object$link$dispersion
    disp_id <- .normalize_disp_link(disp_name)$id

    if (!need_mean && !has_disp) {
      return(stats::setNames(
        rep(.simplex_disp_inv(gamma_est[1L], disp_name), nrow(newdata)),
        nms
      ))
    }

    parts <- character(0)
    if (need_mean) parts <- c(parts, "mean")
    if (need_disp && has_disp) parts <- c(parts, "dispersion")
    d <- object$design
    terms_list <- stats::setNames(
      lapply(parts, function(nm) d[[paste0("terms_", nm)]]),
      parts
    )
    contrasts_list <- lapply(parts, function(nm) d[[paste0("contrasts_", nm)]])
    xlev_list <- lapply(parts, function(nm) d[[paste0("xlevels_", nm)]])

    des <- .simplex_predict_design(newdata, terms_list, contrasts_list, xlev_list)

    if (des$n == 0L || !any(des$keep)) {
      na_vec <- stats::setNames(rep(NA_real_, des$n), nms)
      mu <- phi <- eta_mu <- eta_phi <- na_vec
    } else if (need_mean && need_disp) {
      X <- des$matrices$mean[, keep_x, drop = FALSE]
      Z <- if (has_disp) {
        des$matrices$dispersion[, keep_z, drop = FALSE]
      } else {
        matrix(1.0, nrow = nrow(X), ncol = 1L)
      }
      off_mu <- .simplex_check_offset(
        .simplex_offset(object$design$terms_mean, des$frames$mean),
        nrow(X), "mean"
      )
      off_phi <- if (has_disp) {
        .simplex_check_offset(
          .simplex_offset(object$design$terms_dispersion, des$frames$dispersion),
          nrow(Z), "dispersion"
        )
      } else NULL

      pred <- simplex_predict_cpp(
        c(beta_est, gamma_est),
        X, Z,
        mean_link = link_id,
        off_mu_ = off_mu,
        off_phi_ = off_phi,
        n_threads = nt,
        disp_link = disp_id
      )
      mu <- stats::setNames(.simplex_expand(as.numeric(pred$mu), des$keep), nms)
      phi <- stats::setNames(.simplex_expand(as.numeric(pred$phi), des$keep), nms)
      eta_mu <- stats::setNames(.simplex_expand(as.numeric(pred$eta_mu), des$keep), nms)
      eta_phi <- stats::setNames(.simplex_expand(as.numeric(pred$eta_phi), des$keep), nms)
    } else if (need_mean) {
      X <- des$matrices$mean[, keep_x, drop = FALSE]
      off_mu <- .simplex_check_offset(
        .simplex_offset(object$design$terms_mean, des$frames$mean),
        nrow(X), "mean"
      )
      eta_mu_k <- as.numeric(X %*% beta_est)
      if (!is.null(off_mu)) eta_mu_k <- eta_mu_k + off_mu
      mu_k <- simplex_linkinv_cpp(eta_mu_k, mean_link = link_id, n_threads = nt)
      mu <- stats::setNames(.simplex_expand(as.numeric(mu_k), des$keep), nms)
    } else {
      Z <- des$matrices$dispersion[, keep_z, drop = FALSE]
      off_phi <- .simplex_check_offset(
        .simplex_offset(object$design$terms_dispersion, des$frames$dispersion),
        nrow(Z), "dispersion"
      )
      eta_phi_k <- as.numeric(Z %*% gamma_est)
      if (!is.null(off_phi)) eta_phi_k <- eta_phi_k + off_phi
      phi <- stats::setNames(
        .simplex_expand(.simplex_disp_inv(eta_phi_k, disp_name), des$keep),
        nms
      )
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


#' @title Print a Simplex Regression Fit
#'
#' @description
#' Compactly prints a fitted `"simplex_fast"` object: the formula, links,
#' number of observations, fit statistics and the mean and dispersion
#' coefficients. For REML fits, the printed log-likelihood, AIC and BIC are
#' evaluated at the REML estimates, and the maximized restricted
#' log-likelihood is printed as the REML log-likelihood.
#'
#' @param x An object of class `"simplex_fast"`.
#' @param digits Integer; the number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The object `x`, invisibly.
#'
#' @seealso [fastsimplexreg()], [summary.simplex_fast()]
#'
#' @examples
#' set.seed(3)
#' dat <- data.frame(x1 = rnorm(200))
#' dat$y <- rsimplex(200, simplex_linkinv(0.3 + 0.5 * dat$x1, "logit"), 1)
#' fit <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
#' print(fit)
#'
#' @export
print.simplex_fast <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nFast simplex regression with variable dispersion\n")
  cat("Formula: ")
  print(stats::formula(x$formula), showEnv = FALSE)
  cat("Mean link:", x$link$mean, "| Dispersion link:", x$link$dispersion, "\n")
  if (identical(x$estimation_type, "REML")) {
    cat("Estimation: REML\n")
  }
  cat("Observations:", x$nobs, "\n")
  cat("Log-likelihood:", formatC(x$logLik, digits = digits, format = "fg"), "\n")
  if (identical(x$estimation_type, "REML") && !is.null(x$reml_logLik)) {
    cat("REML log-likelihood:", formatC(x$reml_logLik, digits = digits, format = "fg"), "\n")
  }
  cat("AIC:", formatC(x$AIC, digits = digits, format = "fg"), "\n")
  cat("BIC:", formatC(x$BIC, digits = digits, format = "fg"), "\n")
  if (identical(x$estimation_type, "REML")) {
    cat("(AIC and BIC use the log-likelihood at the REML estimates.)\n")
  }
  cat("Convergence:", x$convergence, "-", x$message, "\n\n")

  cat("Mean coefficients [", x$link$mean, " link]:\n", sep = "")
  print(round(x$coefficients$mean, digits))
  cat("\nDispersion coefficients [", x$link$dispersion, " link]:\n", sep = "")
  print(round(x$coefficients$dispersion, digits))
  invisible(x)
}


#' @title Summarize a Simplex Regression Fit
#'
#' @description
#' Produces a summary of a fitted `"simplex_fast"` object, including coefficient
#' tables with standard errors, Wald z-statistics and p-values for both the mean
#' and dispersion submodels.
#'
#' @param object An object of class `"simplex_fast"`.
#' @param x An object of class `"summary.simplex_fast"`.
#' @param digits Integer; the number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return An object of class `"summary.simplex_fast"`, a list whose main
#'   component `coefficients` is itself a list with the `mean` and `dispersion`
#'   coefficient tables (each with columns `Estimate`, `Std. Error`, `z value`
#'   and `Pr(>|z|)`), together with the quantile residuals, the links, fit
#'   statistics (log-likelihood, AIC, BIC, deviance and `pseudo.r.squared`, the
#'   squared correlation between \eqn{g(y)} and \eqn{\hat\eta_\mu} following
#'   Ferrari and Cribari-Neto, 2004) and optimizer diagnostics. For REML fits,
#'   the log-likelihood, AIC and BIC are evaluated at the REML estimates and
#'   the maximized restricted log-likelihood is reported as `reml_logLik`. The
#'   `print` method returns its argument invisibly.
#'
#' @seealso [fastsimplexreg()], [print.simplex_fast()]
#'
#' @examples
#' set.seed(4)
#' dat <- data.frame(x1 = rnorm(300), z1 = rnorm(300))
#' mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
#' dat$y <- rsimplex(300, mu, exp(-0.4 + 0.3 * dat$z1))
#' fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
#' summary(fit)
#'
#' @export
summary.simplex_fast <- function(object, ...) {
  p <- length(object$coefficients$mean)
  q <- length(object$coefficients$dispersion)
  est <- object$par
  se <- object$standard_errors
  z <- est / se
  pval <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)

  full <- cbind(
    Estimate = est,
    `Std. Error` = se,
    `z value` = z,
    `Pr(>|z|)` = pval
  )

  mean_tab <- full[seq_len(p), , drop = FALSE]
  disp_tab <- full[p + seq_len(q), , drop = FALSE]
  rownames(mean_tab) <- names(object$coefficients$mean)
  rownames(disp_tab) <- names(object$coefficients$dispersion)

  structure(
    list(
      call = object$call,
      formula = object$formula,
      link = object$link,
      estimation_type = if (is.null(object$estimation_type)) "ML" else object$estimation_type,
      reml_logLik = object$reml_logLik,
      coefficients = list(mean = mean_tab, dispersion = disp_tab),
      quantile.residuals = .simplex_resid_raw(object, "quantile"),
      pseudo.r.squared = object$pseudo.r.squared,
      logLik = object$logLik,
      AIC = object$AIC,
      BIC = object$BIC,
      deviance = stats::deviance(object),
      nobs = object$nobs,
      vcov_rank = object$vcov_rank,
      vcov_pseudo = object$vcov_pseudo,
      vcov_condition = object$vcov_condition,
      n_saturated = object$n_saturated,
      aliased = object$aliased,
      npar = .simplex_n_est(object),
      inference = !isFALSE(object$inference),
      no_inference = is.null(object$vcov),
      convergence = object$convergence,
      message = object$message,
      iterations = object$iterations,
      function_evaluations = object$function_evaluations,
      gradient_evaluations = object$gradient_evaluations
    ),
    class = "summary.simplex_fast"
  )
}


#' @rdname summary.simplex_fast
#' @export
print.summary.simplex_fast <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n")
  print(x$call)

  if (!is.null(x$convergence) && x$convergence != 0L) {
    cat("\n*** MODEL DID NOT CONVERGE (code ", x$convergence, ": ", x$message,
        ") -- results below are UNRELIABLE. ***\n", sep = "")
  }

  cat("\nQuantile residuals:\n")
  res_q <- stats::quantile(x$quantile.residuals, c(0, 0.25, 0.5, 0.75, 1),
                           names = FALSE, na.rm = TRUE)
  names(res_q) <- c("Min", "1Q", "Median", "3Q", "Max")
  print(round(res_q, digits + 1L))

  cat("\nCoefficients (mean model with ", x$link$mean, " link):\n", sep = "")
  printCoefmat(x$coefficients$mean, digits = digits, signif.legend = FALSE)

  cat("\nCoefficients (dispersion model with ", x$link$dispersion, " link):\n", sep = "")
  printCoefmat(x$coefficients$dispersion, digits = digits)

  cat("\nLog-likelihood:", formatC(x$logLik, digits = digits, format = "fg"))
  cat(" | AIC:", formatC(x$AIC, digits = digits, format = "fg"))
  cat(" | BIC:", formatC(x$BIC, digits = digits, format = "fg"), "\n")
  if (identical(x$estimation_type, "REML") && !is.null(x$reml_logLik)) {
    cat("Estimation: REML | REML log-likelihood:",
        formatC(x$reml_logLik, digits = digits, format = "fg"), "\n")
    cat("(AIC and BIC use the log-likelihood at the REML estimates.)\n")
  }
  cat("Deviance:", formatC(x$deviance, digits = digits, format = "fg"))
  cat(" | Pseudo R-squared:", formatC(x$pseudo.r.squared, digits = digits, format = "fg"))
  cat(" | Observations:", x$nobs, "| Iterations:", x$iterations, "\n")
  .simplex_print_diagnostics(x)
  cat("Convergence:", x$convergence, "-", x$message, "\n")
  invisible(x)
}


#' Simulate Responses from a Simplex Regression Fit
#'
#' Simulates new response vectors from a fitted `"simplex_fast"` model by drawing
#' from the simplex distribution at the fitted means \eqn{\hat\mu_i} and
#' dispersions \eqn{\hat\phi_i}, using [rsimplex()].
#'
#' @param object An object of class `"simplex_fast"`.
#' @param nsim Number of response vectors to simulate.
#' @param seed Optional seed for the random number generator. Handled following
#'   the convention of [stats::simulate()]: when supplied, the current RNG state
#'   is restored on exit and the seed is recorded in the `"seed"` attribute of
#'   the result.
#' @param ... Additional arguments, currently ignored.
#'
#' @return A `data.frame` with `nsim` columns (`sim_1`, `sim_2`, ...) and one row
#'   per fitted value; rows dropped by `na.action = na.exclude` are `NA`.
#'
#' @seealso [rsimplex()], [fastsimplexreg()]
#'
#' @examples
#' set.seed(5)
#' dat <- data.frame(x1 = rnorm(200))
#' dat$y <- rsimplex(200, simplex_linkinv(0.3 + 0.5 * dat$x1, "logit"), 1)
#' fit <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
#' sims <- simulate(fit, nsim = 3, seed = 42)
#' str(sims)
#'
#' @export
simulate.simplex_fast <- function(object, nsim = 1, seed = NULL, ...) {
  .simplex_pad_sim(object, .simplex_simulate(object, nsim, seed))
}


# Internal: NA rows of na.exclude() in simulated data, as simulate.lm() does.
.simplex_pad_sim <- function(object, val) {
  n <- length(object$fitted.values)
  if (nrow(val) != n) return(val)
  idx <- .simplex_pad(object, stats::setNames(seq_len(n), rownames(val)))
  if (length(idx) == n) return(val)
  out <- val[unname(idx), , drop = FALSE]
  rownames(out) <- names(idx)
  attr(out, "seed") <- attr(val, "seed")
  out
}


# Internal: RNG bookkeeping and drawing shared by the simulate() methods of both
# fit classes.
.simplex_simulate <- function(object, nsim, seed) {
  nsim <- as.integer(nsim)
  if (length(nsim) != 1L || is.na(nsim) || nsim < 1L) {
    stop("'nsim' must be a single positive integer.", call. = FALSE)
  }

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

  n <- length(object$fitted.values)
  mu <- unname(object$fitted.values)
  phi <- unname(object$dispersion.values)

  cols <- lapply(seq_len(nsim), function(...) rsimplex(n, mu = mu, phi = phi))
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
  val
}
