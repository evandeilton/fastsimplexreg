# zois-methods.R
# S3 extractor, prediction, residual, simulation, inference, printing, and
# tidying methods for objects of class "simplex_zois" produced by
# fastsimplexzois().


# Internal: extract the response vector from a "simplex_zois" object.
.simplex_zois_response <- function(object) {
  if (!is.null(object$y)) return(.as_double_fast(object$y))
  if (!is.null(object$model) && !is.null(object$formula)) {
    return(as.numeric(Formula::model.part(object$formula, data = object$model,
                                          lhs = 1L, drop = TRUE)))
  }
  y <- as.numeric(object$fitted.values) + as.numeric(object$residuals)
  y[abs(y) < 1e-14] <- 0
  y[abs(y - 1) < 1e-14] <- 1
  y
}


# Internal: per-component non-aliased logical masks for "simplex_zois".
.simplex_zois_keep <- function(object) {
  p <- length(object$coefficients$mean)
  q <- length(object$coefficients$dispersion)
  p0 <- if (isTRUE(object$has_zero)) length(object$coefficients$zero) else 0L
  p1 <- if (isTRUE(object$has_one)) length(object$coefficients$one) else 0L
  tot <- p + q + p0 + p1
  al <- object[["aliased"]]
  if (is.null(al)) al <- rep(FALSE, tot)

  off <- 0L
  keep_x <- !al[off + seq_len(p)]; off <- off + p
  keep_z <- !al[off + seq_len(q)]; off <- off + q
  keep_0 <- if (p0 > 0L) !al[off + seq_len(p0)] else logical(0); off <- off + p0
  keep_1 <- if (p1 > 0L) !al[off + seq_len(p1)] else logical(0)

  list(x = keep_x, z = keep_z, zero = keep_0, one = keep_1)
}


#' @title Extractor Methods for Zero/One-Inflated Simplex Fits
#'
#' @description
#' Standard extractor, inference, and model-description methods for objects of
#' class `"simplex_zois"` produced by [fastsimplexzois()].
#'
#' \describe{
#'   \item{`coef`}{Returns estimated coefficients for `model = "all"` (default),
#'     `"mean"`, `"dispersion"`, `"zero"`, or `"one"`. Returns `NULL` for an
#'     absent boundary component.}
#'   \item{`vcov`}{Returns the block-diagonal variance-covariance matrix of the
#'     estimable parameters for `"all"` (default), `"mean"`, `"dispersion"`,
#'     `"zero"`, or `"one"`.}
#'   \item{`confint`}{Returns Wald confidence intervals over the full parameter
#'     vector.}
#'   \item{`logLik`}{Returns the joint log-likelihood (interior plus boundary)
#'     at the estimates as a `"logLik"` object with `df` and `nobs` attributes.
#'     For `type = "REML"` it is evaluated at the REML estimates of the
#'     interior submodel and is not the maximized log-likelihood.}
#'   \item{`nobs`}{Returns the number of observations with positive prior
#'     weight.}
#'   \item{`AIC`, `BIC`, `extractAIC`}{Information criteria computed from
#'     `logLik`; `extractAIC` returns `c(edf, AIC)`. For REML fits they use the
#'     log-likelihood at the REML estimates, which is not maximized, and a
#'     warning asks to compare models with `type = "ML"` fits.}
#'   \item{`anova`}{Compares two or more nested `"simplex_zois"` fits via
#'     likelihood-ratio tests. All fits must use `type = "ML"`.}
#'   \item{`fitted`}{Returns overall expected values (`type = "response"`,
#'     default), conditional interior means (`"mean"`), conditional dispersions
#'     (`"dispersion"`), zero-inflation probabilities (`"zero"`), or
#'     one-inflation probabilities (`"one"`), padded for `na.exclude()`.}
#'   \item{`formula`, `terms`, `model.frame`, `weights`, `update`}{Standard
#'     model-description, prior-weights, and refitting methods.}
#' }
#'
#' @param object,x,formula,fit A fitted `"simplex_zois"` object (the argument
#'   name matches the corresponding generic).
#' @param model For `coef`, `vcov`, and `terms`, one of `"all"` (not for
#'   `terms`), `"mean"`, `"dispersion"`, `"zero"`, or `"one"`.
#' @param type For `fitted`, one of `"response"` (default), `"mean"`,
#'   `"dispersion"`, `"zero"`, or `"one"`.
#' @param parm For `confint`, numeric indices (including negative indices) or
#'   parameter names. Defaults to all parameters.
#' @param level For `confint`, the confidence level (default `0.95`).
#' @param test For `anova`, `"Chisq"` (default) or `"none"`.
#' @param scale For `extractAIC`, unused scale parameter retained for generic
#'   compatibility.
#' @param k For `AIC` and `extractAIC`, numeric penalty per parameter (default
#'   `2`).
#' @param formula. For `update`, a formula change following
#'   [stats::update.formula()].
#' @param evaluate For `update`, logical; if `TRUE` (default) evaluates the
#'   updated call, otherwise returns the call unevaluated.
#' @param ... Additional arguments passed to methods (for `anova`, additional
#'   fitted `"simplex_zois"` models to compare).
#'
#' @return `coef`, `fitted`, and `weights` return numeric vectors (or `NULL`
#'   when a boundary component or weights are absent); `vcov` and `confint`
#'   return matrices (or `NULL` for an absent boundary component); `logLik`
#'   returns a `"logLik"` object; `nobs` returns an integer; `AIC` and `BIC`
#'   return a single number (or a data frame for several fits); `extractAIC`
#'   returns a length-2 numeric vector; `anova` returns an `"anova"` data
#'   frame; `formula`, `terms`, and `model.frame` return the corresponding
#'   model objects; `update` returns a refitted `"simplex_zois"` object or
#'   unevaluated call.
#'
#' @seealso [fastsimplexzois()], [predict.simplex_zois()],
#'   [residuals.simplex_zois()], [simulate.simplex_zois()],
#'   [summary.simplex_zois()]
#'
#' @examples
#' set.seed(10)
#' n <- 250
#' dat <- data.frame(x1 = rnorm(n))
#' mu <- simplex_linkinv(0.2 + 0.5 * dat$x1, "logit")
#' pi0 <- plogis(-1.6 - 0.4 * dat$x1)
#' u <- runif(n)
#' dat$y <- ifelse(u < pi0, 0, rsimplex(n, mu, 1.5))
#' fit0 <- fastsimplexzois(y ~ 1 | 1 | 1, data = dat, n_threads = 1L)
#' fit1 <- fastsimplexzois(y ~ x1 | 1 | x1, data = dat, n_threads = 1L)
#' coef(fit1)
#' logLik(fit1)
#' anova(fit0, fit1)
#'
#' @name simplex_zois-methods
#' @rdname simplex_zois-methods
#' @export
coef.simplex_zois <- function(
    object,
    model = c("all", "mean", "dispersion", "zero", "one"),
    ...) {
  model <- match.arg(model)
  switch(
    model,
    all = object$par,
    mean = object$coefficients$mean,
    dispersion = object$coefficients$dispersion,
    zero = object$coefficients$zero,
    one = object$coefficients$one
  )
}


#' @rdname simplex_zois-methods
#' @export
vcov.simplex_zois <- function(
    object,
    model = c("all", "mean", "dispersion", "zero", "one"),
    ...) {
  if (is.null(object$vcov)) {
    .simplex_vcov_error(object)
  }
  model <- match.arg(model)
  if (model == "all") return(object$vcov)

  keep <- .simplex_zois_keep(object)
  p_est <- sum(keep$x)
  q_est <- sum(keep$z)
  p0_est <- sum(keep$zero)
  p1_est <- sum(keep$one)

  if (model == "mean") {
    return(object$vcov[seq_len(p_est), seq_len(p_est), drop = FALSE])
  }
  if (model == "dispersion") {
    idx <- p_est + seq_len(q_est)
    vc <- object$vcov[idx, idx, drop = FALSE]
    dn <- names(object$coefficients$dispersion)[keep$z]
    dimnames(vc) <- list(dn, dn)
    return(vc)
  }
  if (model == "zero") {
    if (!isTRUE(object$has_zero)) return(NULL)
    idx <- p_est + q_est + seq_len(p0_est)
    vc <- object$vcov[idx, idx, drop = FALSE]
    dn <- names(object$coefficients$zero)[keep$zero]
    dimnames(vc) <- list(dn, dn)
    return(vc)
  }
  if (!isTRUE(object$has_one)) return(NULL)
  idx <- p_est + q_est + p0_est + seq_len(p1_est)
  vc <- object$vcov[idx, idx, drop = FALSE]
  dn <- names(object$coefficients$one)[keep$one]
  dimnames(vc) <- list(dn, dn)
  vc
}


#' @rdname simplex_zois-methods
#' @export
confint.simplex_zois <- function(object, parm, level = 0.95, ...) {
  if (is.null(object$vcov)) {
    .simplex_vcov_error(object)
  }
  .simplex_confint(object$par, object$standard_errors, parm, level,
                   missing(parm))
}


#' @rdname simplex_zois-methods
#' @export
logLik.simplex_zois <- function(object, ...) {
  out <- object$logLik
  attr(out, "df") <- object$df
  attr(out, "nobs") <- object$nobs
  class(out) <- "logLik"
  out
}


#' @rdname simplex_zois-methods
#' @export
nobs.simplex_zois <- function(object, ...) object$nobs


#' @rdname simplex_zois-methods
#' @export
AIC.simplex_zois <- function(object, ..., k = 2) {
  .simplex_reml_ic_warning(object, "AIC", ...)
  NextMethod()
}


#' @rdname simplex_zois-methods
#' @export
BIC.simplex_zois <- function(object, ...) {
  .simplex_reml_ic_warning(object, "BIC", ...)
  NextMethod()
}


#' @rdname simplex_zois-methods
#' @export
extractAIC.simplex_zois <- function(fit, scale = 0, k = 2, ...) {
  .simplex_reml_ic_warning(fit, "extractAIC()")
  edf <- as.numeric(fit$df)
  c(edf, -2 * fit$logLik + k * edf)
}


#' @rdname simplex_zois-methods
#' @export
anova.simplex_zois <- function(object, ..., test = c("Chisq", "none")) {
  test <- match.arg(test)
  objects <- list(object, ...)
  if (length(objects) < 2L) {
    stop("anova() requires at least two fitted models to compare.",
         call. = FALSE)
  }
  ok_cls <- vapply(objects, inherits, logical(1), what = "simplex_zois")
  if (!all(ok_cls)) {
    stop("All models must inherit from class 'simplex_zois'.", call. = FALSE)
  }
  # The log-likelihood of a REML fit is evaluated at REML estimates, not maximized.
  if (any(vapply(objects, function(o) identical(o$type, "REML"), logical(1)))) {
    stop("Likelihood-ratio tests need maximum likelihood fits. Refit all ",
         "models with type = \"ML\".", call. = FALSE)
  }
  nobs_vec <- vapply(objects, function(o) as.integer(stats::nobs(o)), integer(1))
  if (length(unique(nobs_vec)) > 1L) {
    stop("Models were not all fitted to the same number of observations.",
         call. = FALSE)
  }

  ll_objs <- lapply(objects, stats::logLik)
  df <- vapply(ll_objs, function(l) as.integer(attr(l, "df")), integer(1))
  ll <- vapply(ll_objs, as.numeric, numeric(1))

  ord <- order(df)
  objects <- objects[ord]
  df <- df[ord]
  ll <- ll[ord]

  k <- length(objects)
  df_diff <- c(NA_integer_, diff(df))
  dev_diff <- c(NA_real_, 2 * diff(ll))

  tab <- data.frame(
    Df = df,
    LogLik = ll,
    Deviance = dev_diff,
    check.names = FALSE
  )

  if (test == "Chisq") {
    pval <- rep(NA_real_, k)
    for (i in seq.int(2L, k)) {
      if (df_diff[i] > 0L && is.finite(dev_diff[i])) {
        pval[i] <- stats::pchisq(max(0, dev_diff[i]), df = df_diff[i],
                                 lower.tail = FALSE)
      }
    }
    tab[["Pr(>Chi)"]] <- pval
  }

  rownames(tab) <- paste("Model", seq_len(k))
  model_desc <- vapply(seq_len(k), function(i) {
    fml_str <- paste(deparse(stats::formula(objects[[i]]), width.cutoff = 500L),
                     collapse = " ")
    paste0("Model ", i, ": ", fml_str)
  }, character(1))
  heading <- c("Likelihood Ratio Test Table\n", paste(model_desc, collapse = "\n"))

  structure(tab, heading = heading, class = c("anova", "data.frame"))
}


#' @rdname simplex_zois-methods
#' @export
fitted.simplex_zois <- function(
    object,
    type = c("response", "mean", "dispersion", "zero", "one"),
    ...) {
  type <- match.arg(type)
  raw <- switch(
    type,
    response = object$fitted.values,
    mean = object$mu,
    dispersion = object$dispersion.values,
    zero = object$pi0,
    one = object$pi1
  )
  .simplex_pad(object, raw)
}


#' @rdname simplex_zois-methods
#' @export
formula.simplex_zois <- function(x, ...) {
  stats::formula(x$formula)
}


#' @rdname simplex_zois-methods
#' @export
terms.simplex_zois <- function(
    x,
    model = c("mean", "dispersion", "zero", "one"),
    ...) {
  model <- match.arg(model)
  x$terms[[model]]
}


#' @rdname simplex_zois-methods
#' @export
model.frame.simplex_zois <- function(formula, ...) {
  if (is.null(formula$model)) {
    stop("Model frame not stored. Refit with model = TRUE.", call. = FALSE)
  }
  formula$model
}


#' @rdname simplex_zois-methods
#' @export
update.simplex_zois <- function(object, formula., ..., evaluate = TRUE) {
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


#' @rdname simplex_zois-methods
#' @importFrom stats weights
#' @export
weights.simplex_zois <- function(object, ...) {
  if (is.null(object$prior.weights)) return(NULL)
  .simplex_pad(object, object$prior.weights)
}


#' @title Predictions from a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Computes predictions from a fitted `"simplex_zois"` model on either the
#' fitting data or `newdata`. Reuses stored `terms` (including `predvars`),
#' `xlevels`, and `contrasts`, evaluating only the submodel(s) required for
#' `type`.
#'
#' @param object An object of class `"simplex_zois"`.
#' @param newdata Optional `data.frame` of new observations. When `NULL`,
#'   in-sample predictions are returned (respecting `na.exclude()`).
#' @param type Type of prediction: `"response"` (overall expected value
#'   \eqn{\hat\pi_1 + (1 - \hat\pi_0 - \hat\pi_1)\hat\mu}, default), `"mean"`
#'   (conditional interior mean \eqn{\hat\mu}), `"dispersion"` (conditional
#'   dispersion \eqn{\hat\phi}), `"zero"` (\eqn{\hat\pi_0 = P(Y = 0)}), `"one"`
#'   (\eqn{\hat\pi_1 = P(Y = 1)}), or `"all"` (a `data.frame` with columns
#'   `response`, `mu`, `phi`, `pi0`, and `pi1`).
#' @param se.fit Logical; if `TRUE`, also returns delta-method standard errors.
#'   Available for every `type` except `"all"`, and needs a fit with
#'   `inference = TRUE` (and, for `newdata = NULL`, `model = TRUE` or
#'   `x = TRUE`).
#' @param ... Additional arguments, currently ignored.
#'
#' @details
#' The standard errors are \eqn{\sqrt{\nabla^\top V \nabla}}, with \eqn{V}
#' the block-diagonal covariance matrix of the estimates and \eqn{\nabla} the
#' gradient of the prediction. For the expected value
#' \eqn{E = \pi_1 + \pi_{int}\mu}, \eqn{\pi_{int} = 1 - \pi_0 - \pi_1},
#' \deqn{\frac{\partial E}{\partial\beta} = \pi_{int}\,\mu'(\eta_\mu)\,x,
#'   \quad \frac{\partial E}{\partial\gamma} = 0,
#'   \quad \frac{\partial E}{\partial\alpha_0} = -\pi_0 E\, w_0,
#'   \quad \frac{\partial E}{\partial\alpha_1} = \pi_1(1 - E)\, w_1,}
#' where \eqn{x}, \eqn{w_0} and \eqn{w_1} are the covariate vectors of the mean,
#' zero and one submodels.
#'
#' @return With `se.fit = FALSE`, a numeric vector or a `data.frame` (when
#'   `type = "all"`). With `se.fit = TRUE`, a list with components `fit` and
#'   `se.fit`.
#'
#' @seealso [fastsimplexzois()], [fitted.simplex_zois()]
#'
#' @examples
#' set.seed(42)
#' n <- 120
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' head(predict(fit, type = "all"))
#' predict(fit, newdata = data.frame(x1 = c(-1, 0, 1)), type = "response",
#'         se.fit = TRUE)
#'
#' @export
predict.simplex_zois <- function(
    object,
    newdata = NULL,
    type = c("response", "mean", "dispersion", "zero", "one", "all"),
    se.fit = FALSE,
    ...) {
  type <- match.arg(type)
  if (isTRUE(se.fit)) {
    if (type == "all") {
      stop("'se.fit' is not available for type = \"all\".", call. = FALSE)
    }
    fit <- stats::predict(object, newdata = newdata, type = type)
    return(list(fit = fit, se.fit = .simplex_zois_predict_se(object, newdata, type)))
  }

  if (is.null(newdata)) {
    resp <- .simplex_pad(object, object$fitted.values)
    mu <- .simplex_pad(object, object$mu)
    phi <- .simplex_pad(object, object$dispersion.values)
    pi0 <- .simplex_pad(object, object$pi0)
    pi1 <- .simplex_pad(object, object$pi1)
  } else {
    newdata <- .simplex_check_data(newdata)
    n_new <- nrow(newdata)
    nms <- rownames(newdata)

    has_zero <- isTRUE(object$has_zero)
    has_one <- isTRUE(object$has_one)
    d <- object$design
    has_disp_f <- isTRUE(d$has_dispersion_formula)
    has_zero_f <- has_zero && isTRUE(d$has_zero_formula)
    has_one_f <- has_one && isTRUE(d$has_one_formula)

    keep <- .simplex_zois_keep(object)
    beta_est <- unname(object$coefficients$mean[keep$x])
    gamma_est <- unname(object$coefficients$dispersion[keep$z])
    alpha0_est <- if (has_zero) unname(object$coefficients$zero[keep$zero]) else numeric(0)
    alpha1_est <- if (has_one) unname(object$coefficients$one[keep$one]) else numeric(0)

    nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
    link_id <- .normalize_simplex_link(object$link$mean)$id
    disp_spec <- .normalize_disp_link(object$link$dispersion)

    need_mean <- type %in% c("response", "mean", "all")
    need_disp <- type %in% c("dispersion", "all")
    need_bnd <- type %in% c("response", "zero", "one", "all")
    need_zero <- need_bnd && has_zero
    need_one <- need_bnd && has_one

    if (n_new == 0L) {
      empty_num <- stats::setNames(numeric(0), character(0))
      resp <- mu <- phi <- pi0 <- pi1 <- empty_num
    } else if (type == "zero" && !has_zero) {
      return(stats::setNames(rep(0.0, n_new), nms))
    } else if (type == "one" && !has_one) {
      return(stats::setNames(rep(0.0, n_new), nms))
    } else if (type == "dispersion" && !has_disp_f) {
      phi_c <- as.numeric(.simplex_disp_inv(gamma_est[1L], disp_spec$name))
      return(stats::setNames(rep(phi_c, n_new), nms))
    } else {
      parts <- character(0)
      if (need_mean) parts <- c(parts, "mean")
      if (need_disp && has_disp_f) parts <- c(parts, "dispersion")
      if (need_zero && has_zero_f) parts <- c(parts, "zero")
      if (need_one && has_one_f) parts <- c(parts, "one")

      if (length(parts) > 0L) {
        terms_list <- stats::setNames(
          lapply(parts, function(nm) d[[paste0("terms_", nm)]]),
          parts
        )
        contrasts_list <- lapply(parts, function(nm) d[[paste0("contrasts_", nm)]])
        xlev_list <- lapply(parts, function(nm) d[[paste0("xlevels_", nm)]])
        des <- .simplex_predict_design(newdata, terms_list, contrasts_list, xlev_list)
        keep_rows <- des$keep
      } else {
        des <- list(matrices = list(), frames = list(),
                    keep = rep(TRUE, n_new), n = n_new)
        keep_rows <- des$keep
      }

      if (!any(keep_rows)) {
        na_vec <- stats::setNames(rep(NA_real_, n_new), nms)
        resp <- mu <- phi <- pi0 <- pi1 <- na_vec
      } else {
        n_k <- sum(keep_rows)

        if (need_mean) {
          X_k <- des$matrices$mean[, keep$x, drop = FALSE]
          off_mu <- .simplex_check_offset(
            .simplex_offset(d$terms_mean, des$frames$mean),
            n_k, "mean"
          )
          eta_mu_k <- as.numeric(X_k %*% beta_est)
          if (!is.null(off_mu)) eta_mu_k <- eta_mu_k + off_mu
          mu_k <- as.numeric(simplex_linkinv_cpp(eta_mu_k, mean_link = link_id,
                                                 n_threads = nt))
          mu <- stats::setNames(.simplex_expand(mu_k, keep_rows), nms)
        }

        if (need_disp) {
          if (has_disp_f) {
            Z_k <- des$matrices$dispersion[, keep$z, drop = FALSE]
            off_phi <- .simplex_check_offset(
              .simplex_offset(d$terms_dispersion, des$frames$dispersion),
              n_k, "dispersion"
            )
            eta_phi_k <- as.numeric(Z_k %*% gamma_est)
            if (!is.null(off_phi)) eta_phi_k <- eta_phi_k + off_phi
          } else {
            eta_phi_k <- rep(gamma_est[1L], n_k)
          }
          phi_k <- as.numeric(.simplex_disp_inv(eta_phi_k, disp_spec$name))
          phi <- stats::setNames(.simplex_expand(phi_k, keep_rows), nms)
        }

        if (need_bnd) {
          if (has_zero) {
            if (has_zero_f) {
              X0_k <- des$matrices$zero[, keep$zero, drop = FALSE]
              off0 <- .simplex_check_offset(
                .simplex_offset(d$terms_zero, des$frames$zero),
                n_k, "zero-inflation"
              )
              eta0_k <- as.numeric(X0_k %*% alpha0_est)
              if (!is.null(off0)) eta0_k <- eta0_k + off0
            } else {
              eta0_k <- rep(alpha0_est[1L], n_k)
            }
          }
          if (has_one) {
            if (has_one_f) {
              X1_k <- des$matrices$one[, keep$one, drop = FALSE]
              off1 <- .simplex_check_offset(
                .simplex_offset(d$terms_one, des$frames$one),
                n_k, "one-inflation"
              )
              eta1_k <- as.numeric(X1_k %*% alpha1_est)
              if (!is.null(off1)) eta1_k <- eta1_k + off1
            } else {
              eta1_k <- rep(alpha1_est[1L], n_k)
            }
          }

          if (has_zero && !has_one) {
            pi0_k <- stats::plogis(eta0_k)
            pi1_k <- rep(0.0, n_k)
          } else if (!has_zero && has_one) {
            pi0_k <- rep(0.0, n_k)
            pi1_k <- stats::plogis(eta1_k)
          } else if (has_zero && has_one) {
            m_max <- pmax(0, eta0_k, eta1_k)
            ex_int <- exp(-m_max)
            ex0 <- exp(eta0_k - m_max)
            ex1 <- exp(eta1_k - m_max)
            denom <- ex_int + ex0 + ex1
            pi0_k <- ex0 / denom
            pi1_k <- ex1 / denom
          } else {
            pi0_k <- rep(0.0, n_k)
            pi1_k <- rep(0.0, n_k)
          }

          pi0 <- stats::setNames(.simplex_expand(pi0_k, keep_rows), nms)
          pi1 <- stats::setNames(.simplex_expand(pi1_k, keep_rows), nms)
        }

        if (type %in% c("response", "all")) {
          resp_k <- pi1_k + (1 - pi0_k - pi1_k) * mu_k
          resp <- stats::setNames(.simplex_expand(resp_k, keep_rows), nms)
        }
      }
    }
  }

  switch(
    type,
    response = resp,
    mean = mu,
    dispersion = phi,
    zero = pi0,
    one = pi1,
    all = data.frame(
      response = unname(resp),
      mu = unname(mu),
      phi = unname(phi),
      pi0 = unname(pi0),
      pi1 = unname(pi1),
      row.names = names(resp)
    )
  )
}


# Internal: dmu/deta of the mean link, accurate in both tails.
.simplex_mu_eta <- function(eta, link) {
  switch(
    link,
    logit = stats::plogis(eta) * stats::plogis(-eta),
    probit = stats::dnorm(eta),
    cloglog = exp(eta - exp(eta)),
    neglog = exp(-eta - exp(-eta)),
    cauchit = stats::dcauchy(eta)
  )
}


# Internal: estimable design matrix and linear predictor of one submodel, from
# the stored model frame/design (newdata = NULL) or from newdata.
.simplex_zois_part <- function(object, part, newdata) {
  keep <- .simplex_zois_keep(object)
  mask <- keep[[c(mean = "x", dispersion = "z", zero = "zero", one = "one")[[part]]]]
  coefs <- object$coefficients[[part]][mask]
  d <- object$design
  tt <- d[[paste0("terms_", part)]]
  has_f <- part == "mean" || isTRUE(d[[paste0("has_", part, "_formula")]])

  if (is.null(newdata)) {
    n <- length(object$fitted.values)
    M <- if (!is.null(object$x)) {
      object$x[[part]]
    } else if (!has_f) {
      matrix(1, n, 1L)
    } else if (!is.null(object$model)) {
      stats::model.matrix(tt, data = object$model,
                          contrasts.arg = d[[paste0("contrasts_", part)]])
    } else {
      stop("Design matrix not stored. Refit with x = TRUE or model = TRUE.",
           call. = FALSE)
    }
    off <- object$offset[[part]]
    rows <- rep(TRUE, n)
  } else if (has_f) {
    des <- .simplex_predict_design(
      newdata, stats::setNames(list(tt), part),
      list(d[[paste0("contrasts_", part)]]), list(d[[paste0("xlevels_", part)]])
    )
    M <- des$matrices[[part]]
    off <- .simplex_check_offset(.simplex_offset(tt, des$frames[[part]]),
                                 nrow(M), part)
    rows <- des$keep
  } else {
    n <- nrow(newdata)
    M <- matrix(1, n, 1L)
    off <- NULL
    rows <- rep(TRUE, n)
  }
  M <- M[, mask, drop = FALSE]
  eta <- as.numeric(M %*% coefs)
  if (!is.null(off)) eta <- eta + as.numeric(off)
  list(M = M, eta = eta, rows = rows)
}


# Internal: delta-method standard errors of predict.simplex_zois().
.simplex_zois_predict_se <- function(object, newdata, type) {
  V <- stats::vcov(object)
  if (is.null(V)) .simplex_vcov_error(object)
  V <- as.matrix(V)
  if (!is.null(newdata)) newdata <- .simplex_check_data(newdata)
  n <- if (is.null(newdata)) length(object$fitted.values) else nrow(newdata)
  has0 <- isTRUE(object$has_zero)
  has1 <- isTRUE(object$has_one)
  if ((type == "zero" && !has0) || (type == "one" && !has1)) {
    se <- rep(0, n)
    return(if (is.null(newdata)) .simplex_pad(object, se) else se)
  }

  need <- c(
    if (type %in% c("response", "mean")) "mean",
    if (type == "dispersion") "dispersion",
    if (type %in% c("response", "zero", "one") && has0) "zero",
    if (type %in% c("response", "zero", "one") && has1) "one"
  )
  parts <- lapply(stats::setNames(need, need),
                  function(nm) .simplex_zois_part(object, nm, newdata))
  rows <- Reduce(`&`, lapply(parts, `[[`, "rows"), rep(TRUE, n))
  # Each part was built on its own complete rows; keep the common ones.
  for (nm in need) {
    sel <- rows[parts[[nm]]$rows]
    parts[[nm]]$M <- parts[[nm]]$M[sel, , drop = FALSE]
    parts[[nm]]$eta <- parts[[nm]]$eta[sel]
  }
  m <- sum(rows)

  eta0 <- if ("zero" %in% need) parts$zero$eta else rep(-Inf, m)
  eta1 <- if ("one" %in% need) parts$one$eta else rep(-Inf, m)
  mx <- pmax(0, eta0, eta1)
  den <- exp(-mx) + exp(eta0 - mx) + exp(eta1 - mx)
  pi0 <- exp(eta0 - mx) / den
  pi1 <- exp(eta1 - mx) / den
  pint <- exp(-mx) / den

  link <- object$link$mean
  # Gradient blocks: one row per prediction, one column per coefficient.
  G <- list()
  if (type == "response") {
    eta <- parts$mean$eta
    mu <- as.numeric(simplex_linkinv(eta, link = link))
    E <- pi1 + pint * mu
    G$mean <- (pint * .simplex_mu_eta(eta, link)) * parts$mean$M
    if (has0) G$zero <- (-pi0 * E) * parts$zero$M
    if (has1) G$one <- (pi1 * (1 - E)) * parts$one$M
  } else if (type == "mean") {
    G$mean <- .simplex_mu_eta(parts$mean$eta, link) * parts$mean$M
  } else if (type == "dispersion") {
    eta <- parts$dispersion$eta
    dphi <- switch(object$link$dispersion, log = exp(eta), sqrt = 2 * eta,
                   identity = rep(1, length(eta)))
    G$dispersion <- dphi * parts$dispersion$M
  } else if (type == "zero") {
    G$zero <- (pi0 * (1 - pi0)) * parts$zero$M
    if (has1) G$one <- (-pi0 * pi1) * parts$one$M
  } else if (type == "one") {
    G$one <- (pi1 * (1 - pi1)) * parts$one$M
    if (has0) G$zero <- (-pi0 * pi1) * parts$zero$M
  }

  # Columns of V follow mean, dispersion, zero, one (estimable coefficients).
  k <- vapply(.simplex_zois_keep(object), sum, integer(1))
  end <- cumsum(k)
  pos <- stats::setNames(
    Map(function(a, b) if (b > 0L) seq.int(a - b + 1L, a) else integer(0), end, k),
    c("mean", "dispersion", "zero", "one")
  )
  v <- numeric(m)
  for (a in names(G)) {
    for (b in names(G)) {
      v <- v + rowSums((G[[a]] %*% V[pos[[a]], pos[[b]], drop = FALSE]) * G[[b]])
    }
  }
  se <- rep(NA_real_, n)
  se[rows] <- sqrt(pmax(v, 0))
  if (is.null(newdata)) {
    return(.simplex_pad(object, stats::setNames(se, names(object$fitted.values))))
  }
  stats::setNames(se, rownames(newdata))
}


# Internal: unpadded residuals for a "simplex_zois" fit.
.simplex_zois_resid_raw <- function(object, type = c("response", "quantile"),
                                    seed = NULL) {
  type <- match.arg(type)
  if (type == "response") {
    return(object$residuals)
  }

  if (!is.null(seed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      stats::runif(1)
    }
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv), add = TRUE)
  }

  y <- .simplex_zois_response(object)
  mu <- as.numeric(object$mu)
  phi <- as.numeric(object$dispersion.values)
  pi0 <- as.numeric(object$pi0)
  pi1 <- as.numeric(object$pi1)
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)

  # Logs of both tail probabilities of the randomized transform; the smaller one
  # gives the residual, so neither tail loses accuracy.
  lower <- upper <- numeric(length(y))
  tiny <- .Machine$double.xmin
  idx0 <- which(y == 0)
  idx1 <- which(y == 1)
  idx_mid <- which(y > 0 & y < 1)

  if (length(idx0) > 0L) {
    v <- stats::runif(length(idx0))
    p0 <- pmax(pi0[idx0], tiny)
    lower[idx0] <- log(p0) + log(v)
    upper[idx0] <- log1p(-p0 * v)
  }
  if (length(idx1) > 0L) {
    v <- stats::runif(length(idx1))
    p1 <- pmax(pi1[idx1], tiny)
    lower[idx1] <- log1p(-p1 * (1 - v))
    upper[idx1] <- log(p1) + log1p(-v)
  }
  if (length(idx_mid) > 0L) {
    l_int <- log(pmax(1 - pi0[idx_mid] - pi1[idx_mid], .Machine$double.eps))
    # log(p + exp(l)) without underflow when p = 0.
    log_add <- function(p, l) ifelse(p > 0, log(p + exp(l)), l)
    tail_int <- function(lower.tail) {
      l_int + psimplex(y[idx_mid], mu = mu[idx_mid], phi = phi[idx_mid],
                       lower.tail = lower.tail, log.p = TRUE, n_threads = nt)
    }
    lower[idx_mid] <- pmin(log_add(pi0[idx_mid], tail_int(TRUE)), 0)
    upper[idx_mid] <- pmin(log_add(pi1[idx_mid], tail_int(FALSE)), 0)
  }

  r <- ifelse(lower <= upper, stats::qnorm(lower, log.p = TRUE),
              stats::qnorm(upper, lower.tail = FALSE, log.p = TRUE))
  stats::setNames(r, names(object$fitted.values))
}


#' @title Residuals for a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Computes response residuals (\eqn{y_i - \hat E[Y_i]}) or Dunn and Smyth
#' (1996) randomized quantile residuals for the mixed discrete-continuous ZOIS
#' distribution.
#'
#' @details
#' For `type = "quantile"`, the probability integral transform is randomized on
#' the point masses at \eqn{0} and \eqn{1}:
#' \itemize{
#'   \item If \eqn{y_i = 0}, \eqn{u_i \sim \mathrm{Uniform}(0, \hat\pi_{0,i})}.
#'   \item If \eqn{y_i \in (0, 1)},
#'     \eqn{u_i = \hat\pi_{0,i} + (1 - \hat\pi_{0,i} - \hat\pi_{1,i}) F_{\mathrm{simplex}}(y_i; \hat\mu_i, \hat\phi_i)}.
#'   \item If \eqn{y_i = 1}, \eqn{u_i \sim \mathrm{Uniform}(1 - \hat\pi_{1,i}, 1)}.
#' }
#' The quantile residual is then \eqn{\Phi^{-1}(u_i)}.
#'
#' Given the true parameters, quantile residuals of a correctly specified model
#' are independent standard normal variables; evaluated at the estimates they
#' are approximately so. They use the fitted law only, so prior weights do not
#' enter them.
#'
#' @param object An object of class `"simplex_zois"`.
#' @param type Residual type: `"quantile"` (default) or `"response"`.
#' @param seed Optional RNG seed for the randomization of quantile residuals
#'   at the boundary observations, restoring `.Random.seed` on exit.
#' @param ... Additional arguments, currently ignored.
#'
#' @return A numeric vector of residuals (respecting `na.exclude()`).
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, **5**(3), 236--244.
#' \doi{10.1080/10618600.1996.10474708}
#'
#' @seealso [fastsimplexzois()], [plot.simplex_zois()]
#'
#' @examples
#' set.seed(42)
#' n <- 120
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' head(residuals(fit, seed = 1L))
#' head(residuals(fit, type = "response"))
#'
#' @export
residuals.simplex_zois <- function(
    object,
    type = c("quantile", "response"),
    seed = NULL,
    ...) {
  type <- match.arg(type)
  .simplex_pad(object, .simplex_zois_resid_raw(object, type, seed = seed))
}


#' @title Simulate Responses from a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Simulates response vectors in \eqn{[0, 1]} from a fitted `"simplex_zois"`
#' model by drawing boundary indicators from \eqn{(\hat\pi_0, 1 - \hat\pi_0 -
#' \hat\pi_1, \hat\pi_1)} and interior responses from [rsimplex()].
#'
#' @param object An object of class `"simplex_zois"`.
#' @param nsim Positive integer number of simulated response vectors.
#' @param seed Optional RNG seed handled as in [stats::simulate()], restoring
#'   `.Random.seed` on exit.
#' @param ... Additional arguments, currently ignored.
#'
#' @return A `data.frame` with `nsim` columns (`sim_1`, `sim_2`, ...), each of
#'   the length of `fitted(object)`, with the `"seed"` attribute attached.
#'   Observations with zero weight are simulated too, and rows dropped by
#'   [stats::na.exclude()] are `NA`.
#'
#' @seealso [fastsimplexzois()], [rsimplex()]
#'
#' @examples
#' set.seed(42)
#' n <- 120
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' sims <- simulate(fit, nsim = 2, seed = 1L)
#' head(sims)
#'
#' @export
simulate.simplex_zois <- function(object, nsim = 1, seed = NULL, ...) {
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
  mu <- unname(object$mu)
  phi <- unname(object$dispersion.values)
  pi0 <- unname(object$pi0)
  pi1 <- unname(object$pi1)

  draw_one <- function(...) {
    u <- stats::runif(n)
    y_sim <- numeric(n)
    is0 <- u < pi0
    is1 <- !is0 & (u > 1 - pi1)
    is_mid <- !is0 & !is1
    y_sim[is0] <- 0
    y_sim[is1] <- 1
    if (any(is_mid)) {
      y_sim[is_mid] <- rsimplex(sum(is_mid), mu = mu[is_mid], phi = phi[is_mid])
    }
    y_sim
  }

  cols <- lapply(seq_len(nsim), draw_one)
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


# Internal: human-readable ZOIS subtype label.
.zois_label <- function(has_zero, has_one) {
  if (isTRUE(has_zero) && isTRUE(has_one)) {
    "Zero-one-inflated simplex regression"
  } else if (isTRUE(has_zero)) {
    "Zero-inflated simplex regression"
  } else if (isTRUE(has_one)) {
    "One-inflated simplex regression"
  } else {
    "Interior simplex regression (no boundary observations)"
  }
}


#' @title Print a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Compactly prints a fitted `"simplex_zois"` object: model type, formula,
#' links, boundary observation counts, joint log-likelihood, AIC, BIC,
#' convergence status, and component coefficient vectors. The boundary
#' coefficients are on the scale \eqn{\log(\pi_0/\pi_{int})} or
#' \eqn{\log(\pi_1/\pi_{int})}, with \eqn{\pi_{int} = 1 - \pi_0 - \pi_1}.
#'
#' @param x An object of class `"simplex_zois"`.
#' @param digits Integer; number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The object `x`, invisibly.
#'
#' @seealso [fastsimplexzois()], [summary.simplex_zois()]
#'
#' @examples
#' set.seed(42)
#' n <- 120
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' print(fit)
#'
#' @export
print.simplex_zois <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\n", .zois_label(x$has_zero, x$has_one), " (", x$type, ")\n", sep = "")
  cat("Formula: ")
  print(stats::formula(x$formula), showEnv = FALSE)
  cat("Mean link:", x$link$mean, "| Dispersion link:", x$link$dispersion, "\n")
  cat("Observations:", x$nobs,
      " (zero:", x$n_boundary[["zero"]],
      ", interior:", x$n_boundary[["interior"]],
      ", one:", x$n_boundary[["one"]], ")\n", sep = "")
  cat("Log-likelihood:", formatC(x$logLik, digits = digits, format = "fg"),
      "| AIC:", formatC(x$AIC, digits = digits, format = "fg"),
      "| BIC:", formatC(x$BIC, digits = digits, format = "fg"), "\n")
  cat("Convergence:", x$convergence, "-", x$message, "\n\n")

  cat("Mean coefficients [", x$link$mean, " link]:\n", sep = "")
  print(round(x$coefficients$mean, digits))
  cat("\nDispersion coefficients [", x$link$dispersion, " link]:\n", sep = "")
  print(round(x$coefficients$dispersion, digits))
  if (isTRUE(x$has_zero)) {
    cat("\nZero-inflation coefficients [log(pi0/pi_int), ", x$link$zero,
        "]:\n", sep = "")
    print(round(x$coefficients$zero, digits))
  }
  if (isTRUE(x$has_one)) {
    cat("\nOne-inflation coefficients [log(pi1/pi_int), ", x$link$one,
        "]:\n", sep = "")
    print(round(x$coefficients$one, digits))
  }
  invisible(x)
}


#' @title Summarize a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Produces a summary of a fitted `"simplex_zois"` object, including Wald
#' coefficient tables for the interior mean and dispersion submodels and any
#' active zero- and/or one-inflation submodels (on the scales
#' \eqn{\log(\pi_0/\pi_{int})} and \eqn{\log(\pi_1/\pi_{int})}), boundary
#' observation counts, joint and component log-likelihoods, AIC, BIC, and convergence
#' diagnostics.
#'
#' @param object An object of class `"simplex_zois"`.
#' @param x An object of class `"summary.simplex_zois"`.
#' @param digits Integer; number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return An object of class `"summary.simplex_zois"`. The `print` method
#'   returns `x` invisibly.
#'
#' @seealso [fastsimplexzois()], [print.simplex_zois()]
#'
#' @examples
#' set.seed(42)
#' n <- 120
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' summary(fit)
#'
#' @export
summary.simplex_zois <- function(object, ...) {
  p <- length(object$coefficients$mean)
  q <- length(object$coefficients$dispersion)
  p0 <- if (isTRUE(object$has_zero)) length(object$coefficients$zero) else 0L
  p1 <- if (isTRUE(object$has_one)) length(object$coefficients$one) else 0L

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

  off <- 0L
  mean_tab <- full[off + seq_len(p), , drop = FALSE]
  rownames(mean_tab) <- names(object$coefficients$mean)
  off <- off + p

  disp_tab <- full[off + seq_len(q), , drop = FALSE]
  rownames(disp_tab) <- names(object$coefficients$dispersion)
  off <- off + q

  zero_tab <- NULL
  if (p0 > 0L) {
    zero_tab <- full[off + seq_len(p0), , drop = FALSE]
    rownames(zero_tab) <- names(object$coefficients$zero)
    off <- off + p0
  }

  one_tab <- NULL
  if (p1 > 0L) {
    one_tab <- full[off + seq_len(p1), , drop = FALSE]
    rownames(one_tab) <- names(object$coefficients$one)
  }

  structure(
    list(
      call = object$call,
      formula = object$formula,
      link = object$link,
      type = object$type,
      has_zero = object$has_zero,
      has_one = object$has_one,
      n_boundary = object$n_boundary,
      coefficients = list(
        mean = mean_tab,
        dispersion = disp_tab,
        zero = zero_tab,
        one = one_tab
      ),
      logLik = object$logLik,
      logLik_components = object$logLik_components,
      AIC = object$AIC,
      BIC = object$BIC,
      nobs = object$nobs,
      df = object$df,
      df.residual = object$df.residual,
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
      iterations = object$iterations
    ),
    class = "summary.simplex_zois"
  )
}


#' @rdname summary.simplex_zois
#' @export
print.summary.simplex_zois <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    ...) {
  cat("\nCall:\n")
  print(x$call)

  if (!is.null(x$convergence) && x$convergence != 0L) {
    cat("\n*** MODEL DID NOT CONVERGE (code ", x$convergence, ": ", x$message,
        ") -- results below are UNRELIABLE. ***\n", sep = "")
  }

  cat("\n", .zois_label(x$has_zero, x$has_one), " (", x$type, ")\n", sep = "")
  cat("Boundary counts: zero = ", x$n_boundary[["zero"]],
      ", interior = ", x$n_boundary[["interior"]],
      ", one = ", x$n_boundary[["one"]],
      " (total = ", x$nobs, ")\n", sep = "")

  has_zero <- isTRUE(x$has_zero)
  has_one <- isTRUE(x$has_one)

  cat("\nCoefficients (mean model with ", x$link$mean, " link):\n", sep = "")
  stats::printCoefmat(x$coefficients$mean, digits = digits, signif.legend = FALSE)

  cat("\nCoefficients (dispersion model with ", x$link$dispersion, " link):\n",
      sep = "")
  stats::printCoefmat(
    x$coefficients$dispersion, digits = digits,
    signif.legend = (!has_zero && !has_one)
  )

  if (has_zero) {
    cat("\nCoefficients (zero-inflation model, log(pi0/pi_int), ",
        x$link$zero, "):\n", sep = "")
    stats::printCoefmat(
      x$coefficients$zero, digits = digits,
      signif.legend = !has_one
    )
  }

  if (has_one) {
    cat("\nCoefficients (one-inflation model, log(pi1/pi_int), ",
        x$link$one, "):\n", sep = "")
    stats::printCoefmat(x$coefficients$one, digits = digits, signif.legend = TRUE)
  }

  cat("\nLog-likelihood:", formatC(x$logLik, digits = digits, format = "fg"),
      " (interior:", formatC(x$logLik_components[["interior"]],
                             digits = digits, format = "fg"),
      ", boundary:", formatC(x$logLik_components[["boundary"]],
                             digits = digits, format = "fg"), ")\n", sep = "")
  cat("AIC:", formatC(x$AIC, digits = digits, format = "fg"),
      "| BIC:", formatC(x$BIC, digits = digits, format = "fg"),
      "| df:", x$df, "\n")
  .simplex_print_diagnostics(x)
  cat("Convergence:", x$convergence, "-", x$message, "\n")
  invisible(x)
}


# Internal: reliability table of one boundary class: weighted observed share and
# mean fitted probability, with 95% Wilson limits from the effective bin size.
# Each distinct fitted probability is a bin when there are at most `max_bins` of
# them; otherwise the bins are cut at weighted quantiles.
.simplex_zois_reliability <- function(is_class, prob, weights, label,
                                      max_bins = 10L) {
  keep <- weights > 0 & is.finite(prob)
  z <- as.numeric(is_class[keep])
  p <- prob[keep]
  w <- weights[keep]
  ord <- order(p)
  z <- z[ord]
  p <- p[ord]
  w <- w[ord]
  # Equal fitted probabilities (to 12 digits) always share a bin.
  ps <- signif(p, 12)
  lev <- unique(ps)
  bin <- if (length(lev) <= max_bins) {
    match(ps, lev)
  } else {
    cw <- (cumsum(w) - 0.5 * w) / sum(w)
    q <- stats::approx(cw, p, xout = seq(0, 1, length.out = max_bins + 1L),
                       rule = 2, ties = "ordered")$y
    brk <- unique(signif(q, 12))
    if (length(brk) < 2L) {
      rep(1L, length(p))
    } else {
      findInterval(ps, brk, rightmost.closed = TRUE, all.inside = TRUE)
    }
  }
  z2 <- stats::qnorm(0.975)^2
  out <- lapply(split(seq_along(p), bin), function(ii) {
    wi <- w[ii]
    sw <- sum(wi)
    obs <- sum(wi * z[ii]) / sw
    n_eff <- sw^2 / sum(wi^2)
    mid <- (obs + z2 / (2 * n_eff)) / (1 + z2 / n_eff)
    half <- sqrt(z2 * (obs * (1 - obs) / n_eff + z2 / (4 * n_eff^2))) /
      (1 + z2 / n_eff)
    data.frame(predicted = sum(wi * p[ii]) / sw, observed = obs,
               lower = if (obs <= 0) 0 else mid - half,
               upper = if (obs >= 1) 1 else mid + half,
               n = length(ii))
  })
  out <- do.call(rbind, out)
  out$class <- label
  rownames(out) <- NULL
  out
}


# Internal: build Panel 5 (boundary reliability) for plot.simplex_zois().
.simplex_zois_boundary_panel <- function(x) {
  .data <- ggplot2::.data
  y <- .simplex_zois_response(x)
  n <- length(y)
  w <- if (!is.null(x$prior.weights)) as.numeric(x$prior.weights) else rep(1, n)

  rel <- list()
  if (isTRUE(x$has_zero)) {
    rel$zero <- .simplex_zois_reliability(y == 0, as.numeric(x$pi0), w, "Zero")
  }
  if (isTRUE(x$has_one)) {
    rel$one <- .simplex_zois_reliability(y == 1, as.numeric(x$pi1), w, "One")
  }
  if (!length(rel)) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0,
                          label = "No boundary observations") +
        ggplot2::labs(x = NULL, y = NULL, title = "Boundary calibration") +
        ggplot2::theme_bw(base_size = 11)
    )
  }
  cal_df <- do.call(rbind, rel)
  rownames(cal_df) <- NULL
  cal_df$class <- factor(cal_df$class, levels = c("Zero", "One"))

  ggplot2::ggplot(
    cal_df,
    ggplot2::aes(x = .data$predicted, y = .data$observed)
  ) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2,
                         color = "grey50") +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      color = "#2c7fb8", alpha = 0.6
    ) +
    ggplot2::geom_point(color = "#2c7fb8", size = 1.8) +
    ggplot2::facet_wrap(ggplot2::vars(.data$class), scales = "free") +
    ggplot2::labs(
      x = "Mean fitted probability",
      y = "Observed share",
      title = "Boundary calibration"
    ) +
    ggplot2::theme_bw(base_size = 11)
}


#' @title Diagnostic Plots for a Zero/One-Inflated Simplex Fit
#'
#' @description
#' Produces model-diagnostic plots for a fitted `"simplex_zois"` object using
#' \pkg{ggplot2}. Up to five panels are available:
#'
#' \enumerate{
#'   \item Residuals against the overall fitted response
#'     \eqn{\hat E[Y] = \hat\pi_1 + (1 - \hat\pi_0 - \hat\pi_1)\hat\mu}.
#'   \item Normal quantile-quantile plot of the residuals, with a reference line
#'     through the first and third quartiles.
#'   \item Scale-location plot (\eqn{\sqrt{|\text{residual}|}} against
#'     \eqn{\hat E[Y]}).
#'   \item Observed response against the overall fitted response, with the
#'     identity line.
#'   \item Boundary calibration (reliability) plot for each active boundary
#'     class: the weighted observed share of that class against the weighted
#'     mean fitted probability \eqn{\hat\pi_0} (or \eqn{\hat\pi_1}) within
#'     bins, with 95% Wilson intervals and the identity line. Each distinct
#'     fitted probability is a bin when there are at most 10; otherwise up to 10
#'     bins are cut at its weighted quantiles. A systematic departure from the
#'     line shows a misspecified boundary submodel; about one interval in twenty
#'     misses the line by chance.
#' }
#'
#' @details
#' By default, `type = "quantile"` uses randomized quantile residuals
#' (Dunn and Smyth, 1996). Under a correctly specified model they are exactly
#' standard normal at the true parameters and approximately so at the
#' estimates. Supply `seed` to obtain reproducible panels without altering the caller's RNG state. When
#' boundary observations (`0` or `1`) are present, points in panels 1, 3, and 4
#' are colored by support component while the optional LOESS smoother is fitted
#' across all observations.
#'
#' Each panel is a self-contained `ggplot` object. Only the panels requested in
#' `which` are constructed. When multiple panels are requested they are combined
#' with \pkg{patchwork} if installed; otherwise they are drawn sequentially.
#'
#' @param x A fitted `"simplex_zois"` object.
#' @param which Non-empty integer vector selecting panels, a subset of `1:5`.
#' @param type Residual type used in panels 1--3: `"quantile"` (default) or
#'   `"response"`. See [residuals.simplex_zois()].
#' @param smooth Logical; if `TRUE` (default) adds a LOESS smoother to panels
#'   1 and 3 when there are enough observations and distinct fitted values.
#' @param seed Optional RNG seed used when `type = "quantile"`, restoring
#'   `.Random.seed` on exit.
#' @param ... Additional arguments, currently ignored.
#'
#' @return Invisibly, a single `ggplot` object (one panel), a combined
#'   \pkg{patchwork} object (multiple panels when \pkg{patchwork} is
#'   installed), or a named list of `ggplot` objects.
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, **5**(3), 236--244.
#' \doi{10.1080/10618600.1996.10474708}
#'
#' @seealso [fastsimplexzois()], [residuals.simplex_zois()],
#'   [plot.simplex_fast()]
#'
#' @examples
#' set.seed(42)
#' n <- 200
#' dat <- data.frame(x1 = rnorm(n))
#' y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#' u <- runif(n)
#' dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#' fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   p <- plot(fit, which = c(2, 5), seed = 1L)
#' }
#'
#' @export
plot.simplex_zois <- function(
    x,
    which = 1:5,
    type = c("quantile", "response"),
    smooth = TRUE,
    seed = NULL,
    ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for the diagnostic plots.", call. = FALSE)
  }
  type <- match.arg(type)
  which <- as.integer(which)
  if (length(which) < 1L || anyNA(which) || !all(which %in% 1:5)) {
    stop("'which' must be a non-empty subset of 1:5.", call. = FALSE)
  }
  which <- sort(unique(which))

  need_resid <- any(which %in% 1:4)
  if (need_resid) {
    fitted_y <- as.numeric(x$fitted.values)
    res <- as.numeric(.simplex_zois_resid_raw(x, type = type, seed = seed))
    y <- .simplex_zois_response(x)
    n <- length(res)
    fin <- is.finite(res)
    can_smooth <- isTRUE(smooth) && n >= 10L && length(unique(fitted_y[fin])) >= 4L
    res_label <- paste0(
      toupper(substring(type, 1L, 1L)), substring(type, 2L), " residuals"
    )
    regime <- ifelse(y == 0, "Zero", ifelse(y == 1, "One", "Interior"))
    present_levels <- intersect(c("Zero", "Interior", "One"), unique(regime))
    has_boundary_pts <- length(present_levels) > 1L

    df <- data.frame(
      fitted = fitted_y,
      response = y,
      resid = res,
      root_abs = sqrt(abs(res)),
      regime = factor(regime, levels = present_levels)
    )
    regime_cols <- c(Zero = "#d95f02", Interior = "grey25", One = "#1b9e77")
  }

  base_theme <- ggplot2::theme_bw(base_size = 11)
  .data <- ggplot2::.data

  add_points <- function(p) {
    if (has_boundary_pts) {
      p +
        ggplot2::geom_point(
          ggplot2::aes(color = .data$regime),
          alpha = 0.6
        ) +
        ggplot2::scale_color_manual(
          values = regime_cols[present_levels],
          name = NULL
        )
    } else {
      p + ggplot2::geom_point(alpha = 0.5)
    }
  }

  add_smooth <- function(p) {
    if (can_smooth) {
      p <- p + ggplot2::geom_smooth(
        method = "loess", formula = y ~ x, se = FALSE,
        color = "#2c7fb8", linewidth = 0.6
      )
    }
    p
  }

  apply_theme <- function(p, with_legend = FALSE) {
    p <- p + base_theme
    if (with_legend && has_boundary_pts) {
      p <- p + ggplot2::theme(legend.position = "bottom")
    }
    p
  }

  build_panel <- function(id) {
    if (id == 1L) {
      p <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data$fitted, y = .data$resid)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = 2, color = "grey40")
      p <- add_smooth(add_points(p)) +
        ggplot2::labs(
          x = expression(hat(E) * "[Y]"),
          y = res_label,
          title = "Residuals vs fitted"
        )
      apply_theme(p, with_legend = TRUE)
    } else if (id == 2L) {
      res_fin <- res[fin]
      n_fin <- length(res_fin)
      qq <- data.frame(
        theoretical = if (n_fin > 0L) stats::qnorm(stats::ppoints(n_fin)) else numeric(0),
        sample = sort(res_fin)
      )
      p <- ggplot2::ggplot(
        qq,
        ggplot2::aes(x = .data$theoretical, y = .data$sample)
      )
      if (n_fin >= 2L) {
        qy <- stats::quantile(res_fin, c(0.25, 0.75), names = FALSE, type = 7)
        qx <- stats::qnorm(c(0.25, 0.75))
        slope <- diff(qy) / diff(qx)
        intercept <- qy[1L] - slope * qx[1L]
        if (is.finite(slope) && is.finite(intercept)) {
          p <- p + ggplot2::geom_abline(
            slope = slope, intercept = intercept,
            color = "grey40", linetype = 2
          )
        }
      }
      p <- p +
        ggplot2::geom_point(alpha = 0.5) +
        ggplot2::labs(
          x = "Theoretical quantiles", y = "Sample quantiles", title = "Normal Q-Q"
        )
      apply_theme(p)
    } else if (id == 3L) {
      p <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data$fitted, y = .data$root_abs)
      )
      p <- add_smooth(add_points(p)) +
        ggplot2::labs(
          x = expression(hat(E) * "[Y]"),
          y = expression(sqrt(abs(residuals))),
          title = "Scale-Location"
        )
      apply_theme(p, with_legend = TRUE)
    } else if (id == 4L) {
      p <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data$fitted, y = .data$response)
      ) +
        ggplot2::geom_abline(
          slope = 1, intercept = 0, color = "grey40", linetype = 2
        )
      p <- add_points(p) +
        ggplot2::labs(
          x = expression(hat(E) * "[Y]"),
          y = "Observed response",
          title = "Observed vs fitted"
        )
      apply_theme(p, with_legend = TRUE)
    } else {
      .simplex_zois_boundary_panel(x)
    }
  }

  selected <- lapply(which, build_panel)
  names(selected) <- as.character(which)

  if (length(selected) == 1L) {
    print(selected[[1L]])
    return(invisible(selected[[1L]]))
  }
  if (requireNamespace("patchwork", quietly = TRUE)) {
    combined <- patchwork::wrap_plots(selected, ncol = 2L)
    print(combined)
    return(invisible(combined))
  }
  for (p in selected) print(p)
  invisible(selected)
}


#' @title Tidying Methods for Zero/One-Inflated Simplex Fits
#'
#' @description
#' Implements the `tidy()`, `glance()`, and `augment()` generics from
#' \pkg{generics} (and \pkg{broom}) for objects of class `"simplex_zois"`
#' produced by [fastsimplexzois()]. Methods are registered lazily via delayed S3
#' dispatch so no hard runtime dependency on \pkg{generics} or \pkg{broom} is
#' required.
#'
#' @param x A fitted `"simplex_zois"` object.
#' @param conf.int Logical; if `TRUE`, include Wald confidence intervals
#'   `conf.low` and `conf.high`.
#' @param conf.level Numeric confidence level strictly between `0` and `1`
#'   (default `0.95`).
#' @param exponentiate Logical; if `TRUE`, exponentiate parameter estimates
#'   (and confidence bounds when `conf.int = TRUE`).
#' @param data Optional base `data.frame` for `augment()` when `newdata` is
#'   `NULL`. Defaults to `model.frame(x)`.
#' @param newdata Optional `data.frame` of new observations for `augment()`.
#' @param type.predict Character string controlling `.fitted` in `augment()`:
#'   `"response"` (default), `"mean"`, `"dispersion"`, `"zero"`, or `"one"`.
#' @param type.residuals Character string controlling `.resid` in `augment()`:
#'   `"response"` (default) or `"quantile"`.
#' @param ... Additional arguments, currently ignored.
#'
#' @return A `data.frame` containing coefficient summaries (`tidy`), a one-row
#'   model summary (`glance`), or observation-level augmented data (`augment`).
#'
#' @seealso [fastsimplexzois()], [summary.simplex_zois()]
#'
#' @examples
#' if (requireNamespace("generics", quietly = TRUE)) {
#'   set.seed(42)
#'   n <- 120
#'   dat <- data.frame(x1 = rnorm(n))
#'   y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
#'   u <- runif(n)
#'   dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
#'   fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#'   generics::tidy(fit, conf.int = TRUE)
#'   generics::glance(fit)
#'   head(generics::augment(fit))
#' }
#'
#' @name simplex_zois-tidiers
#' @rdname simplex_zois-tidiers
#' @method tidy simplex_zois
#' @rawNamespace S3method(generics::tidy, simplex_zois)
tidy.simplex_zois <- function(
    x,
    conf.int = FALSE,
    conf.level = 0.95,
    exponentiate = FALSE,
    ...) {
  .simplex_check_tidy_args(conf.int, conf.level, exponentiate)

  p <- length(x$coefficients$mean)
  q <- length(x$coefficients$dispersion)
  p0 <- if (isTRUE(x$has_zero)) length(x$coefficients$zero) else 0L
  p1 <- if (isTRUE(x$has_one)) length(x$coefficients$one) else 0L

  comp <- c(
    rep("mean", p),
    rep("dispersion", q),
    if (p0 > 0L) rep("zero", p0) else character(0),
    if (p1 > 0L) rep("one", p1) else character(0)
  )
  terms_nm <- c(
    names(x$coefficients$mean),
    names(x$coefficients$dispersion),
    if (p0 > 0L) names(x$coefficients$zero) else character(0),
    if (p1 > 0L) names(x$coefficients$one) else character(0)
  )

  est <- as.numeric(x$par)
  se <- as.numeric(x$standard_errors)
  stat <- est / se
  pval <- 2 * stats::pnorm(abs(stat), lower.tail = FALSE)

  out <- data.frame(
    component = comp,
    term = terms_nm,
    estimate = est,
    std.error = se,
    statistic = stat,
    p.value = pval,
    stringsAsFactors = FALSE
  )

  if (isTRUE(conf.int)) {
    if (!is.null(x$vcov)) {
      ci <- stats::confint(x, level = conf.level)
      out$conf.low <- as.numeric(ci[, 1L])
      out$conf.high <- as.numeric(ci[, 2L])
    } else {
      out$conf.low <- rep(NA_real_, nrow(out))
      out$conf.high <- rep(NA_real_, nrow(out))
    }
  }

  if (isTRUE(exponentiate)) {
    out$estimate <- exp(out$estimate)
    if (isTRUE(conf.int)) {
      out$conf.low <- exp(out$conf.low)
      out$conf.high <- exp(out$conf.high)
    }
  }

  rownames(out) <- NULL
  out
}


#' @rdname simplex_zois-tidiers
#' @method glance simplex_zois
#' @rawNamespace S3method(generics::glance, simplex_zois)
glance.simplex_zois <- function(x, ...) {
  .simplex_reml_ic_warning(x, "glance() AIC/BIC")
  data.frame(
    logLik = as.numeric(stats::logLik(x)),
    AIC = as.numeric(x$AIC),
    BIC = as.numeric(x$BIC),
    df.residual = as.integer(x$df.residual),
    nobs = as.integer(stats::nobs(x)),
    n.zero = as.integer(x$n_boundary[["zero"]]),
    n.interior = as.integer(x$n_boundary[["interior"]]),
    n.one = as.integer(x$n_boundary[["one"]]),
    stringsAsFactors = FALSE
  )
}


#' @rdname simplex_zois-tidiers
#' @method augment simplex_zois
#' @rawNamespace S3method(generics::augment, simplex_zois)
augment.simplex_zois <- function(
    x,
    data = NULL,
    newdata = NULL,
    type.predict = c("response", "mean", "dispersion", "zero", "one"),
    type.residuals = c("response", "quantile"),
    ...) {
  type.predict <- match.arg(type.predict)
  type.residuals <- match.arg(type.residuals)

  if (!is.null(newdata)) {
    out <- as.data.frame(newdata)
    preds <- stats::predict(x, newdata = newdata, type = "all")
    out$.fitted <- as.numeric(
      switch(
        type.predict,
        response = preds$response,
        mean = preds$mu,
        dispersion = preds$phi,
        zero = preds$pi0,
        one = preds$pi1
      )
    )
    out$.fitted.mean <- as.numeric(preds$mu)
    out$.fitted.dispersion <- as.numeric(preds$phi)
    out$.fitted.zero <- as.numeric(preds$pi0)
    out$.fitted.one <- as.numeric(preds$pi1)
    return(out)
  }

  resp_pad <- stats::fitted(x, type = "response")
  n_pad <- length(resp_pad)
  out <- .simplex_augment_base(x, data = data, n_pad = n_pad)
  n_out <- nrow(out)

  fit_pad <- stats::fitted(x, type = type.predict)
  mu_pad <- stats::fitted(x, type = "mean")
  disp_pad <- stats::fitted(x, type = "dispersion")
  zero_pad <- stats::fitted(x, type = "zero")
  one_pad <- stats::fitted(x, type = "one")
  res_pad <- stats::residuals(x, type = type.residuals)

  out$.fitted <- .simplex_augment_align(fit_pad, x, n_out, n_pad)
  out$.fitted.mean <- .simplex_augment_align(mu_pad, x, n_out, n_pad)
  out$.fitted.dispersion <- .simplex_augment_align(disp_pad, x, n_out, n_pad)
  out$.fitted.zero <- .simplex_augment_align(zero_pad, x, n_out, n_pad)
  out$.fitted.one <- .simplex_augment_align(one_pad, x, n_out, n_pad)
  out$.resid <- .simplex_augment_align(res_pad, x, n_out, n_pad)
  out
}
