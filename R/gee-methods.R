# gee-methods.R
# S3 extractor, prediction, diagnostic, plotting, and tidying methods for
# objects of class "simplex_gee" produced by fastsimplexgee().


#' @title Extractor Methods for Simplex GEE Fits
#'
#' @description
#' Standard extractor and inference methods for objects of class
#' `"simplex_gee"` produced by [fastsimplexgee()].
#'
#' \describe{
#'   \item{`coef`}{Returns estimated regression coefficients (`model = "all"`,
#'     `"mean"`, or `"dispersion"`). Aliased coefficients are `NA`.}
#'   \item{`vcov`}{Returns the cluster-robust Liang--Zeger sandwich covariance
#'     matrix (`type = "robust"`, default) or the model-based covariance matrix
#'     (`type = "naive"`) for `"all"`, `"mean"`, or `"dispersion"`.}
#'   \item{`confint`}{Returns Wald confidence intervals using either robust
#'     (`type = "robust"`, default) or model-based (`type = "naive"`) standard
#'     errors.}
#'   \item{`fitted`}{Returns fitted marginal means (`model = "mean"`) or fitted
#'     dispersions (`model = "dispersion"`), respecting `na.exclude()`.}
#'   \item{`residuals`}{Returns marginal residuals: `"quantile"` (default),
#'     `"response"`, `"pearson"`, `"deviance"`, `"stdPerr"`, `"stdscor"`, or
#'     `"adjvar"`. With prior weights \eqn{w_{ij}}{w_ij}, `"pearson"`,
#'     `"deviance"`, `"stdPerr"` and `"stdscor"` include the factor
#'     \eqn{\sqrt{w_{ij}}}{sqrt(w_ij)}, as in [stats::residuals.glm()];
#'     `"quantile"`, `"response"` and `"adjvar"` are unweighted.}
#'   \item{`deviance`}{Returns the marginal unscaled deviance
#'     \eqn{\sum_i d(y_i;\hat\mu_i)} (default) or `type = "scaled"`
#'     (\eqn{\sum_i d(y_i;\hat\mu_i)/\hat\phi_i}).}
#'   \item{`nobs`, `ngrps`}{Return the number of observations and the number of
#'     clusters with positive weight.}
#'   \item{`formula`, `terms`, `model.frame`, `model.matrix`}{Return the model
#'     formula, submodel terms, stored model frame, and design matrices.}
#'   \item{`weights`}{Returns the prior observation weights (or `NULL` when
#'     unweighted), padded for `na.exclude()`.}
#'   \item{`update`}{Refits the GEE model with a modified formula and/or
#'     arguments.}
#' }
#'
#' @param object,x,formula A fitted `"simplex_gee"` object (the argument name
#'   matches the corresponding generic).
#' @param model For `coef` and `vcov`, one of `"all"`, `"mean"`, or
#'   `"dispersion"`; for `fitted`, `terms`, and `model.matrix`, one of `"mean"`
#'   or `"dispersion"`.
#' @param type For `vcov` and `confint`, `"robust"` (default) or `"naive"`.
#'   For `residuals`, one of `"quantile"`, `"response"`, `"pearson"`,
#'   `"deviance"`, `"stdPerr"`, `"stdscor"`, or `"adjvar"`. For `deviance`,
#'   `"unscaled"` (default) or `"scaled"`.
#' @param parm For `confint`, numeric indices (including negative indices) or
#'   parameter names selecting parameters to report. Defaults to all.
#' @param level For `confint`, the confidence level (default `0.95`).
#' @param formula. For `update`, a formula change following
#'   [stats::update.formula()].
#' @param evaluate For `update`, logical; if `TRUE` (default) evaluates the
#'   updated call and returns the refitted model, otherwise returns the call.
#' @param ... Additional arguments passed to methods.
#'
#' @return `coef`, `fitted`, `residuals`, and `weights` return numeric vectors
#'   (or `NULL` for unweighted `weights`); `vcov`, `confint`, and
#'   `model.matrix` return matrices; `deviance` returns a scalar numeric;
#'   `nobs` and `ngrps` return scalar integers; `formula`, `terms`, and
#'   `model.frame` return the corresponding model objects; `update` returns a
#'   refitted `"simplex_gee"` object or unevaluated call.
#'
#' @seealso [fastsimplexgee()], [summary.simplex_gee()],
#'   [predict.simplex_gee()], [plot.simplex_gee()]
#'
#' @examples
#' set.seed(1)
#' M <- 30; ni <- 4; N <- M * ni
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(M), each = ni)),
#'   visit = rep(seq_len(ni), times = M),
#'   x1 = rnorm(N)
#' )
#' b <- rnorm(M, 0, 0.35)[dat$subject]
#' dat$y <- rsimplex(N, simplex_linkinv(0.1 + 0.5 * dat$x1 + b, "logit"), 1.5)
#' fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                       corr = "Exc", n_threads = 1L)
#' coef(fit)
#' vcov(fit, type = "robust")
#' confint(fit)
#' ngrps(fit)
#' deviance(fit)
#'
#' @name simplex_gee-methods
#' @rdname simplex_gee-methods
#' @export
coef.simplex_gee <- function(object, model = c("all", "mean", "dispersion"), ...) {
  model <- match.arg(model)
  switch(
    model,
    all = object$par,
    mean = object$coefficients$mean,
    dispersion = object$coefficients$dispersion
  )
}


#' @rdname simplex_gee-methods
#' @export
vcov.simplex_gee <- function(
    object,
    type = c("robust", "naive"),
    model = c("all", "mean", "dispersion"),
    ...) {
  type <- match.arg(type)
  model <- match.arg(model)
  vc_all <- if (type == "robust") object$vcov else object$vcov_naive
  if (is.null(vc_all)) {
    .simplex_vcov_error(object)
  }
  if (model == "all") return(vc_all)

  p_full <- length(object$coefficients$mean)
  q_full <- length(object$coefficients$dispersion)
  al <- object[["aliased"]]
  if (is.null(al)) al <- rep(FALSE, p_full + q_full)
  keep_x <- !al[seq_len(p_full)]
  keep_z <- !al[p_full + seq_len(q_full)]
  p_est <- sum(keep_x)
  q_est <- sum(keep_z)

  if (model == "mean") {
    return(vc_all[seq_len(p_est), seq_len(p_est), drop = FALSE])
  }
  idx <- p_est + seq_len(q_est)
  vc <- vc_all[idx, idx, drop = FALSE]
  dn <- names(object$coefficients$dispersion)[keep_z]
  dimnames(vc) <- list(dn, dn)
  vc
}


#' @rdname simplex_gee-methods
#' @export
confint.simplex_gee <- function(
    object,
    parm,
    level = 0.95,
    type = c("robust", "naive"),
    ...) {
  type <- match.arg(type)
  vc <- if (type == "robust") object$vcov else object$vcov_naive
  if (is.null(vc)) {
    .simplex_vcov_error(object)
  }
  se <- if (type == "robust") object$standard_errors else object$standard_errors_naive
  .simplex_confint(object$par, se, parm, level, missing(parm))
}


#' @rdname simplex_gee-methods
#' @export
fitted.simplex_gee <- function(object, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  .simplex_pad(
    object,
    if (model == "mean") object$fitted.values else object$dispersion.values
  )
}


#' @rdname simplex_gee-methods
#' @export
residuals.simplex_gee <- function(
    object,
    type = c("quantile", "response", "pearson", "deviance",
             "stdPerr", "stdscor", "adjvar"),
    ...) {
  type <- match.arg(type)
  .simplex_pad(object, .simplex_resid_raw(object, type))
}


#' @rdname simplex_gee-methods
#' @export
deviance.simplex_gee <- function(object, type = c("unscaled", "scaled"), ...) {
  .simplex_deviance(object, match.arg(type))
}


#' @rdname simplex_gee-methods
#' @export
nobs.simplex_gee <- function(object, ...) object$nobs


#' @rdname simplex_gee-methods
#' @export
#' @rawNamespace S3method(lme4::ngrps, simplex_gee)
ngrps.simplex_gee <- function(object, ...) object$ngrps


#' @rdname simplex_gee-methods
#' @export
formula.simplex_gee <- function(x, ...) {
  stats::formula(x$formula)
}


#' @rdname simplex_gee-methods
#' @export
terms.simplex_gee <- function(x, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  x$terms[[model]]
}


#' @rdname simplex_gee-methods
#' @export
model.frame.simplex_gee <- function(formula, ...) {
  if (is.null(formula$model)) {
    stop("Model frame not stored. Refit with model = TRUE.", call. = FALSE)
  }
  formula$model
}


#' @rdname simplex_gee-methods
#' @export
model.matrix.simplex_gee <- function(object, model = c("mean", "dispersion"), ...) {
  model <- match.arg(model)
  if (!is.null(object$x)) {
    return(object$x[[model]])
  }
  if (is.null(object$model)) {
    stop("Design matrix not stored. Refit with x = TRUE or model = TRUE.",
         call. = FALSE)
  }
  if (model == "mean") {
    stats::model.matrix(
      object$terms$mean,
      data = object$model,
      contrasts.arg = object$design$contrasts_mean
    )
  } else if (isTRUE(object$design$has_dispersion_formula)) {
    stats::model.matrix(
      object$terms$dispersion,
      data = object$model,
      contrasts.arg = object$design$contrasts_dispersion
    )
  } else {
    matrix(
      1.0,
      nrow = nrow(object$model),
      ncol = 1L,
      dimnames = list(rownames(object$model), "(Intercept)")
    )
  }
}


#' @rdname simplex_gee-methods
#' @export
update.simplex_gee <- function(object, formula., ..., evaluate = TRUE) {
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


#' @rdname simplex_gee-methods
#' @importFrom stats weights
#' @export
weights.simplex_gee <- function(object, ...) {
  if (is.null(object$prior.weights)) return(NULL)
  .simplex_pad(object, object$prior.weights)
}


#' @title Predictions from a Simplex GEE Fit
#'
#' @description
#' Computes marginal predictions from a fitted `"simplex_gee"` model on either
#' the fitting data or `newdata`. Reuses stored `terms` (with `predvars`),
#' `xlevels`, and `contrasts`, evaluating only the submodel(s) requested by
#' `type`.
#'
#' @param object An object of class `"simplex_gee"`.
#' @param newdata Optional `data.frame` of new observations. When `NULL`,
#'   in-sample fitted values are returned (respecting `na.exclude()`).
#' @param type Type of prediction: `"response"` or `"mean"` (marginal mean
#'   \eqn{\mu}), `"dispersion"` (\eqn{\phi}), `"link"` (list of `mean` and
#'   `dispersion` linear predictors), or `"both"` (`data.frame` with columns
#'   `mu` and `phi`).
#' @param ... Additional arguments, currently ignored.
#'
#' @return A numeric vector, list, or `data.frame`, depending on `type`.
#'
#' @seealso [fastsimplexgee()], [predict.simplex_fast()]
#'
#' @examples
#' set.seed(1)
#' M <- 25; ni <- 4; N <- M * ni
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(M), each = ni)),
#'   x1 = rnorm(N)
#' )
#' dat$y <- rsimplex(N, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"), 1.5)
#' fit <- fastsimplexgee(y ~ x1, id = subject, data = dat, corr = "Ind",
#'                       n_threads = 1L)
#' head(predict(fit, newdata = dat[1:5, ], type = "both"))
#'
#' @export
predict.simplex_gee <- function(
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
    link_id <- .normalize_simplex_link(object$link$mean)$id
    disp_spec <- .normalize_disp_link(object$link$dispersion)

    if (!need_mean && !has_disp) {
      phi_const <- .simplex_disp_inv(gamma_est[1L], disp_spec$name)
      return(stats::setNames(rep(as.numeric(phi_const), nrow(newdata)), nms))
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
        .simplex_offset(d$terms_mean, des$frames$mean),
        nrow(X), "mean"
      )
      off_phi <- if (has_disp) {
        .simplex_check_offset(
          .simplex_offset(d$terms_dispersion, des$frames$dispersion),
          nrow(Z), "dispersion"
        )
      } else {
        NULL
      }

      pred <- simplex_predict_cpp(
        theta = c(beta_est, gamma_est),
        X = X,
        Z = Z,
        mean_link = link_id,
        off_mu_ = off_mu,
        off_phi_ = off_phi,
        n_threads = nt,
        disp_link = disp_spec$id
      )
      mu <- stats::setNames(.simplex_expand(as.numeric(pred$mu), des$keep), nms)
      phi <- stats::setNames(.simplex_expand(as.numeric(pred$phi), des$keep), nms)
      eta_mu <- stats::setNames(.simplex_expand(as.numeric(pred$eta_mu), des$keep), nms)
      eta_phi <- stats::setNames(.simplex_expand(as.numeric(pred$eta_phi), des$keep), nms)
    } else if (need_mean) {
      X <- des$matrices$mean[, keep_x, drop = FALSE]
      off_mu <- .simplex_check_offset(
        .simplex_offset(d$terms_mean, des$frames$mean),
        nrow(X), "mean"
      )
      eta_mu_k <- as.numeric(X %*% beta_est)
      if (!is.null(off_mu)) eta_mu_k <- eta_mu_k + off_mu
      mu_k <- simplex_linkinv_cpp(eta_mu_k, mean_link = link_id, n_threads = nt)
      mu <- stats::setNames(.simplex_expand(as.numeric(mu_k), des$keep), nms)
    } else {
      Z <- des$matrices$dispersion[, keep_z, drop = FALSE]
      off_phi <- .simplex_check_offset(
        .simplex_offset(d$terms_dispersion, des$frames$dispersion),
        nrow(Z), "dispersion"
      )
      eta_phi_k <- as.numeric(Z %*% gamma_est)
      if (!is.null(off_phi)) eta_phi_k <- eta_phi_k + off_phi
      phi_k <- .simplex_disp_inv(eta_phi_k, disp_spec$name)
      phi <- stats::setNames(.simplex_expand(as.numeric(phi_k), des$keep), nms)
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


#' @title Print a Simplex GEE Fit
#'
#' @description
#' Compactly displays a fitted `"simplex_gee"` object, including the formula,
#' links, working correlation structure and parameter, cluster and observation
#' counts, QIC/QICu, convergence status, and estimated coefficients.
#'
#' @param x An object of class `"simplex_gee"`.
#' @param digits Integer; number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The object `x`, invisibly.
#'
#' @seealso [fastsimplexgee()], [summary.simplex_gee()]
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(20), each = 4)),
#'   visit = rep(seq_len(4), times = 20),
#'   x1 = rnorm(80)
#' )
#' dat$y <- rsimplex(80, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
#' fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                       corr = "AR1", n_threads = 1L)
#' print(fit)
#'
#' @export
print.simplex_gee <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nFast simplex GEE regression with variable dispersion\n")
  cat("Formula: ")
  print(stats::formula(x$formula), showEnv = FALSE)
  cat("Mean link:", x$link$mean, "| Dispersion link:", x$link$dispersion, "\n")
  cat("Working correlation:", x$corr,
      "| alpha:", formatC(x$alpha, digits = digits, format = "fg"), "\n")
  cat("Observations:", x$nobs, "| Groups:", x$ngrps, "\n")
  cat("QIC:", formatC(x$QIC, digits = digits, format = "fg"),
      "| QICu:", formatC(x$QICu, digits = digits, format = "fg"), "\n")
  cat("Convergence:", x$convergence, "-", x$message, "\n\n")

  cat("Mean coefficients [", x$link$mean, " link]:\n", sep = "")
  print(round(x$coefficients$mean, digits))
  cat("\nDispersion coefficients [", x$link$dispersion, " link]:\n", sep = "")
  print(round(x$coefficients$dispersion, digits))
  invisible(x)
}


#' @title Summarize a Simplex GEE Fit
#'
#' @description
#' Produces a summary of a fitted `"simplex_gee"` object, including coefficient
#' tables with either cluster-robust (Liang--Zeger sandwich) or model-based
#' (naive) standard errors, Wald z-statistics, p-values, working correlation
#' estimates, and Pan (2001) QIC/QICu statistics.
#'
#' @param object An object of class `"simplex_gee"`.
#' @param x An object of class `"summary.simplex_gee"`.
#' @param type Character string selecting standard errors for the summary
#'   tables: `"robust"` (default) or `"naive"`.
#' @param digits Integer; number of significant digits to display.
#' @param ... Additional arguments, currently ignored.
#'
#' @return An object of class `"summary.simplex_gee"`, containing coefficient
#'   tables (`mean` and `dispersion`), quantile residuals, working correlation
#'   metadata (`corr`, `alpha`, `acf`), fit criteria (`QIC`, `QICu`,
#'   `pseudo.r.squared`, `deviance`), cluster/observation counts, and
#'   convergence diagnostics. The `print` method returns `x` invisibly.
#'
#' @seealso [fastsimplexgee()], [print.simplex_gee()]
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(20), each = 4)),
#'   visit = rep(seq_len(4), times = 20),
#'   x1 = rnorm(80)
#' )
#' dat$y <- rsimplex(80, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
#' fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                       corr = "AR1", n_threads = 1L)
#' summary(fit)
#'
#' @export
summary.simplex_gee <- function(object, type = c("robust", "naive"), ...) {
  type <- match.arg(type)
  p <- length(object$coefficients$mean)
  q <- length(object$coefficients$dispersion)
  est <- object$par
  se <- if (type == "robust") object$standard_errors else object$standard_errors_naive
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

  vc_sel <- if (type == "robust") object$vcov else object$vcov_naive

  structure(
    list(
      call = object$call,
      formula = object$formula,
      link = object$link,
      corr = object$corr,
      alpha = object$alpha,
      se_type = type,
      coefficients = list(mean = mean_tab, dispersion = disp_tab),
      quantile.residuals = .simplex_resid_raw(object, "quantile"),
      pseudo.r.squared = object$pseudo.r.squared,
      QIC = object$QIC,
      QICu = object$QICu,
      logLik_ind = object$logLik_ind,
      deviance = stats::deviance(object),
      acf = object$acf,
      nobs = object$nobs,
      ngrps = object$ngrps,
      df = object$df,
      df.residual = object$df.residual,
      vcov_rank = NA_integer_,
      vcov_pseudo = NA,
      vcov_condition = NA_real_,
      n_saturated = object$n_saturated,
      aliased = object$aliased,
      npar = .simplex_n_est(object),
      inference = TRUE,
      no_inference = is.null(vc_sel),
      convergence = object$convergence,
      message = object$message,
      iterations = object$iterations
    ),
    class = "summary.simplex_gee"
  )
}


#' @rdname summary.simplex_gee
#' @export
print.summary.simplex_gee <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    ...) {
  cat("\nCall:\n")
  print(x$call)

  if (!is.null(x$convergence) && x$convergence != 0L) {
    cat("\n*** MODEL DID NOT CONVERGE (code ", x$convergence, ": ", x$message,
        ") -- results below are UNRELIABLE. ***\n", sep = "")
  }

  cat("\nQuantile residuals:\n")
  rq <- stats::quantile(x$quantile.residuals, c(0, 0.25, 0.5, 0.75, 1),
                        names = FALSE, na.rm = TRUE)
  names(rq) <- c("Min", "1Q", "Median", "3Q", "Max")
  print(round(rq, digits + 1L))

  se_label <- if (identical(x$se_type, "naive")) "naive SEs" else "robust sandwich SEs"

  cat("\nCoefficients (mean model with ", x$link$mean, " link; ", se_label, "):\n",
      sep = "")
  stats::printCoefmat(x$coefficients$mean, digits = digits, signif.legend = FALSE)

  cat("\nCoefficients (dispersion model with ", x$link$dispersion, " link; ",
      se_label, "):\n", sep = "")
  stats::printCoefmat(x$coefficients$dispersion, digits = digits)

  cat("\nWorking correlation:", x$corr,
      "| alpha:", formatC(x$alpha, digits = digits, format = "fg"), "\n")
  cat("QIC:", formatC(x$QIC, digits = digits, format = "fg"),
      "| QICu:", formatC(x$QICu, digits = digits, format = "fg"),
      "| Pseudo R-squared:", formatC(x$pseudo.r.squared, digits = digits, format = "fg"),
      "\n")
  cat("Groups:", x$ngrps, "| Observations:", x$nobs,
      "| Iterations:", x$iterations, "\n")
  .simplex_print_diagnostics(x)
  cat("Convergence:", x$convergence, "-", x$message, "\n")
  invisible(x)
}


# Internal: lag data for Panel 5: empirical and working correlation at each lag
# (time gap for CAR1) with the 95% white-noise band 1.96 / sqrt(n_eff).
.simplex_gee_corr_data <- function(x) {
  acf_vals <- as.numeric(x$acf)
  k <- length(acf_vals)
  lags <- attr(x$acf, "lag")
  if (length(lags) != k) lags <- seq_len(k)
  n_eff <- attr(x$acf, "n_eff")
  if (length(n_eff) != k) n_eff <- rep(x$nobs, k)
  alpha <- as.numeric(x$alpha)
  working <- switch(
    x$corr,
    Exc = rep(alpha, k),
    AR1 = alpha^lags,
    CAR1 = exp(x$log_alpha * lags),
    rep(0, k)
  )
  data.frame(
    lag = as.numeric(lags),
    empirical = acf_vals,
    working = working,
    band = stats::qnorm(0.975) / sqrt(as.numeric(n_eff))
  )
}


# Internal: construct Panel 5 (GEE empirical vs working autocorrelation plot).
.simplex_gee_corr_panel <- function(x) {
  base_theme <- ggplot2::theme_bw(base_size = 11)
  .data <- ggplot2::.data
  df_acf <- .simplex_gee_corr_data(x)
  k_lags <- nrow(df_acf)

  if (k_lags == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5,
          label = "No multi-observation clusters for lag ACF"
        ) +
        ggplot2::labs(
          x = "Lag", y = "Autocorrelation",
          title = paste0("Working correlation (", x$corr, ")")
        ) +
        base_theme
    )
  }

  alpha <- as.numeric(x$alpha)
  car1 <- identical(x$corr, "CAR1")
  # Half-width of the band marks drawn around each lag.
  hw <- if (k_lags > 1L) 0.4 * min(diff(df_acf$lag)) else 0.4
  df_acf$lo <- df_acf$lag - hw
  df_acf$hi <- df_acf$lag + hw
  # Working correlation curve; a fine grid of gaps for CAR1.
  curve <- if (car1 && k_lags > 1L) {
    gap <- seq(min(df_acf$lag), max(df_acf$lag), length.out = 100L)
    data.frame(lag = gap, working = exp(x$log_alpha * gap))
  } else {
    df_acf[c("lag", "working")]
  }

  p <- ggplot2::ggplot(df_acf, ggplot2::aes(x = .data$lag)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$lo, xend = .data$hi, y = .data$band,
                   yend = .data$band),
      linetype = 2, colour = "grey50"
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$lo, xend = .data$hi, y = -.data$band,
                   yend = -.data$band),
      linetype = 2, colour = "grey50"
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data$lag, y = 0, yend = .data$empirical),
      colour = "grey30", linewidth = 0.6
    ) +
    ggplot2::geom_point(
      ggplot2::aes(y = .data$empirical),
      size = 2, alpha = 0.85
    ) +
    ggplot2::geom_point(
      ggplot2::aes(y = .data$working),
      colour = "#2c7fb8", shape = 17, size = 2.2
    )
  if (nrow(curve) > 1L) {
    p <- p + ggplot2::geom_line(
      data = curve, ggplot2::aes(y = .data$working),
      colour = "#2c7fb8", linewidth = 0.8
    )
  }
  if (!car1) {
    p <- p + ggplot2::scale_x_continuous(breaks = df_acf$lag)
  }
  p +
    ggplot2::labs(
      x = switch(x$corr, CAR1 = "Time gap", AR1 = "Lag (time units)",
                 "Lag (visits)"),
      y = "Autocorrelation",
      title = paste0(
        "Working correlation (", x$corr, ", alpha = ",
        formatC(alpha, digits = 3, format = "f"), ")"
      )
    ) +
    base_theme
}


#' @title Diagnostic Plots for a Simplex GEE Fit
#'
#' @description
#' Produces diagnostic plots for a fitted `"simplex_gee"` object using
#' \pkg{ggplot2}. Panels 1--4 match [plot.simplex_fast()] using marginal
#' residuals; Panel 5 displays the mean product of the standardized score
#' residuals (`x$acf`, with the pair weights of [fastsimplexgee()]) by lag with
#' the fitted working correlation overlaid. Lags are visit positions for `"Ind"` and `"Exc"`, time
#' units for `"AR1"`, and bins of time gaps for `"CAR1"`, whose working curve is
#' \eqn{\alpha^{\mathrm{gap}}}{alpha^gap}. The dashed marks are
#' \eqn{\pm 1.96/\sqrt{n_k}}, with \eqn{n_k} the number of pairs at lag
#' \eqn{k} (the effective number \eqn{(\sum w_{jk})^2/\sum w_{jk}^2}{(sum
#' w_jk)^2 / sum w_jk^2} under prior weights); they ignore the dependence among pairs of the same cluster.
#'
#' @param x A fitted `"simplex_gee"` object.
#' @param which Non-empty integer vector selecting panels, a subset of `1:5`.
#' @param type Type of residual used in panels 1--3: `"quantile"` (default),
#'   `"deviance"`, `"pearson"`, `"response"`, `"stdPerr"`, `"stdscor"`, or
#'   `"adjvar"`.
#' @param smooth Logical; if `TRUE` (default) adds a LOESS smoother to panels
#'   1 and 3 when feasible.
#' @param ... Additional arguments, currently ignored.
#'
#' @return Invisibly, a single `ggplot` object (one panel), a combined
#'   \pkg{patchwork} object (multiple panels when \pkg{patchwork} is
#'   installed), or a named list of `ggplot` objects.
#'
#' @seealso [fastsimplexgee()], [plot.simplex_fast()]
#'
#' @examples
#' set.seed(1)
#' M <- 30; ni <- 5; N <- M * ni
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(M), each = ni)),
#'   visit = rep(seq_len(ni), times = M),
#'   x1 = rnorm(N)
#' )
#' dat$y <- rsimplex(N, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
#' fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                       corr = "AR1", n_threads = 1L)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   p <- plot(fit, which = c(1, 5))
#' }
#'
#' @export
plot.simplex_gee <- function(
    x,
    which = 1:5,
    type = c("quantile", "deviance", "pearson", "response",
             "stdPerr", "stdscor", "adjvar"),
    smooth = TRUE,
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

  mu <- as.numeric(x$fitted.values)
  res <- as.numeric(.simplex_resid_raw(x, type))
  y <- .simplex_response(x)
  n <- length(res)
  fin <- is.finite(res)
  can_smooth <- isTRUE(smooth) && n >= 10L && length(unique(mu[fin])) >= 4L
  res_label <- paste0(
    toupper(substring(type, 1L, 1L)), substring(type, 2L), " residuals"
  )
  df <- data.frame(
    fitted = mu,
    response = y,
    resid = res,
    root_abs = sqrt(abs(res))
  )
  add_smooth <- function(p) {
    if (can_smooth) {
      p <- p + ggplot2::geom_smooth(
        method = "loess", formula = y ~ x, se = FALSE,
        colour = "#2c7fb8", linewidth = 0.6
      )
    }
    p
  }
  base_theme <- ggplot2::theme_bw(base_size = 11)
  .data <- ggplot2::.data

  build_panel <- function(id) {
    if (id == 1L) {
      add_smooth(
        ggplot2::ggplot(df, ggplot2::aes(x = .data$fitted, y = .data$resid)) +
          ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
          ggplot2::geom_point(alpha = 0.5)
      ) +
        ggplot2::labs(
          x = expression(hat(mu)), y = res_label, title = "Residuals vs fitted"
        ) +
        base_theme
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
            colour = "grey40", linetype = 2
          )
        }
      }
      p +
        ggplot2::geom_point(alpha = 0.5) +
        ggplot2::labs(
          x = "Theoretical quantiles", y = "Sample quantiles", title = "Normal Q-Q"
        ) +
        base_theme
    } else if (id == 3L) {
      add_smooth(
        ggplot2::ggplot(df, ggplot2::aes(x = .data$fitted, y = .data$root_abs)) +
          ggplot2::geom_point(alpha = 0.5)
      ) +
        ggplot2::labs(
          x = expression(hat(mu)),
          y = expression(sqrt(abs(residuals))),
          title = "Scale-Location"
        ) +
        base_theme
    } else if (id == 4L) {
      ggplot2::ggplot(df, ggplot2::aes(x = .data$fitted, y = .data$response)) +
        ggplot2::geom_abline(
          slope = 1, intercept = 0, colour = "grey40", linetype = 2
        ) +
        ggplot2::geom_point(alpha = 0.5) +
        ggplot2::labs(
          x = expression(hat(mu)), y = "Observed response",
          title = "Observed vs fitted"
        ) +
        base_theme
    } else {
      .simplex_gee_corr_panel(x)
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


#' @title Tidying Methods for Simplex GEE Fits
#'
#' @description
#' Implements the `tidy()`, `glance()`, and `augment()` generics from
#' \pkg{generics} (and \pkg{broom}) for objects of class `"simplex_gee"`
#' produced by [fastsimplexgee()]. Methods are registered lazily via delayed S3
#' dispatch so no hard runtime dependency on \pkg{generics} or \pkg{broom} is
#' required.
#'
#' @param x A fitted `"simplex_gee"` object.
#' @param conf.int Logical; if `TRUE`, include Wald confidence intervals
#'   `conf.low` and `conf.high`.
#' @param conf.level Numeric confidence level strictly between `0` and `1`
#'   (default `0.95`).
#' @param exponentiate Logical; if `TRUE`, exponentiate parameter estimates
#'   (and confidence bounds when `conf.int = TRUE`).
#' @param se.type Character string selecting standard errors for `tidy()`:
#'   `"robust"` (default) or `"naive"`.
#' @param data Optional base `data.frame` for `augment()` when `newdata` is
#'   `NULL`. Defaults to `model.frame(x)`.
#' @param newdata Optional `data.frame` of new observations for `augment()`.
#' @param type.predict Character string controlling `.fitted` in `augment()`:
#'   `"response"` (default), `"mean"`, `"dispersion"`, or `"link"`.
#' @param type.residuals Character string controlling `.resid` in `augment()`:
#'   `"quantile"` (default), `"response"`, `"pearson"`, `"deviance"`,
#'   `"stdPerr"`, `"stdscor"`, or `"adjvar"`.
#' @param ... Additional arguments, currently ignored.
#'
#' @return A `data.frame` containing coefficient summaries (`tidy`), a one-row
#'   model summary (`glance`), or observation-level augmented data (`augment`).
#'
#' @seealso [fastsimplexgee()], [summary.simplex_gee()]
#'
#' @examples
#' if (requireNamespace("generics", quietly = TRUE)) {
#'   set.seed(1)
#'   dat <- data.frame(
#'     subject = factor(rep(seq_len(20), each = 4)),
#'     visit = rep(seq_len(4), times = 20),
#'     x1 = rnorm(80)
#'   )
#'   dat$y <- rsimplex(80, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
#'   fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                         corr = "AR1", n_threads = 1L)
#'   generics::tidy(fit, conf.int = TRUE)
#'   generics::glance(fit)
#'   head(generics::augment(fit))
#' }
#'
#' @name simplex_gee-tidiers
#' @rdname simplex_gee-tidiers
#' @method tidy simplex_gee
#' @rawNamespace S3method(generics::tidy, simplex_gee)
tidy.simplex_gee <- function(
    x,
    conf.int = FALSE,
    conf.level = 0.95,
    exponentiate = FALSE,
    se.type = c("robust", "naive"),
    ...) {
  se.type <- match.arg(se.type)
  .simplex_check_tidy_args(conf.int, conf.level, exponentiate)

  p <- length(x$coefficients$mean)
  q <- length(x$coefficients$dispersion)
  est <- as.numeric(x$par)
  se <- as.numeric(
    if (se.type == "robust") x$standard_errors else x$standard_errors_naive
  )
  stat <- est / se
  pval <- 2 * stats::pnorm(abs(stat), lower.tail = FALSE)

  out <- data.frame(
    component = c(rep("mean", p), rep("dispersion", q)),
    term = c(names(x$coefficients$mean), names(x$coefficients$dispersion)),
    estimate = est,
    std.error = se,
    statistic = stat,
    p.value = pval,
    stringsAsFactors = FALSE
  )

  if (isTRUE(conf.int)) {
    vc_sel <- if (se.type == "robust") x$vcov else x$vcov_naive
    if (!is.null(vc_sel)) {
      ci <- stats::confint(x, level = conf.level, type = se.type)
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


#' @rdname simplex_gee-tidiers
#' @method glance simplex_gee
#' @rawNamespace S3method(generics::glance, simplex_gee)
glance.simplex_gee <- function(x, ...) {
  data.frame(
    corr = as.character(x$corr),
    alpha = as.numeric(x$alpha),
    pseudo.r.squared = if (is.null(x$pseudo.r.squared)) NA_real_
                       else as.numeric(x$pseudo.r.squared),
    QIC = as.numeric(x$QIC),
    QICu = as.numeric(x$QICu),
    deviance = as.numeric(stats::deviance(x)),
    df.residual = as.integer(x$df.residual),
    nobs = as.integer(stats::nobs(x)),
    ngrps = as.integer(x$ngrps),
    stringsAsFactors = FALSE
  )
}


#' @rdname simplex_gee-tidiers
#' @method augment simplex_gee
#' @rawNamespace S3method(generics::augment, simplex_gee)
augment.simplex_gee <- function(
    x,
    data = NULL,
    newdata = NULL,
    type.predict = c("response", "mean", "dispersion", "link"),
    type.residuals = c("quantile", "response", "pearson", "deviance",
                       "stdPerr", "stdscor", "adjvar"),
    ...) {
  type.predict <- match.arg(type.predict)
  type.residuals <- match.arg(type.residuals)

  if (!is.null(newdata)) {
    out <- as.data.frame(newdata)
    if (type.predict %in% c("response", "mean")) {
      out$.fitted <- as.numeric(
        stats::predict(x, newdata = newdata, type = type.predict)
      )
      disp_pred <- tryCatch(
        as.numeric(stats::predict(x, newdata = newdata, type = "dispersion")),
        error = function(e) NULL
      )
      if (!is.null(disp_pred)) {
        out$.fitted.dispersion <- disp_pred
      }
    } else if (type.predict == "dispersion") {
      out$.fitted <- as.numeric(
        stats::predict(x, newdata = newdata, type = "dispersion")
      )
    } else {
      lp <- stats::predict(x, newdata = newdata, type = "link")
      out$.fitted <- as.numeric(lp$mean)
    }
    return(out)
  }

  disp_pad <- stats::fitted(x, model = "dispersion")
  n_pad <- length(disp_pad)
  out <- .simplex_augment_base(x, data = data, n_pad = n_pad)
  n_out <- nrow(out)

  fit_pad <- if (type.predict == "link") {
    stats::predict(x, type = "link")$mean
  } else {
    stats::predict(x, type = type.predict)
  }
  res_pad <- stats::residuals(x, type = type.residuals)

  out$.fitted <- .simplex_augment_align(fit_pad, x, n_out, n_pad)
  out$.fitted.dispersion <- .simplex_augment_align(disp_pad, x, n_out, n_pad)
  out$.resid <- .simplex_augment_align(res_pad, x, n_out, n_pad)
  out
}
