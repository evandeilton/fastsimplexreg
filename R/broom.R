# broom.R
# Tidying methods (tidy, glance, augment) for "simplex_fast" and
# "simplex_fast_mixed" fits, registered via delayed S3 dispatch against
# generics::tidy(), generics::glance() and generics::augment() so that both
# generics and broom work seamlessly without a hard Imports dependency.

# Internal: validate conf.int, conf.level and exponentiate scalars for tidy().
.simplex_check_tidy_args <- function(conf.int, conf.level, exponentiate) {
  if (!is.logical(conf.int) || length(conf.int) != 1L || is.na(conf.int)) {
    stop("'conf.int' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }
  if (!is.logical(exponentiate) || length(exponentiate) != 1L ||
      is.na(exponentiate)) {
    stop("'exponentiate' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }
  if (isTRUE(conf.int)) {
    if (!is.numeric(conf.level) || length(conf.level) != 1L ||
        !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
      stop("'conf.level' must be a single number strictly between 0 and 1.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}


# Internal: resolve the base data frame for augment() when newdata is NULL,
# checking row alignment against padded (na.exclude) or fitted (nobs) lengths.
.simplex_augment_base <- function(x, data, n_pad) {
  # Rows of the fit, including zero-weight observations not counted by nobs().
  n_obs <- length(x$fitted.values)
  if (is.null(data)) {
    if (is.null(x$model)) {
      stop("Model frame not stored. Supply 'data' or refit with model = TRUE.",
           call. = FALSE)
    }
    out <- as.data.frame(stats::model.frame(x))
  } else {
    out <- .simplex_check_data(data)
    n_data <- nrow(out)
    if (n_data != n_pad && n_data != n_obs) {
      if (n_pad != n_obs) {
        stop("'data' has ", n_data, " rows, but the model expects ", n_obs,
             " (complete cases) or ", n_pad, " (including excluded rows).",
             call. = FALSE)
      }
      stop("'data' has ", n_data, " rows, but the model was fitted to ",
           n_obs, " observations.", call. = FALSE)
    }
  }
  out
}


# Internal: align a padded per-observation vector to `n_out` rows (either the
# na.exclude-padded length or the complete-case length nobs(x)).
.simplex_augment_align <- function(vec, x, n_out, n_pad) {
  if (n_out == n_pad) return(as.numeric(vec))
  na_act <- x$na.action
  if (inherits(na_act, "exclude") && length(na_act) > 0L) {
    return(as.numeric(vec[-as.integer(na_act)]))
  }
  as.numeric(vec)
}


#' Tidying Methods for Simplex Regression Fits
#'
#' @description
#' Implements the `tidy()`, `glance()` and `augment()` generics from the
#' \pkg{generics} (and \pkg{broom}) package for objects of class
#' `"simplex_fast"` produced by [fastsimplexreg()] and `"simplex_fast_mixed"`
#' produced by [fastsimplexregmixed()]. Methods are registered lazily via
#' delayed S3 registration so no hard runtime dependency on \pkg{generics} or
#' \pkg{broom} is required.
#'
#' \describe{
#'   \item{`tidy`}{Returns a `data.frame` summarizing estimated parameters,
#'     standard errors, Wald z-statistics, p-values and optional Wald
#'     confidence intervals. For `"simplex_fast"`, columns are `component`
#'     (`"mean"` or `"dispersion"`), `term`, `estimate`, `std.error`,
#'     `statistic` and `p.value` (plus `conf.low` and `conf.high` when
#'     `conf.int = TRUE`). For `"simplex_fast_mixed"`, columns `effect`
#'     (`"fixed"` or `"ran_pars"`) and `group` are included; random-effect
#'     standard deviations (`sd__*`) and correlations (`cor__*`) are extracted
#'     when `"ran_pars"` is included in `effects`.}
#'   \item{`glance`}{Returns a one-row `data.frame` of model-level fit
#'     statistics: `pseudo.r.squared`, `logLik`, `AIC`, `BIC`, `deviance`,
#'     `df.residual` and `nobs` (plus `ngrps` and `nAGQ` for mixed models).}
#'   \item{`augment`}{Returns a `data.frame` combining observation-level data
#'     with fitted values (`.fitted` and `.fitted.dispersion`) and, when
#'     `newdata` is `NULL`, residuals (`.resid`) and (for `"simplex_fast"`)
#'     leverages (`.hat`) and Cook's distances (`.cooksd`).}
#' }
#'
#' @param x A fitted `"simplex_fast"` or `"simplex_fast_mixed"` object.
#' @param conf.int Logical; if `TRUE`, include Wald confidence interval columns
#'   `conf.low` and `conf.high`. When the covariance matrix is unavailable
#'   (e.g., `inference = FALSE`), interval bounds are returned as `NA`.
#' @param conf.level Numeric confidence level strictly between `0` and `1`
#'   (default `0.95`), used when `conf.int = TRUE`.
#' @param exponentiate Logical; if `TRUE`, exponentiate fixed-effect parameter
#'   estimates (and confidence bounds when `conf.int = TRUE`). For mixed
#'   models, random-effect standard deviations and correlations are never
#'   exponentiated.
#' @param effects Character vector specifying which components to include for
#'   `"simplex_fast_mixed"` fits: `"fixed"`, `"ran_pars"`, or both (default).
#' @param data Optional `data.frame` used as the base table in `augment()` when
#'   `newdata` is `NULL`. Defaults to `model.frame(x)`. It must have one row
#'   per fitted observation, including those with zero weight (which `nobs(x)`
#'   does not count), or the `na.exclude`-padded length.
#' @param newdata Optional `data.frame` of new observations for prediction in
#'   `augment()`. When supplied, residual and diagnostic columns are omitted.
#' @param type.predict Character string passed to `predict()` controlling the
#'   scale of `.fitted`: `"response"` (default), `"mean"`, `"dispersion"`,
#'   `"link"` (using the mean linear predictor), or `"marginal"` (for
#'   `"simplex_fast_mixed"` fits).
#' @param type.residuals Character string passed to `residuals()` controlling
#'   the `.resid` column: `"quantile"` (default), `"response"`, `"pearson"`,
#'   `"deviance"`, `"stdPerr"`, `"stdscor"` or `"adjvar"`.
#' @param re.form For `augment.simplex_fast_mixed()`, controls random effects
#'   in predictions; forwarded to [predict.simplex_fast_mixed()] (`NULL` for
#'   conditional predictions, `NA`/`~0`/`~-1` for population-level
#'   predictions).
#' @param ... Additional arguments, currently ignored.
#'
#' @return A `data.frame` containing coefficient summaries (`tidy`), a one-row
#'   model summary (`glance`), or observation-level augmented data (`augment`).
#'
#' @seealso [fastsimplexreg()], [fastsimplexregmixed()],
#'   [summary.simplex_fast()], [summary.simplex_fast_mixed()]
#'
#' @examples
#' if (requireNamespace("generics", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 200
#'   dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
#'   mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
#'   dat$y <- rsimplex(n, mu, exp(-0.4 + 0.3 * dat$z1))
#'   fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
#'   generics::tidy(fit, conf.int = TRUE)
#'   generics::glance(fit)
#'   head(generics::augment(fit))
#' }
#'
#' @name simplex_fast-tidiers
#' @rdname simplex_fast-tidiers
#' @method tidy simplex_fast
#' @rawNamespace S3method(generics::tidy, simplex_fast)
tidy.simplex_fast <- function(
    x,
    conf.int = FALSE,
    conf.level = 0.95,
    exponentiate = FALSE,
    ...) {
  .simplex_check_tidy_args(conf.int, conf.level, exponentiate)

  p <- length(x$coefficients$mean)
  q <- length(x$coefficients$dispersion)
  est <- as.numeric(x$par)
  se <- as.numeric(x$standard_errors)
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


#' @rdname simplex_fast-tidiers
#' @method glance simplex_fast
#' @rawNamespace S3method(generics::glance, simplex_fast)
glance.simplex_fast <- function(x, ...) {
  .simplex_reml_ic_warning(x, "glance() AIC/BIC")
  data.frame(
    pseudo.r.squared = if (is.null(x$pseudo.r.squared)) NA_real_
                       else as.numeric(x$pseudo.r.squared),
    logLik = as.numeric(stats::logLik(x)),
    AIC = as.numeric(x$AIC),
    BIC = as.numeric(x$BIC),
    deviance = as.numeric(stats::deviance(x)),
    df.residual = as.integer(x$df.residual),
    nobs = as.integer(stats::nobs(x)),
    stringsAsFactors = FALSE
  )
}


#' @rdname simplex_fast-tidiers
#' @method augment simplex_fast
#' @rawNamespace S3method(generics::augment, simplex_fast)
augment.simplex_fast <- function(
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
  hat_pad <- tryCatch(stats::hatvalues(x), error = function(e) rep(NA_real_, n_pad))
  cd_pad <- tryCatch(stats::cooks.distance(x), error = function(e) rep(NA_real_, n_pad))

  out$.fitted <- .simplex_augment_align(fit_pad, x, n_out, n_pad)
  out$.fitted.dispersion <- .simplex_augment_align(disp_pad, x, n_out, n_pad)
  out$.resid <- .simplex_augment_align(res_pad, x, n_out, n_pad)
  out$.hat <- .simplex_augment_align(hat_pad, x, n_out, n_pad)
  out$.cooksd <- .simplex_augment_align(cd_pad, x, n_out, n_pad)
  out
}


#' @rdname simplex_fast-tidiers
#' @method tidy simplex_fast_mixed
#' @rawNamespace S3method(generics::tidy, simplex_fast_mixed)
tidy.simplex_fast_mixed <- function(
    x,
    effects = c("fixed", "ran_pars"),
    conf.int = FALSE,
    conf.level = 0.95,
    exponentiate = FALSE,
    ...) {
  effects <- unique(match.arg(effects, several.ok = TRUE))
  .simplex_check_tidy_args(conf.int, conf.level, exponentiate)

  rows <- list()

  for (eff in effects) {
    if (eff == "fixed") {
      p <- length(x$coefficients$mean)
      r <- length(x$coefficients$dispersion)
      n_fix <- p + r
      est <- as.numeric(x$par[seq_len(n_fix)])
      se <- as.numeric(x$standard_errors[seq_len(n_fix)])
      stat <- est / se
      pval <- 2 * stats::pnorm(abs(stat), lower.tail = FALSE)

      df_fix <- data.frame(
        effect = rep("fixed", n_fix),
        component = c(rep("mean", p), rep("dispersion", r)),
        group = rep(NA_character_, n_fix),
        term = c(names(x$coefficients$mean), names(x$coefficients$dispersion)),
        estimate = est,
        std.error = se,
        statistic = stat,
        p.value = pval,
        stringsAsFactors = FALSE
      )

      if (isTRUE(conf.int)) {
        if (!is.null(x$vcov)) {
          ci <- stats::confint(x, parm = seq_len(n_fix), level = conf.level)
          df_fix$conf.low <- as.numeric(ci[, 1L])
          df_fix$conf.high <- as.numeric(ci[, 2L])
        } else {
          df_fix$conf.low <- rep(NA_real_, n_fix)
          df_fix$conf.high <- rep(NA_real_, n_fix)
        }
      }

      if (isTRUE(exponentiate)) {
        df_fix$estimate <- exp(df_fix$estimate)
        if (isTRUE(conf.int)) {
          df_fix$conf.low <- exp(df_fix$conf.low)
          df_fix$conf.high <- exp(df_fix$conf.high)
        }
      }
      rows[[eff]] <- df_fix
    } else if (eff == "ran_pars") {
      Sigma <- x$Sigma
      q <- nrow(Sigma)
      re_names <- colnames(Sigma)
      if (is.null(re_names)) re_names <- paste0("re", seq_len(q))

      re_terms <- paste0("sd__", re_names)
      re_est <- as.numeric(sqrt(diag(Sigma)))
      if (q > 1L) {
        corr <- suppressWarnings(stats::cov2cor(Sigma))
        for (j in seq_len(q - 1L)) {
          for (i in seq.int(j + 1L, q)) {
            re_terms <- c(re_terms, paste0("cor__", re_names[j], ".", re_names[i]))
            re_est <- c(re_est, as.numeric(corr[i, j]))
          }
        }
      }

      n_re <- length(re_terms)
      grp <- if (is.null(x$group_name)) NA_character_ else as.character(x$group_name)
      df_re <- data.frame(
        effect = rep("ran_pars", n_re),
        component = rep("random", n_re),
        group = rep(grp, n_re),
        term = re_terms,
        estimate = re_est,
        std.error = rep(NA_real_, n_re),
        statistic = rep(NA_real_, n_re),
        p.value = rep(NA_real_, n_re),
        stringsAsFactors = FALSE
      )
      if (isTRUE(conf.int)) {
        df_re$conf.low <- rep(NA_real_, n_re)
        df_re$conf.high <- rep(NA_real_, n_re)
      }
      rows[[eff]] <- df_re
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' @rdname simplex_fast-tidiers
#' @method glance simplex_fast_mixed
#' @rawNamespace S3method(generics::glance, simplex_fast_mixed)
glance.simplex_fast_mixed <- function(x, ...) {
  .simplex_reml_ic_warning(x, "glance() AIC/BIC")
  data.frame(
    pseudo.r.squared = if (is.null(x$pseudo.r.squared)) NA_real_
                       else as.numeric(x$pseudo.r.squared),
    logLik = as.numeric(stats::logLik(x)),
    AIC = as.numeric(x$AIC),
    BIC = as.numeric(x$BIC),
    deviance = as.numeric(stats::deviance(x)),
    df.residual = as.integer(x$df.residual),
    nobs = as.integer(stats::nobs(x)),
    ngrps = as.integer(x$ngrps),
    nAGQ = as.integer(x$nAGQ),
    stringsAsFactors = FALSE
  )
}


#' @rdname simplex_fast-tidiers
#' @method augment simplex_fast_mixed
#' @rawNamespace S3method(generics::augment, simplex_fast_mixed)
augment.simplex_fast_mixed <- function(
    x,
    data = NULL,
    newdata = NULL,
    type.predict = c("response", "mean", "marginal", "dispersion", "link"),
    type.residuals = c("quantile", "response", "pearson", "deviance",
                       "stdPerr", "stdscor", "adjvar"),
    re.form = NULL,
    ...) {
  type.predict <- match.arg(type.predict)
  type.residuals <- match.arg(type.residuals)

  if (!is.null(newdata)) {
    out <- as.data.frame(newdata)
    if (type.predict %in% c("response", "mean", "marginal")) {
      out$.fitted <- as.numeric(
        stats::predict(x, newdata = newdata, type = type.predict,
                       re.form = re.form)
      )
      disp_pred <- tryCatch(
        as.numeric(stats::predict(x, newdata = newdata, type = "dispersion",
                                  re.form = re.form)),
        error = function(e) NULL
      )
      if (!is.null(disp_pred)) {
        out$.fitted.dispersion <- disp_pred
      }
    } else if (type.predict == "dispersion") {
      out$.fitted <- as.numeric(
        stats::predict(x, newdata = newdata, type = "dispersion",
                       re.form = re.form)
      )
    } else {
      lp <- stats::predict(x, newdata = newdata, type = "link",
                           re.form = re.form)
      out$.fitted <- as.numeric(lp$mean)
    }
    return(out)
  }

  disp_pad <- stats::fitted(x, model = "dispersion")
  n_pad <- length(disp_pad)
  out <- .simplex_augment_base(x, data = data, n_pad = n_pad)
  n_out <- nrow(out)

  fit_pad <- if (type.predict == "link") {
    stats::predict(x, type = "link", re.form = re.form)$mean
  } else {
    stats::predict(x, type = type.predict, re.form = re.form)
  }
  res_pad <- stats::residuals(x, type = type.residuals)

  out$.fitted <- .simplex_augment_align(fit_pad, x, n_out, n_pad)
  out$.fitted.dispersion <- .simplex_augment_align(disp_pad, x, n_out, n_pad)
  out$.resid <- .simplex_augment_align(res_pad, x, n_out, n_pad)
  out
}
