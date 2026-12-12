# gee.R
# R interface for longitudinal score-based simplex GEE regression with variable
# dispersion (Song & Tan, 2000; Song, Qiu & Tan, 2004; Zhang, Qiu & Shi, 2016).

# Internal working-correlation registry shared with src/simplex_gee.cpp:
# Ind = 1, Exc = 2, AR1 = 3, CAR1 = 4.
.simplex_gee_corrs <- c(Ind = 1L, Exc = 2L, AR1 = 3L, CAR1 = 4L)


# Internal: evaluate a column expression (bare symbol, expression, vector, or
# single column name string) inside `data` first and then `envir`, verifying
# alignment with `nrow(data)`.
.simplex_eval_col <- function(expr, data, envir, arg_name, required = FALSE) {
  if (is.null(expr)) {
    if (required) stop("'", arg_name, "' must be supplied.", call. = FALSE)
    return(NULL)
  }
  val <- eval(expr, data, envir)
  if (is.null(val)) {
    if (required) stop("'", arg_name, "' must not be NULL.", call. = FALSE)
    return(NULL)
  }
  if (is.character(val) && length(val) == 1L && nrow(data) != 1L &&
      val %in% names(data)) {
    val <- data[[val]]
  }
  if (length(val) != nrow(data)) {
    stop("'", arg_name, "' must have length nrow(data) (", nrow(data),
         "), not ", length(val), ".", call. = FALSE)
  }
  val
}


# Internal: invoke stats::model.frame() with optional synchronized extra columns
# (such as cluster id, observation time, and prior weights) so that subsetting
# and na.action drop/track identical rows across all model parts.
.simplex_extra_model_frame <- function(fml, data, subset = NULL,
                                       na.action = stats::na.omit,
                                       id = NULL, time = NULL,
                                       weights = NULL) {
  mf_call <- call(
    "model.frame",
    formula = fml,
    data = data,
    na.action = na.action,
    drop.unused.levels = TRUE
  )
  if (!is.null(subset)) mf_call$subset <- subset
  if (!is.null(id)) mf_call$id <- id
  if (!is.null(time)) mf_call$time <- time
  if (!is.null(weights)) mf_call$weights <- weights
  eval(mf_call, envir = asNamespace("stats"))
}


# Internal: assemble aligned response, mean/dispersion designs, offsets,
# cluster id, observation time, and weights for fastsimplexgee().
.build_simplex_gee_matrices <- function(formula, data, id_val, id_name,
                                        time_val = NULL, weights_val = NULL,
                                        corr = "Ind", subset = NULL,
                                        na.action = stats::na.omit) {
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required. Install it with install.packages('Formula').",
         call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula such as y ~ x1 + x2 | z1 + z2.",
         call. = FALSE)
  }

  fml <- Formula::Formula(formula)
  dims <- length(fml)
  if (dims[1L] != 1L) {
    stop("The model must contain exactly one response component.", call. = FALSE)
  }
  if (dims[2L] < 1L || dims[2L] > 2L) {
    stop("Use one or two RHS components: y ~ mean_terms | dispersion_terms.",
         call. = FALSE)
  }
  has_disp <- dims[2L] == 2L

  mf <- .simplex_extra_model_frame(
    fml = fml,
    data = data,
    subset = subset,
    na.action = na.action,
    id = id_val,
    time = time_val,
    weights = weights_val
  )
  if (nrow(mf) == 0L) {
    stop("0 (non-NA) cases.", call. = FALSE)
  }

  response <- Formula::model.part(fml, data = mf, lhs = 1L, drop = TRUE)
  X <- stats::model.matrix(fml, data = mf, rhs = 1L)

  mf_terms <- stats::terms(mf)
  terms_mean <- .simplex_attach_predvars(stats::terms(fml, rhs = 1L), mf_terms)

  if (has_disp) {
    Z <- stats::model.matrix(fml, data = mf, rhs = 2L)
    terms_dispersion <- .simplex_attach_predvars(
      stats::terms(fml, rhs = 2L), mf_terms
    )
  } else {
    Z <- matrix(
      1.0,
      nrow = nrow(X),
      ncol = 1L,
      dimnames = list(rownames(X), "(Intercept)")
    )
    terms_dispersion <- stats::terms(~ 1)
  }

  id_mf <- mf[["(id)"]]
  time_mf <- if (!is.null(time_val)) mf[["(time)"]] else NULL
  w_mf <- if (!is.null(weights_val)) mf[["(weights)"]] else NULL

  if (anyNA(X) || anyNA(Z) || anyNA(id_mf) ||
      (!is.null(time_mf) && anyNA(time_mf)) ||
      (!is.null(w_mf) && anyNA(w_mf))) {
    stop("Missing values in predictors, cluster id, time, or weights are not ",
         "supported; use na.omit or na.exclude.", call. = FALSE)
  }

  if (!is.numeric(response)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  response <- as.numeric(response)
  if (any(!is.finite(response)) || any(response <= 0 | response >= 1)) {
    stop("All response values must be finite and strictly inside (0, 1).",
         call. = FALSE)
  }

  storage.mode(X) <- "double"
  storage.mode(Z) <- "double"
  n_obs <- nrow(X)

  weights_clean <- .simplex_check_weights(w_mf, n_obs)
  offset_mu <- .simplex_check_offset(.simplex_offset(terms_mean, mf),
                                     n_obs, "mean")
  offset_phi <- .simplex_check_offset(.simplex_offset(terms_dispersion, mf),
                                      n_obs, "dispersion")

  group <- droplevels(as.factor(id_mf))
  J <- nlevels(group)
  if (J < 2L) {
    stop("The cluster identifier '", id_name, "' has ", J,
         " level(s). GEE estimation requires at least 2 clusters.",
         call. = FALSE)
  }
  gi <- as.integer(group)

  if (is.null(time_mf)) {
    if (corr == "CAR1") {
      stop("'time' must be supplied as a finite numeric variable when ",
           "corr = \"CAR1\".", call. = FALSE)
    }
    time_clean <- as.numeric(stats::ave(seq_len(n_obs), gi, FUN = seq_along))
  } else {
    if (!is.numeric(time_mf)) {
      stop("'time' must be numeric.", call. = FALSE)
    }
    time_clean <- as.numeric(time_mf)
    if (any(!is.finite(time_clean))) {
      stop("'time' must contain only finite values.", call. = FALSE)
    }
  }

  list(
    formula = fml,
    model = mf,
    y = response,
    X = X,
    Z = Z,
    group = group,
    gi = gi,
    id_name = id_name,
    time = time_clean,
    weights = weights_clean,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    terms_mean = terms_mean,
    terms_dispersion = terms_dispersion,
    xlevels_mean = stats::.getXlevels(terms_mean, mf),
    xlevels_dispersion = if (has_disp) {
      stats::.getXlevels(terms_dispersion, mf)
    } else {
      list()
    },
    contrasts_mean = attr(X, "contrasts"),
    contrasts_dispersion = attr(Z, "contrasts"),
    has_dispersion_formula = has_disp
  )
}


# Internal: validate and return observation times of rows ordered by
# (cluster, time). AR1 counts lags in integer time units; AR1 and CAR1 need
# distinct times within each cluster.
.simplex_gee_time <- function(time, gi, corr, supplied) {
  if (!corr %in% c("AR1", "CAR1")) return(time)
  if (corr == "AR1" && supplied) {
    tr <- round(time)
    if (any(abs(time - tr) > 1e-8 * pmax(1, abs(time)))) {
      stop("corr = \"AR1\" counts lags in integer time units, but 'time' has ",
           "non-integer values. Recode 'time' as visit numbers or use ",
           "corr = \"CAR1\".", call. = FALSE)
    }
    time <- tr
  }
  n <- length(time)
  if (n < 2L) return(time)
  gap <- time[-1L] - time[-n]
  within <- gi[-1L] == gi[-n]
  # For CAR1, gaps at rounding level relative to the largest within-cluster gap
  # count as ties: they cannot be told apart from equal times.
  tie_tol <- if (corr == "CAR1" && any(within)) {
    sqrt(.Machine$double.eps) * max(gap[within])
  } else {
    0
  }
  if (any(within & gap <= tie_tol)) {
    stop("Tied (or numerically coincident) observation times within a cluster ",
         "are not allowed with corr = \"", corr, "\".", call. = FALSE)
  }
  time
}


# Internal: warn when the estimate of alpha is on the boundary of its range, is
# not representable in the unit of `time`, or cannot be estimated.
.simplex_gee_alpha_warn <- function(corr, boundary, alpha, log_alpha, max_size) {
  if (corr == "Ind") return(invisible(NULL))
  if (max_size < 2L) {
    warning("alpha is not estimable: no cluster has two or more observations. ",
            "The fit uses alpha = 0.", call. = FALSE)
  } else if (boundary > 0L) {
    warning("alpha is at the upper limit of its range (correlation 1 within ",
            "clusters) for corr = \"", corr, "\"; standard errors may be ",
            "unreliable.", call. = FALSE)
  } else if (boundary < 0L && corr == "Exc") {
    warning("alpha is at the lower limit -1/(max n_i - 1) = ",
            format(-1 / (max_size - 1), digits = 3), " that keeps the ",
            "exchangeable correlation matrix positive definite; standard ",
            "errors may be unreliable.", call. = FALSE)
  } else if (boundary < 0L && alpha < 0) {
    warning("alpha is at the lower limit -1 of its range for corr = \"AR1\"; ",
            "standard errors may be unreliable.", call. = FALSE)
  } else if (boundary < 0L) {
    warning("The estimate of alpha for corr = \"", corr, "\" is on the ",
            "boundary alpha = 0: the residuals show no positive correlation ",
            "that decays with time. The fit equals working independence.",
            call. = FALSE)
  } else if (corr == "CAR1" && alpha == 0) {
    warning("The correlation over one unit of 'time' is too small to be ",
            "represented, so alpha prints as 0. The fit is valid; see ",
            "'log_alpha' or use a finer time unit.", call. = FALSE)
  } else if (corr == "CAR1" && alpha == 1) {
    warning("The correlation over one unit of 'time' rounds to 1. The fit is ",
            "valid; see 'log_alpha' or use a coarser time unit.", call. = FALSE)
  }
  invisible(NULL)
}


# Internal: empirical correlation of the standardized score residuals by lag:
# mean of r_j r_k with pair weights sqrt(w_j w_k), the products to which alpha is
# fitted. Lags are visit positions for Ind and Exc, integer time lags for AR1,
# and equal-count bins of time gaps for CAR1. Attributes: "lag" (lag or mean
# gap), "n_pairs" (pairs per lag), "n_eff" (sum(w_jk)^2 / sum(w_jk^2)).
.simplex_gee_acf <- function(r, gi, time, corr, max_lag = 10L, weights = NULL) {
  n <- length(r)
  empty <- structure(numeric(0), lag = numeric(0), n_pairs = integer(0),
                     n_eff = numeric(0))
  if (n < 2L || !all(is.finite(r))) return(empty)
  sw <- if (is.null(weights)) rep(1, n) else sqrt(weights)
  a <- sw * r

  # Pairs up to `max_lag` positions apart cover every integer lag <= max_lag.
  prod_l <- list()
  wt_l <- list()
  lag_l <- list()
  for (s in seq_len(min(max_lag, n - 1L))) {
    j <- seq_len(n - s)
    same <- gi[j] == gi[j + s]
    if (!any(same)) break
    j <- j[same]
    prod_l[[s]] <- a[j] * a[j + s]
    wt_l[[s]] <- sw[j] * sw[j + s]
    lag_l[[s]] <- if (corr %in% c("AR1", "CAR1")) time[j + s] - time[j] else
      rep.int(s, length(j))
  }
  prd <- unlist(prod_l)
  wt <- unlist(wt_l)
  lag <- unlist(lag_l)
  if (length(prd) == 0L) return(empty)

  if (corr == "CAR1") {
    n_bins <- min(max_lag, max(1L, length(prd) %/% 10L), length(unique(lag)))
    brk <- unique(stats::quantile(lag, seq(0, 1, length.out = n_bins + 1L),
                                  names = FALSE))
    bin <- if (length(brk) > 1L) {
      findInterval(lag, brk, rightmost.closed = TRUE, all.inside = TRUE)
    } else {
      rep(1L, length(lag))
    }
    lab <- as.numeric(tapply(lag, bin, mean))
    nms <- paste("Gap", signif(lab, 3))
  } else {
    keep <- lag <= max_lag
    if (!any(keep)) return(empty)
    prd <- prd[keep]
    wt <- wt[keep]
    bin <- lag[keep]
    lab <- sort(unique(bin))
    nms <- paste("Lag", lab)
  }
  swt <- as.numeric(tapply(wt, bin, sum))
  structure(
    stats::setNames(as.numeric(tapply(prd, bin, sum)) / swt, nms),
    lag = as.numeric(lab),
    n_pairs = as.integer(tapply(prd, bin, length)),
    n_eff = swt^2 / as.numeric(tapply(wt^2, bin, sum))
  )
}


#' @title Fast Longitudinal Score-Based Simplex GEE Regression
#'
#' @description
#' Fits a marginal longitudinal simplex regression model for continuous
#' proportions in \eqn{(0, 1)} using score-based generalized estimating
#' equations (Song and Tan, 2000; Song, Qiu and Tan, 2004; Zhang, Qiu and Shi,
#' 2016) with Liang--Zeger cluster-robust sandwich covariance estimation and
#' Pan (2001) quasi-likelihood information criteria (`QIC` and `QICu`).
#'
#' Separate submodels for the marginal mean \eqn{\mu} and dispersion \eqn{\phi}
#' are specified using the multi-part \pkg{Formula} interface
#' `y ~ mean_terms | dispersion_terms`. When the dispersion part is omitted, a
#' constant dispersion (`| 1`) is fitted.
#'
#' @section Estimating equations:
#' With \eqn{\phi_{ij}} the dispersion (\eqn{\sigma^2_{ij}} in the references),
#' let \eqn{s_{ij}} be the marginal simplex score in \eqn{\mu_{ij}} and
#' \eqn{I_{ij} = \mathrm{Var}(s_{ij}) =
#' 1/\{\phi_{ij}\mu_{ij}^3(1-\mu_{ij})^3\} + 3/\{\mu_{ij}(1-\mu_{ij})\}}{I = Var(s) =
#' 1/(phi mu^3 (1-mu)^3) + 3/(mu (1-mu))} its variance, so that
#' \eqn{r_{ij} = s_{ij}/\sqrt{I_{ij}}}{r = s/sqrt(I)} has mean 0 and variance 1.
#' The mean parameters solve
#' \deqn{\sum_{i=1}^{M} \tilde{D}_i^\top R_i(\alpha)^{-1} r_i = 0, \qquad
#'   \tilde{D}_i = A_i^{1/2} D_i,}{sum_i Dt_i' R_i(alpha)^{-1} r_i = 0,
#'   Dt_i = A_i^{1/2} D_i,}
#' with \eqn{A_i = \mathrm{diag}(I_{ij})}{A_i = diag(I_ij)} and
#' \eqn{D_i = \partial\mu_i/\partial\beta^\top}{D_i = d mu_i / d beta'}; this
#' is equation (4) of Song, Qiu and Tan (2004). Constant dispersion is estimated
#' by \eqn{\hat\phi = \sum_{ij} d(y_{ij};\hat\mu_{ij})/(N - p)}{phi = sum d / (N - p)}
#' (the bias-corrected moment estimator, equation 10 of Zhang, Qiu and Shi, 2016),
#' where \eqn{d} is the unit deviance, \eqn{N} the number of observations, and
#' \eqn{p} the number of mean parameters (with weights, the weighted mean of
#' \eqn{d} times \eqn{N/(N - p)}). A dispersion submodel (more than one
#' dispersion column, or a varying dispersion offset) solves equation (6) of
#' Song, Qiu and Tan (2004) with variance function
#' \eqn{2\phi^2}{2 phi^2}, that is,
#' \eqn{\sum_{ij} (\partial\phi_{ij}/\partial\gamma)
#' \{d(y_{ij};\mu_{ij}) - \phi_{ij}\}/(2\phi_{ij}^2) = 0}{sum (dphi/dgamma)
#' (d - phi)/(2 phi^2) = 0}, without a degrees-of-freedom correction.
#'
#' @section Working correlation:
#' Within each cluster \eqn{i = 1, \dots, M}, observations are ordered by
#' `(id, time)`. Four working correlation structures are supported:
#' \describe{
#'   \item{`"Ind"`}{Independence (\eqn{R_i = I_{n_i}}, \eqn{\alpha = 0}).}
#'   \item{`"Exc"`}{Exchangeable / equicorrelated
#'     (\eqn{R_{i,jk} = \alpha} for \eqn{j \ne k}).}
#'   \item{`"AR1"`}{First-order autoregressive
#'     (\eqn{R_{i,jk} = \alpha^{|t_{ij} - t_{ik}|}}) with integer times
#'     \eqn{t_{ij}}, so a missing visit leaves a lag greater than 1. Without
#'     `time`, the times are the positions \eqn{1, \dots, n_i}.}
#'   \item{`"CAR1"`}{Continuous-time first-order autoregressive
#'     (\eqn{R_{i,jk} = \alpha^{|t_{ij} - t_{ik}|}},
#'     \eqn{0 \le \alpha < 1}{0 <= alpha < 1}), which accommodates irregularly spaced
#'     observation times.}
#' }
#'
#' For `"Exc"`, `"AR1"` and `"CAR1"`, \eqn{\alpha} solves equation (5) of Song,
#' Qiu and Tan (2004), which is equation (17) of Zhang, Qiu and Shi (2016), with
#' an identity working covariance \eqn{H_i}. It is the least-squares fit of the
#' correlation function to the products of the standardized residuals,
#' \deqn{\hat\alpha = \arg\min_\alpha \sum_{i=1}^{M} \sum_{j<k} w_{i,jk}
#'   \{r_{ij} r_{ik} - R_{i,jk}(\alpha)\}^2, \qquad
#'   w_{i,jk} = \sqrt{w_{ij} w_{ik}},}{alpha = argmin sum_i sum_{j<k} w_ijk
#'   (r_ij r_ik - R_ijk(alpha))^2, w_ijk = sqrt(w_ij w_ik),}
#' over all within-cluster pairs. Because \eqn{r_{ij}} has variance 1, the
#' products need no residual scale, and the equation has no correction for
#' \eqn{p}. For `"Exc"` the solution is the mean product,
#' \eqn{\hat\alpha = \sum w_{i,jk} r_{ij} r_{ik} / \sum w_{i,jk}}{alpha = sum w_ijk
#' r_ij r_ik / sum w_ijk}. The pair weights extend the equation, which is
#' unweighted in the references; all are 1 without `weights`.
#'
#' For `"AR1"` and `"CAR1"` the criterion can have several minima, and the global
#' one is returned. On integer times with \eqn{\hat\alpha > 0}{alpha > 0} both
#' structures give the same fit. \eqn{\alpha} is the correlation at a lag of one
#' unit of `time`, so changing the unit from 1 to \eqn{c} changes it to
#' \eqn{\alpha^c}{alpha^c} and leaves the estimates, standard errors and fitted
#' correlations unchanged. In the notation of the references, the decay
#' parameter is \eqn{\log\alpha}{log(alpha)}, returned as `log_alpha` for
#' `"CAR1"`. `"AR1"` and `"CAR1"` stop with an error when a cluster has tied or
#' numerically coincident times.
#'
#' All pairs have the same weight whatever their lag. When the correlation does
#' not decay with the lag (as under a subject-specific level) and the clusters
#' are long, \eqn{\hat\alpha}{alpha} of `"AR1"` and `"CAR1"` is close to 1 and
#' \eqn{\hat\beta}{beta} can be much less efficient than under `"Exc"`; panel 5 of
#' [plot.simplex_gee()] shows this lack of fit. The iterations may then stop
#' with `convergence = 1`, because the equations for \eqn{\beta}{beta} and
#' \eqn{\alpha} may have no joint solution inside the range of \eqn{\alpha};
#' raising `maxit` does not help. Use `corr = "Exc"` for such data.
#'
#' The range of \eqn{\alpha} is \eqn{(-1/(\max n_i - 1), 1)}{(-1/(max n_i - 1), 1)} for `"Exc"`, which
#' keeps \eqn{R_i} positive definite, \eqn{(-1, 1)} for `"AR1"`, and
#' \eqn{[0, 1)} for `"CAR1"`. When all `"AR1"` lags are even, the sign of
#' \eqn{\alpha} is not identified and \eqn{[0, 1)} is used. Open limits are
#' approached up to a correlation of \eqn{1 - 10^{-4}}{1 - 1e-4} (at the longest
#' lag for `"AR1"` and `"CAR1"`) and up to \eqn{1 - 10^{-4}}{1 - 1e-4} times the
#' lower limit of `"Exc"`. An estimate on the boundary gives a warning and sets
#' `alpha_boundary`.
#'
#' @section Covariance and assumptions:
#' The fit returns the model-based covariance \eqn{B^{-1}} (`vcov_naive`), with
#' \eqn{B} the expected sensitivity matrix, and the Liang--Zeger sandwich
#' \eqn{B^{-1} M B^{-1}} (`vcov`), with \eqn{M} the sum over clusters of outer
#' products of the estimating functions. Because \eqn{s_{ij}} is nonlinear in
#' \eqn{y_{ij}}, \eqn{E(s_{ij}) = 0} requires \eqn{Y_{ij}} to have a marginal
#' simplex distribution with mean \eqn{\mu_{ij}}; a correctly specified mean
#' alone is not enough. Under that marginal law, \eqn{\hat\beta}{beta} is consistent
#' for any working correlation and any dispersion submodel. The sandwich
#' covariance is consistent for any working correlation; because \eqn{B} is
#' evaluated at the fitted dispersion, it also requires a correct dispersion
#' submodel. The sandwich uses no small-sample correction and is biased
#' downward when the number of clusters is small (Mancl and DeRouen, 2001).
#'
#' `QIC` and `QICu` extend Pan (2001) to the pair of submodels: the
#' quasi-likelihood is the full simplex log-likelihood under working
#' independence, and the penalties \eqn{2\,\mathrm{tr}(B_{\mathrm{ind}}
#' \hat{V}_{\mathrm{robust}})}{2 tr(B_ind V_robust)} and \eqn{2k} count the mean
#' and dispersion parameters jointly.
#'
#' @section Prior weights:
#' Weights multiply the contributions of the observations: both
#' \eqn{\tilde{D}_i}{Dt_i} and \eqn{r_i} are scaled by
#' \eqn{\sqrt{w_{ij}}}{sqrt(w_ij)} and the
#' dispersion equation by \eqn{w_{ij}}. Multiplying all weights by a constant
#' leaves the estimates, \eqn{\alpha}, and the sandwich covariance unchanged and
#' divides the model-based covariance by that constant. Observations with zero
#' weight are excluded from the fit and from `nobs`, `df.residual`, and `ngrps`,
#' but still receive fitted values.
#'
#' @details
#' Estimation alternates damped Fisher-scoring updates for the mean and
#' dispersion parameters with updates of \eqn{\alpha}, executed entirely in C++
#' with optional OpenMP parallelism over clusters.
#' When a scoring step for the mean needs strong damping, a Newton step with the
#' observed Jacobian replaces it. `convergence = 0` requires that the undamped
#' scoring step at the returned estimates is at most `10 * tol` in relative
#' size, so that the estimating equations are solved.
#'
#' Numerical fallbacks are reported by warnings: a ridge added to a
#' near-singular sensitivity matrix, and a pseudo-inverse covariance when the
#' final sensitivity matrix is singular.
#'
#' Aliased columns of the mean or dispersion design are detected via pivoted QR
#' prior to fitting, omitted from the estimating equations, and reported as
#' `NA` in the returned coefficient and standard error vectors.
#'
#' @param formula A multi-part formula `y ~ mean_terms | dispersion_terms`.
#'   Each part may include its own `offset()` term. When the dispersion part is
#'   omitted, the dispersion is constant (`| 1`).
#' @param id Cluster or subject identifier, evaluated inside `data` first and
#'   then in the calling environment (accepts a bare column name such as
#'   `id = subject`, a column name string, or a vector of length `nrow(data)`).
#'   Must contain at least 2 clusters.
#' @param time Optional observation time variable, evaluated inside `data`
#'   first and then in the calling environment. Required (numeric and finite)
#'   when `corr = "CAR1"`. With `corr = "AR1"` it must be integer-valued (such
#'   as visit numbers) and defines the lags, so rows dropped by `subset`,
#'   `na.action`, or missing visits keep their gaps. With `"Ind"` and `"Exc"`
#'   it only orders the observations. When `NULL`, observations within each
#'   cluster are assigned sequential indices `1, 2, ..., n_i`.
#' @param data A `data.frame` (or object coercible to one) containing the
#'   response, covariates, and cluster identifier.
#' @param corr Character string selecting the working correlation structure:
#'   `"Ind"` (default), `"Exc"`, `"AR1"`, or `"CAR1"`.
#' @param link Character string selecting the mean link function: `"logit"`
#'   (default), `"probit"`, `"cloglog"`, `"neglog"`, `"loglog"`, or
#'   `"cauchit"`.
#' @param link.phi Character string selecting the dispersion link function:
#'   `"log"` (default), `"sqrt"`, or `"identity"`.
#' @param weights Optional non-negative prior observation weights, evaluated
#'   inside `data` first and then in the calling environment. See the section
#'   *Prior weights*.
#' @param start Optional finite numeric starting vector `c(beta, gamma)` over
#'   the non-aliased columns of `X` and `Z`. When `NULL`, link- and
#'   offset-aware starting values are computed in C++.
#' @param maxit Integer; maximum number of GEE alternating iterations (default
#'   `100L`).
#' @param tol Numeric; positive convergence tolerance on relative parameter
#'   changes and on changes of the fitted working correlations (default `1e-7`).
#' @param n_threads Integer number of OpenMP threads (`0L` requests all
#'   available threads; default `1L`).
#' @param trace Logical; if `TRUE`, prints iteration progress.
#' @param subset Optional expression selecting a subset of observations,
#'   evaluated inside `data` first and then in the calling environment.
#' @param na.action Missing-data handler such as [stats::na.omit()] or
#'   [stats::na.exclude()]. Applied jointly across the formula, `id`, `time`,
#'   and `weights`.
#' @param model,x,y Logical; store the model frame, design matrices, and
#'   response vector in the fitted object.
#' @param control Optional control list created by [fastsimplexreg.control()].
#'   Supplies defaults for `maxit`, `n_threads`, and `trace` unless overridden
#'   by explicit arguments.
#'
#' @return An object of S3 class `"simplex_gee"`: a list containing
#'   `coefficients` (a list with `mean` and `dispersion`), `par`, `aliased`,
#'   `vcov` (robust Liang--Zeger sandwich covariance matrix), `vcov_naive`
#'   (model-based covariance matrix), `bread`, `meat`, `standard_errors`
#'   (robust SEs, `NA` for aliased columns), `standard_errors_naive`, `alpha`
#'   (estimated working correlation parameter), `log_alpha` (its logarithm for
#'   `"CAR1"`, otherwise `NA`), `alpha_boundary` (`TRUE` when `alpha` is on the
#'   boundary of its range), `corr`, `QIC`, `QICu`, `logLik_ind`,
#'   `acf` (weighted mean products of the standardized score residuals by lag,
#'   with attributes `"lag"`, `"n_pairs"` and `"n_eff"`, the effective number of
#'   pairs given the weights), `vcov_pseudo` (`TRUE` when
#'   the covariance matrices use a pseudo-inverse), `fitted.values`,
#'   `dispersion.values`, `linear.predictors`, `residuals`, `pseudo.r.squared`,
#'   `ngrps`, `groups`, `nobs`, `df`, `df.residual`, `convergence`, `message`,
#'   `iterations`, `n_saturated`, `prior.weights`, `offset`, `terms`, `design`,
#'   `n_threads`, `na.action`, and optionally `model`, `x`, and `y`.
#'
#' @references
#' Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
#' generalized linear models. *Biometrika*, **73**(1), 13--22.
#' \doi{10.1093/biomet/73.1.13}
#'
#' Mancl, L. A. and DeRouen, T. A. (2001). A covariance estimator for GEE with
#' improved small-sample properties. *Biometrics*, **57**(1), 126--134.
#' \doi{10.1111/j.0006-341X.2001.00126.x}
#'
#' Pan, W. (2001). Akaike's information criterion in generalized estimating
#' equations. *Biometrics*, **57**(1), 120--125.
#' \doi{10.1111/j.0006-341X.2001.00120.x}
#'
#' Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
#' continuous proportional data. *Biometrics*, **56**(2), 496--502.
#' \doi{10.1111/j.0006-341X.2000.00496.x}
#'
#' Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
#' dispersion in marginal models for longitudinal proportional data.
#' *Biometrical Journal*, **46**(5), 540--553.
#' \doi{10.1002/bimj.200110052}
#'
#' Zhang, P., Qiu, Z. and Shi, C. (2016).
#' simplexreg: An R Package for Regression Analysis of Proportional Data Using
#' the Simplex Distribution.
#' *Journal of Statistical Software*, **71**(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' @seealso [fastsimplexreg()], [fastsimplexregmixed()],
#'   [summary.simplex_gee()], [predict.simplex_gee()], [plot.simplex_gee()]
#'
#' @examples
#' set.seed(1)
#' M <- 40; ni <- 5; N <- M * ni
#' dat <- data.frame(
#'   subject = factor(rep(seq_len(M), each = ni)),
#'   visit = rep(seq_len(ni), times = M),
#'   x1 = rnorm(N)
#' )
#' b <- rnorm(M, 0, 0.4)[dat$subject]
#' mu <- simplex_linkinv(0.2 + 0.6 * dat$x1 + b, "logit")
#' dat$y <- rsimplex(N, mu, 1.5)
#'
#' fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
#'                       corr = "AR1", n_threads = 1L)
#' summary(fit)
#' coef(fit)
#'
#' @export
fastsimplexgee <- function(
    formula,
    id,
    time = NULL,
    data,
    corr = c("Ind", "Exc", "AR1", "CAR1"),
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    link.phi = c("log", "sqrt", "identity"),
    weights = NULL,
    start = NULL,
    maxit = 100L,
    tol = 1e-7,
    n_threads = 1L,
    trace = FALSE,
    subset = NULL,
    na.action = stats::na.omit,
    model = TRUE,
    x = FALSE,
    y = TRUE,
    control = NULL) {

  if (missing(id)) {
    stop("'id' must be supplied (a column name in 'data' or a cluster vector).",
         call. = FALSE)
  }

  if (!is.null(control)) {
    control <- .simplex_check_control_obj(control)
    if (missing(maxit)) maxit <- control$maxit
    if (missing(n_threads)) n_threads <- control$n_threads
    if (missing(trace)) trace <- control$trace
  }

  corr <- match.arg(corr)
  corr_id <- unname(.simplex_gee_corrs[[corr]])
  link_spec <- .normalize_simplex_link(link)
  disp_spec <- .normalize_disp_link(link.phi)
  n_threads <- .simplex_check_threads(n_threads)

  if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1) {
    stop("'maxit' must be a single positive integer.", call. = FALSE)
  }
  maxit <- as.integer(maxit)

  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("'tol' must be a single finite positive number.", call. = FALSE)
  }
  tol <- as.numeric(tol)

  if (!is.logical(trace) || length(trace) != 1L || is.na(trace)) {
    stop("'trace' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }

  data <- .simplex_check_data(data)
  env <- parent.frame()

  id_expr <- substitute(id)
  id_name <- deparse1(id_expr)
  if (length(id_name) == 1L) {
    id_name <- gsub("^\"|\"$", "", id_name)
  }
  id_val <- .simplex_eval_col(id_expr, data, env, "id", required = TRUE)
  time_val <- .simplex_eval_col(substitute(time), data, env, "time",
                                required = FALSE)
  weights_val <- .simplex_eval_col(substitute(weights), data, env, "weights",
                                   required = FALSE)
  subset_idx <- .simplex_eval_subset(substitute(subset), data, env)

  design <- .build_simplex_gee_matrices(
    formula = formula,
    data = data,
    id_val = id_val,
    id_name = id_name,
    time_val = time_val,
    weights_val = weights_val,
    corr = corr,
    subset = subset_idx,
    na.action = na.action
  )

  response <- design$y
  X_full <- design$X
  Z_full <- design$Z
  n <- length(response)

  # Aliasing is judged on the rows that enter the fit (positive weight).
  alias <- .simplex_check_alias(X_full, Z_full, design$weights)
  alias_x <- alias$x
  alias_z <- alias$z
  X_est <- X_full[, !alias_x, drop = FALSE]
  Z_est <- Z_full[, !alias_z, drop = FALSE]
  storage.mode(X_est) <- "double"
  storage.mode(Z_est) <- "double"
  p <- ncol(X_est)
  q <- ncol(Z_est)
  p_full <- ncol(X_full)
  q_full <- ncol(Z_full)

  # Zero-weight rows do not enter the estimating equations; they still receive
  # fitted values. Clusters left without positive weight are dropped.
  fit_row <- if (is.null(design$weights)) rep(TRUE, n) else design$weights > 0
  n_fit <- sum(fit_row)
  group_fit <- droplevels(design$group[fit_row])
  J <- nlevels(group_fit)
  if (J < 2L) {
    stop("GEE estimation requires at least 2 clusters with positive weight.",
         call. = FALSE)
  }

  # Order the fitted rows by (cluster, time) in O(N) with CSR offsets.
  o <- order(as.integer(group_fit), design$time[fit_row], method = "radix")
  ord <- which(fit_row)[o]
  gi_ord <- as.integer(group_fit)[o]
  grp_sizes <- tabulate(gi_ord, nbins = J)
  starts <- as.integer(c(0L, cumsum(grp_sizes)))

  y_ord <- response[ord]
  X_ord <- X_est[ord, , drop = FALSE]
  Z_ord <- Z_est[ord, , drop = FALSE]
  storage.mode(X_ord) <- "double"
  storage.mode(Z_ord) <- "double"
  time_ord <- .simplex_gee_time(design$time[ord], gi_ord, corr,
                                supplied = !is.null(time_val))
  off_mu_ord <- if (is.null(design$offset_mu)) NULL else design$offset_mu[ord]
  off_phi_ord <- if (is.null(design$offset_phi)) NULL else design$offset_phi[ord]
  w_ord <- if (is.null(design$weights)) NULL else design$weights[ord]

  # Unit-RMS columns: steps and convergence do not depend on covariate units.
  sx <- .simplex_col_rms(X_ord)
  sz <- .simplex_col_rms(Z_ord)
  X_ord <- sweep(X_ord, 2L, sx, "/")
  Z_ord <- sweep(Z_ord, 2L, sz, "/")
  sc <- c(sx, sz)

  if (is.null(start)) {
    start <- as.numeric(simplex_start_cpp(
      y = .as_double_fast(y_ord),
      X = X_ord,
      Z = Z_ord,
      mean_link = link_spec$id,
      off_mu_ = off_mu_ord,
      off_phi_ = off_phi_ord,
      n_threads = n_threads,
      disp_link = disp_spec$id,
      weights_ = w_ord
    ))
    # The independence ML fit solves the equations for R = I, which keeps the
    # iterations away from points that only minimize the estimating function.
    ml <- tryCatch(
      simplex_bfgs_cpp(
        start = start,
        y = y_ord,
        X = X_ord,
        Z = Z_ord,
        mean_link = link_spec$id,
        maxit = 300L,
        rel_tol = 1e-9,
        grad_tol = 1e-6,
        n_threads = n_threads,
        trace = FALSE,
        off_mu_ = off_mu_ord,
        off_phi_ = off_phi_ord,
        disp_link = disp_spec$id,
        weights_ = w_ord
      ),
      error = function(e) NULL
    )
    if (!is.null(ml) && ml$convergence == 0L && all(is.finite(ml$par))) {
      start <- as.numeric(ml$par)
    }
  } else {
    start <- as.numeric(start)
    if (length(start) != p + q || any(!is.finite(start))) {
      stop("'start' must be a finite numeric vector of length ncol(X) + ncol(Z), ",
           "counting only non-aliased columns.", call. = FALSE)
    }
    start <- start * sc
  }

  opt <- simplex_gee_fit_cpp(
    start = start,
    y = y_ord,
    X = X_ord,
    Z = Z_ord,
    starts = starts,
    time = time_ord,
    corr_id = corr_id,
    mean_link = link_spec$id,
    disp_link = disp_spec$id,
    maxit = maxit,
    tol = tol,
    n_threads = n_threads,
    trace = isTRUE(trace),
    off_mu_ = off_mu_ord,
    off_phi_ = off_phi_ord,
    weights_ = w_ord
  )

  # Back to the original covariate units.
  opt$par <- as.numeric(opt$par) / sc
  for (nm in c("vcov_robust", "vcov_naive")) {
    opt[[nm]] <- opt[[nm]] / sc / rep(sc, each = length(sc))
  }
  for (nm in c("bread", "meat", "info_ind")) {
    if (is.matrix(opt[[nm]])) {
      opt[[nm]] <- opt[[nm]] * sc * rep(sc, each = length(sc))
    }
  }

  converged <- as.integer(opt$convergence) == 0L
  if (isTRUE(opt$vcov_pseudo)) {
    warning("The sensitivity matrix is singular; the covariance matrices use a ",
            "pseudo-inverse and standard errors may be unreliable.",
            call. = FALSE)
  }
  .simplex_gee_alpha_warn(corr, opt$alpha_boundary, opt$alpha, opt$log_alpha,
                          max_size = max(grp_sizes))
  if (isTRUE(opt$ridge_max > 0)) {
    warning("A ridge of up to ", format(opt$ridge_max, digits = 3),
            " was added to a near-singular sensitivity matrix in the ",
            "Fisher-scoring steps.", call. = FALSE)
  }
  if (!converged) {
    warning("fastsimplexgee() did not converge (code ", opt$convergence, ": ",
            opt$message, "). Estimates and standard errors may be unreliable.",
            if (corr %in% c("AR1", "CAR1")) {
              paste0(" If the correlation does not decay with the lag, use ",
                     "corr = \"Exc\".")
            },
            call. = FALSE)
  }

  theta_est <- as.numeric(opt$par)
  est_names <- .simplex_par_names(colnames(X_est), colnames(Z_est))
  names(theta_est) <- est_names

  # Fitted values for every row, including those with zero weight.
  pred <- simplex_predict_cpp(
    theta = theta_est,
    X = X_est,
    Z = Z_est,
    mean_link = link_spec$id,
    off_mu_ = design$offset_mu,
    off_phi_ = design$offset_phi,
    n_threads = n_threads,
    disp_link = disp_spec$id
  )
  mu_hat <- as.numeric(pred$mu)
  phi_hat <- as.numeric(pred$phi)
  eta_mu_hat <- as.numeric(pred$eta_mu)
  eta_phi_hat <- as.numeric(pred$eta_phi)

  mu_fit <- mu_hat[fit_row]
  n_saturated <- as.integer(sum(mu_fit <= 1e-12 | mu_fit >= 1 - 1e-12))
  .warn_saturated(n_saturated, n_fit, what = "fastsimplexgee()")

  vc_robust <- opt$vcov_robust
  vc_naive <- opt$vcov_naive
  bread_mat <- opt$bread
  meat_mat <- opt$meat
  info_ind <- opt$info_ind
  dimnames(vc_robust) <- list(est_names, est_names)
  dimnames(vc_naive) <- list(est_names, est_names)
  dimnames(bread_mat) <- list(est_names, est_names)
  dimnames(meat_mat) <- list(est_names, est_names)
  if (is.matrix(info_ind)) {
    dimnames(info_ind) <- list(est_names, est_names)
  }

  v_rob <- diag(vc_robust)
  se_est <- rep(NA_real_, length(est_names))
  ok_rob <- is.finite(v_rob) & v_rob > 0
  se_est[ok_rob] <- sqrt(v_rob[ok_rob])
  names(se_est) <- est_names

  v_nai <- diag(vc_naive)
  se_nai_est <- rep(NA_real_, length(est_names))
  ok_nai <- is.finite(v_nai) & v_nai > 0
  se_nai_est[ok_nai] <- sqrt(v_nai[ok_nai])
  names(se_nai_est) <- est_names

  aliased <- c(alias_x, alias_z)
  full_names <- .simplex_par_names(colnames(X_full), colnames(Z_full))
  names(aliased) <- full_names

  theta_full <- stats::setNames(rep(NA_real_, length(full_names)), full_names)
  theta_full[!aliased] <- theta_est
  se_full <- stats::setNames(rep(NA_real_, length(full_names)), full_names)
  se_full[!aliased] <- se_est
  se_naive_full <- stats::setNames(rep(NA_real_, length(full_names)), full_names)
  se_naive_full[!aliased] <- se_nai_est

  acf_vec <- .simplex_gee_acf(as.numeric(opt$residuals_std), gi_ord, time_ord,
                              corr = corr, weights = w_ord)

  obs_names <- rownames(design$model)
  na_act <- attr(design$model, "na.action")
  w_fit <- if (is.null(design$weights)) NULL else design$weights[fit_row]
  pseudo_r2 <- .simplex_pseudo_r2(
    y = response[fit_row],
    eta_mu = eta_mu_hat[fit_row],
    link = link_spec$name,
    n_threads = n_threads,
    weights = w_fit
  )

  k <- length(theta_est)
  out <- list(
    call = match.call(),
    formula = design$formula,
    link = list(mean = link_spec$name, dispersion = disp_spec$name),
    corr = corr,
    alpha = as.numeric(opt$alpha),
    log_alpha = as.numeric(opt$log_alpha),
    alpha_boundary = opt$alpha_boundary != 0L,
    coefficients = list(
      mean = stats::setNames(theta_full[seq_len(p_full)], colnames(X_full)),
      dispersion = stats::setNames(theta_full[p_full + seq_len(q_full)],
                                   colnames(Z_full))
    ),
    par = theta_full,
    aliased = aliased,
    vcov = vc_robust,
    vcov_naive = vc_naive,
    bread = bread_mat,
    meat = meat_mat,
    info_ind = info_ind,
    standard_errors = se_full,
    standard_errors_naive = se_naive_full,
    QIC = as.numeric(opt$QIC),
    QICu = as.numeric(opt$QICu),
    logLik_ind = as.numeric(opt$logLik_ind),
    acf = acf_vec,
    fitted.values = stats::setNames(mu_hat, obs_names),
    dispersion.values = stats::setNames(phi_hat, obs_names),
    linear.predictors = list(
      mean = stats::setNames(eta_mu_hat, obs_names),
      dispersion = stats::setNames(eta_phi_hat, obs_names)
    ),
    residuals = stats::setNames(response - mu_hat, obs_names),
    pseudo.r.squared = pseudo_r2,
    ngrps = J,
    groups = design$group,
    id_name = design$id_name,
    vcov_pseudo = isTRUE(opt$vcov_pseudo),
    time = stats::setNames(design$time, obs_names),
    nobs = n_fit,
    df = k,
    df.residual = n_fit - k,
    convergence = as.integer(opt$convergence),
    message = as.character(opt$message),
    iterations = as.integer(opt$iterations),
    n_saturated = n_saturated,
    prior.weights = if (is.null(design$weights)) NULL
                    else stats::setNames(design$weights, obs_names),
    offset = list(mean = design$offset_mu, dispersion = design$offset_phi),
    terms = list(mean = design$terms_mean, dispersion = design$terms_dispersion),
    design = design[c(
      "terms_mean",
      "terms_dispersion",
      "xlevels_mean",
      "xlevels_dispersion",
      "contrasts_mean",
      "contrasts_dispersion",
      "has_dispersion_formula"
    )],
    n_threads = n_threads,
    na.action = na_act
  )

  if (isTRUE(model)) out$model <- design$model
  if (isTRUE(x)) out$x <- list(mean = X_full, dispersion = Z_full)
  if (isTRUE(y)) out$y <- response

  structure(out, class = "simplex_gee")
}
