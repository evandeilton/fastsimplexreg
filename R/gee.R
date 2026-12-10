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
#' @details
#' Within each cluster \eqn{i = 1, \dots, M}, observations are ordered by
#' `(id, time)` and correlated through the working correlation matrix
#' \eqn{R_i(\alpha)} acting on the marginal standardized score vector of the
#' simplex distribution. Four working correlation structures are supported:
#' \describe{
#'   \item{`"Ind"`}{Independence (\eqn{R_i = I_{n_i}}, \eqn{\alpha = 0}).}
#'   \item{`"Exc"`}{Exchangeable / equicorrelated
#'     (\eqn{R_{i,jk} = \alpha} for \eqn{j \ne k}).}
#'   \item{`"AR1"`}{First-order autoregressive
#'     (\eqn{R_{i,jk} = \alpha^{|j - k|}}).}
#'   \item{`"CAR1"`}{Continuous-time first-order autoregressive
#'     (\eqn{R_{i,jk} = \alpha^{|t_{ij} - t_{ik}|}}), which accommodates
#'     irregularly spaced observation times.}
#' }
#'
#' Estimation alternates damped Fisher-scoring updates for the mean and
#' dispersion parameters with method-of-moments (or golden-section least
#' squares for `"CAR1"`) updates for the working correlation parameter
#' \eqn{\alpha}, executed entirely in C++ with optional OpenMP parallelism over
#' clusters. Both the robust Liang--Zeger sandwich covariance matrix (`vcov`)
#' and the model-based covariance matrix (`vcov_naive`) are computed.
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
#'   when `corr = "CAR1"`. When `NULL` for `"Ind"`, `"Exc"`, or `"AR1"`,
#'   observations within each cluster are assigned sequential indices
#'   `1, 2, ..., n_i`.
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
#'   inside `data` first and then in the calling environment.
#' @param start Optional finite numeric starting vector `c(beta, gamma)` over
#'   the non-aliased columns of `X` and `Z`. When `NULL`, link- and
#'   offset-aware starting values are computed in C++.
#' @param maxit Integer; maximum number of GEE alternating iterations (default
#'   `100L`).
#' @param tol Numeric; positive convergence tolerance on relative parameter
#'   changes and the correlation parameter update (default `1e-7`).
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
#'   (estimated working correlation), `corr`, `QIC`, `QICu`, `logLik_ind`,
#'   `acf` (empirical standardized-score lag autocorrelations), `fitted.values`,
#'   `dispersion.values`, `linear.predictors`, `residuals`, `pseudo.r.squared`,
#'   `ngrps`, `groups`, `nobs`, `df`, `df.residual`, `convergence`, `message`,
#'   `iterations`, `n_saturated`, `prior.weights`, `offset`, `terms`, `design`,
#'   `n_threads`, `na.action`, and optionally `model`, `x`, and `y`.
#'
#' @references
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
  J <- nlevels(design$group)

  alias <- .simplex_check_alias(X_full, Z_full)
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

  # Order observations by (cluster, time) in O(N) with CSR offsets.
  ord <- order(design$gi, design$time, method = "radix")
  inv_ord <- integer(n)
  inv_ord[ord] <- seq_len(n)
  grp_sizes <- tabulate(design$gi, nbins = J)
  starts <- as.integer(c(0L, cumsum(grp_sizes)))

  y_ord <- response[ord]
  X_ord <- X_est[ord, , drop = FALSE]
  Z_ord <- Z_est[ord, , drop = FALSE]
  storage.mode(X_ord) <- "double"
  storage.mode(Z_ord) <- "double"
  time_ord <- design$time[ord]
  off_mu_ord <- if (is.null(design$offset_mu)) NULL else design$offset_mu[ord]
  off_phi_ord <- if (is.null(design$offset_phi)) NULL else design$offset_phi[ord]
  w_ord <- if (is.null(design$weights)) NULL else design$weights[ord]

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
  } else {
    start <- as.numeric(start)
  }
  if (length(start) != p + q || any(!is.finite(start))) {
    stop("'start' must be a finite numeric vector of length ncol(X) + ncol(Z), ",
         "counting only non-aliased columns.", call. = FALSE)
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

  converged <- as.integer(opt$convergence) == 0L
  if (!converged) {
    warning("fastsimplexgee() did not converge (code ", opt$convergence, ": ",
            opt$message, "). Estimates and standard errors may be unreliable.",
            call. = FALSE)
  }

  theta_est <- as.numeric(opt$par)
  est_names <- .simplex_par_names(colnames(X_est), colnames(Z_est))
  names(theta_est) <- est_names

  pred_ord <- simplex_predict_cpp(
    theta = theta_est,
    X = X_ord,
    Z = Z_ord,
    mean_link = link_spec$id,
    off_mu_ = off_mu_ord,
    off_phi_ = off_phi_ord,
    n_threads = n_threads,
    disp_link = disp_spec$id
  )
  mu_hat <- as.numeric(pred_ord$mu)[inv_ord]
  phi_hat <- as.numeric(pred_ord$phi)[inv_ord]
  eta_mu_hat <- as.numeric(pred_ord$eta_mu)[inv_ord]
  eta_phi_hat <- as.numeric(pred_ord$eta_phi)[inv_ord]

  n_saturated <- as.integer(sum(mu_hat <= 1e-12 | mu_hat >= 1 - 1e-12))
  .warn_saturated(n_saturated, n, what = "fastsimplexgee()")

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

  acf_vec <- as.numeric(opt$acf)
  if (length(acf_vec) > 0L) {
    names(acf_vec) <- paste("Lag", seq_along(acf_vec))
  }

  obs_names <- rownames(design$model)
  na_act <- attr(design$model, "na.action")
  pseudo_r2 <- .simplex_pseudo_r2(
    y = response,
    eta_mu = eta_mu_hat,
    link = link_spec$name,
    n_threads = n_threads
  )

  k <- length(theta_est)
  out <- list(
    call = match.call(),
    formula = design$formula,
    link = list(mean = link_spec$name, dispersion = disp_spec$name),
    corr = corr,
    alpha = as.numeric(opt$alpha),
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
    time = stats::setNames(design$time, obs_names),
    nobs = n,
    df = k,
    df.residual = n - k,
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
