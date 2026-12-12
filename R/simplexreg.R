# Internal: validate thread count for OpenMP kernels.
.simplex_check_threads <- function(n_threads) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L ||
      !is.finite(n_threads) || n_threads < 0) {
    stop("'n_threads' must be a single non-negative integer.", call. = FALSE)
  }
  as.integer(n_threads)
}


# Internal: validate optimization and numerical control scalars.
.simplex_check_control <- function(maxit, rel_tol, grad_tol,
                                   hessian_rel_step = 1e-5,
                                   inner_tol = 1e-8) {
  if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) || maxit < 1) {
    stop("'maxit' must be a single positive integer.", call. = FALSE)
  }
  check_pos <- function(val, nm) {
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val) || val <= 0) {
      stop("'", nm, "' must be a single finite positive number.", call. = FALSE)
    }
    as.numeric(val)
  }
  list(
    maxit = as.integer(maxit),
    rel_tol = check_pos(rel_tol, "rel_tol"),
    grad_tol = check_pos(grad_tol, "grad_tol"),
    hessian_rel_step = check_pos(hessian_rel_step, "hessian_rel_step"),
    inner_tol = check_pos(inner_tol, "inner_tol")
  )
}


#' @title Control Parameters for Simplex Regression Estimation
#'
#' @description
#' Constructs a validated list of optimization, parallelism and inference
#' control parameters that can be passed via the `control` argument of
#' [fastsimplexreg()], [fastsimplexreg.fit()] and [fastsimplexregmixed()].
#' Any individual argument supplied directly to the fitting function takes
#' precedence over the corresponding entry in `control`.
#'
#' @param maxit Integer; maximum number of outer optimizer iterations.
#' @param rel_tol Numeric; positive tolerance on the relative change of the
#'   objective between consecutive iterations.
#' @param grad_tol Numeric; positive convergence tolerance on the Newton
#'   decrement or the gradient (see the Details of [fastsimplexreg()] and
#'   [fastsimplexregmixed()]).
#' @param n_threads Integer; number of OpenMP threads (`0L` requests all
#'   available threads; default `1L`).
#' @param inference Logical; if `TRUE`, computes the information matrix,
#'   variance-covariance matrix and standard errors.
#' @param information Character; information matrix used for fixed-effects
#'   inference: `"observed"` (default) or `"expected"`.
#' @param hessian_rel_step Numeric; positive relative step size for
#'   finite-difference Hessian evaluation (used by [fastsimplexregmixed()]).
#' @param inner_maxit Integer (\eqn{\ge 10}); maximum iterations of the
#'   per-cluster inner solver in [fastsimplexregmixed()].
#' @param inner_tol Numeric; positive convergence tolerance of the per-cluster
#'   inner solver in [fastsimplexregmixed()].
#' @param trace Logical; if `TRUE`, prints optimizer progress.
#'
#' @return An object of S3 class `"fastsimplexreg_control"`, a named list
#'   containing all validated control parameters.
#'
#' @seealso [fastsimplexreg()], [fastsimplexreg.fit()],
#'   [fastsimplexregmixed()]
#'
#' @examples
#' ctrl <- fastsimplexreg.control(maxit = 200L, rel_tol = 1e-10,
#'                                information = "expected", n_threads = 1L)
#' ctrl
#'
#' set.seed(1)
#' dat <- data.frame(x1 = rnorm(200))
#' dat$y <- rsimplex(200, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 1)
#' fit <- fastsimplexreg(y ~ x1, data = dat, control = ctrl)
#' coef(fit)
#'
#' @export
fastsimplexreg.control <- function(
    maxit = 300L,
    rel_tol = 1e-9,
    grad_tol = 1e-6,
    n_threads = 1L,
    inference = TRUE,
    information = c("observed", "expected"),
    hessian_rel_step = 1e-5,
    inner_maxit = 50L,
    inner_tol = 1e-8,
    trace = FALSE) {

  information <- match.arg(information)
  n_threads <- .simplex_check_threads(n_threads)
  ctrl <- .simplex_check_control(
    maxit = maxit,
    rel_tol = rel_tol,
    grad_tol = grad_tol,
    hessian_rel_step = hessian_rel_step,
    inner_tol = inner_tol
  )
  if (!is.numeric(inner_maxit) || length(inner_maxit) != 1L ||
      !is.finite(inner_maxit) || inner_maxit < 10) {
    stop("'inner_maxit' must be a single integer >= 10.", call. = FALSE)
  }
  inner_maxit <- as.integer(inner_maxit)

  if (!is.logical(inference) || length(inference) != 1L || is.na(inference)) {
    stop("'inference' must be a single logical value (TRUE or FALSE).", call. = FALSE)
  }
  if (!is.logical(trace) || length(trace) != 1L || is.na(trace)) {
    stop("'trace' must be a single logical value (TRUE or FALSE).", call. = FALSE)
  }

  structure(
    list(
      maxit = ctrl$maxit,
      rel_tol = ctrl$rel_tol,
      grad_tol = ctrl$grad_tol,
      n_threads = n_threads,
      inference = inference,
      information = information,
      hessian_rel_step = ctrl$hessian_rel_step,
      inner_maxit = inner_maxit,
      inner_tol = ctrl$inner_tol,
      trace = trace
    ),
    class = "fastsimplexreg_control"
  )
}


# Internal: validate an optional control object passed to a fitting function.
.simplex_check_control_obj <- function(control) {
  if (!inherits(control, "fastsimplexreg_control")) {
    stop("'control' must be an object created by fastsimplexreg.control().",
         call. = FALSE)
  }
  control
}


# Internal: validate and coerce `data` to a data.frame.
.simplex_check_data <- function(data) {
  if (missing(data) || is.null(data)) {
    stop("'data' must be supplied as a data.frame.", call. = FALSE)
  }
  if (is.data.frame(data)) return(data)
  if (is.matrix(data) || is.list(data)) {
    out <- try(as.data.frame(data), silent = TRUE)
    if (!inherits(out, "try-error") && is.data.frame(out)) return(out)
  }
  stop("'data' must be a data.frame (or coercible to one).", call. = FALSE)
}


# Internal: resolve the `subset` argument as an expression evaluated inside
# `data` first and then in the calling frame (matching stats::lm/glm).
# Logical subsets map NA to FALSE; numeric and character subsets drop NA
# entries, matching stats::model.frame().
.simplex_eval_subset <- function(expr, data, envir) {
  if (is.null(expr)) return(NULL)
  r <- eval(expr, data, envir)
  if (is.null(r)) return(NULL)
  if (is.logical(r)) {
    if (length(r) != nrow(data)) {
      stop("A logical 'subset' must have length nrow(data) (", nrow(data),
           "), not ", length(r), ".", call. = FALSE)
    }
    return(r & !is.na(r))
  }
  if (is.numeric(r) || is.character(r)) {
    return(r[!is.na(r)])
  }
  r
}


# Internal: resolve the `weights` argument as an expression evaluated inside
# `data` first and then in the calling frame (matching stats::lm/glm).
.simplex_eval_weights <- function(expr, data, envir) {
  if (is.null(expr)) return(NULL)
  w <- eval(expr, data, envir)
  if (is.null(w)) return(NULL)
  if (!is.numeric(w)) {
    stop("'weights' must be a numeric vector.", call. = FALSE)
  }
  if (length(w) != nrow(data)) {
    stop("'weights' must have length nrow(data) (", nrow(data),
         "), not ", length(w), ".", call. = FALSE)
  }
  as.numeric(w)
}


# Internal: validate optional prior observation weights on the fitted sample.
.simplex_check_weights <- function(w, n) {
  if (is.null(w)) return(NULL)
  if (!is.numeric(w)) {
    stop("'weights' must be a numeric vector.", call. = FALSE)
  }
  w <- as.numeric(w)
  if (length(w) != n) {
    stop("'weights' has length ", length(w), " but the model has ", n,
         " observation(s).", call. = FALSE)
  }
  if (any(!is.finite(w))) {
    stop("'weights' must contain only finite values.", call. = FALSE)
  }
  if (any(w < 0)) {
    stop("'weights' must be non-negative.", call. = FALSE)
  }
  if (sum(w) <= 0) {
    stop("'weights' must have a strictly positive sum.", call. = FALSE)
  }
  w
}


# Internal: invoke stats::model.frame() forwarding already-resolved subset and
# weights vectors cleanly without NSE symbol collisions.
.simplex_model_frame <- function(fml, data, subset = NULL,
                                 na.action = stats::na.omit,
                                 weights = NULL) {
  mf_call <- call(
    "model.frame",
    formula = fml,
    data = data,
    na.action = na.action,
    drop.unused.levels = TRUE
  )
  if (!is.null(subset)) {
    mf_call$subset <- subset
  }
  if (!is.null(weights)) {
    mf_call$weights <- weights
  }
  eval(mf_call, envir = asNamespace("stats"))
}


# Internal: copy `predvars` (makepredictcall entries for poly(), scale(),
# splines::ns()/bs(), etc.) and `dataClasses` from the full model-frame terms
# onto a submodel terms object.
.simplex_attach_predvars <- function(tt, mf_terms) {
  mf_vars <- as.list(attr(mf_terms, "variables"))[-1L]
  mf_pv <- as.list(attr(mf_terms, "predvars"))[-1L]
  mf_dc <- attr(mf_terms, "dataClasses")
  tt_vars <- as.list(attr(tt, "variables"))[-1L]

  if (length(tt_vars) && length(mf_vars) && length(mf_pv) == length(mf_vars)) {
    mf_keys <- vapply(mf_vars, deparse1, character(1))
    tt_keys <- vapply(tt_vars, deparse1, character(1))
    idx <- match(tt_keys, mf_keys)
    pv_list <- lapply(seq_along(tt_vars), function(i) {
      if (!is.na(idx[i])) mf_pv[[idx[i]]] else tt_vars[[i]]
    })
    attr(tt, "predvars") <- as.call(c(as.name("list"), pv_list))
    if (!is.null(mf_dc)) {
      dc <- mf_dc[tt_keys]
      names(dc) <- tt_keys
      if (any(!is.na(dc))) {
        attr(tt, "dataClasses") <- dc[!is.na(dc)]
      }
    }
  }
  tt
}


# Internal: evaluate the offset(s) of one model part. Each part's own `terms`
# object carries an "offset" attribute indexing into its "variables", keeping
# mean and dispersion offsets separate.
.simplex_offset <- function(tt, data) {
  idx <- attr(tt, "offset")
  if (is.null(idx) || !length(idx)) return(NULL)
  vars <- attr(tt, "variables")
  env <- environment(tt)
  if (is.null(env)) env <- parent.frame()
  vals <- lapply(idx, function(i) {
    call_i <- vars[[i + 1L]]
    nm <- deparse1(call_i)
    v <- if (!is.null(data[[nm]])) data[[nm]] else eval(call_i, data, env)
    as.numeric(v)
  })
  Reduce(`+`, vals)
}


# Internal: validate an offset against the number of rows it must align with.
.simplex_check_offset <- function(off, n, what) {
  if (is.null(off)) return(NULL)
  if (length(off) == 1L) off <- rep(off, n)
  if (length(off) != n) {
    stop("The ", what, " offset has length ", length(off), " but the model has ",
         n, " observation(s).", call. = FALSE)
  }
  if (any(!is.finite(off))) {
    stop("The ", what, " offset contains non-finite values.", call. = FALSE)
  }
  as.numeric(off)
}


# Internal helper: build one shared model frame so that subset handling, NA
# handling, factors and contrasts are aligned across the mean and dispersion
# components. Uses the Formula package for multi-part formulas.
.build_simplex_matrices <- function(formula, data, subset = NULL,
                                    na.action = stats::na.omit,
                                    weights = NULL) {
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required. Install it with install.packages('Formula').",
         call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula such as y ~ x1 + x2 | z1 + z2.", call. = FALSE)
  }

  fml <- Formula::Formula(formula)
  dims <- length(fml)

  if (dims[1L] != 1L) {
    stop("The model must contain exactly one response component.", call. = FALSE)
  }
  if (dims[2L] < 1L || dims[2L] > 2L) {
    stop("Use one or two RHS components: y ~ mean_terms | dispersion_terms.", call. = FALSE)
  }

  mf <- .simplex_model_frame(fml, data = data, subset = subset,
                             na.action = na.action, weights = weights)
  if (nrow(mf) == 0L) {
    stop("0 (non-NA) cases.", call. = FALSE)
  }

  response <- Formula::model.part(fml, data = mf, lhs = 1L, drop = TRUE)
  X <- stats::model.matrix(fml, data = mf, rhs = 1L)

  mf_terms <- stats::terms(mf)
  terms_mean <- .simplex_attach_predvars(stats::terms(fml, rhs = 1L), mf_terms)

  if (dims[2L] == 2L) {
    Z <- stats::model.matrix(fml, data = mf, rhs = 2L)
    terms_dispersion <- .simplex_attach_predvars(stats::terms(fml, rhs = 2L), mf_terms)
  } else {
    Z <- matrix(
      1.0,
      nrow = nrow(X),
      ncol = 1L,
      dimnames = list(rownames(X), "(Intercept)")
    )
    terms_dispersion <- stats::terms(~ 1)
  }

  if (anyNA(X) || anyNA(Z)) {
    stop("Missing values in predictors are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }

  if (!is.numeric(response)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  response <- as.numeric(response)
  if (any(!is.finite(response)) || any(response <= 0 | response >= 1)) {
    stop("All response values must be finite and strictly inside (0, 1).", call. = FALSE)
  }

  storage.mode(X) <- "double"
  storage.mode(Z) <- "double"

  n_obs <- nrow(X)
  offset_mu <- .simplex_check_offset(.simplex_offset(terms_mean, mf), n_obs, "mean")
  offset_phi <- .simplex_check_offset(.simplex_offset(terms_dispersion, mf),
                                      n_obs, "dispersion")
  w_obs <- .simplex_check_weights(stats::model.weights(mf), n_obs)

  list(
    formula = fml,
    model = mf,
    y = response,
    X = X,
    Z = Z,
    weights = w_obs,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    terms_mean = terms_mean,
    terms_dispersion = terms_dispersion,
    xlevels_mean = stats::.getXlevels(terms_mean, mf),
    xlevels_dispersion = if (dims[2L] == 2L) {
      stats::.getXlevels(terms_dispersion, mf)
    } else {
      list()
    },
    contrasts_mean = attr(X, "contrasts"),
    contrasts_dispersion = attr(Z, "contrasts"),
    has_dispersion_formula = dims[2L] == 2L
  )
}


# Internal helper: build prediction design matrices for `newdata` from the
# stored terms (with predvars), contrasts and xlevels of a fit.
#
# Uses stats::model.frame() per submodel with na.action = na.pass so that
# data-dependent bases (poly, scale, splines::ns/bs), constants (such as pi)
# and offsets are evaluated identically to the fit, and complete cases are
# harmonized across all requested parts.
.simplex_predict_design <- function(newdata, terms_list, contrasts_list,
                                    xlev_list, extra_vars = character(0)) {
  newdata <- .simplex_check_data(newdata)
  if (length(extra_vars)) {
    absent <- setdiff(extra_vars, names(newdata))
    if (length(absent)) {
      stop("Variable(s) required by the model are missing from 'newdata': ",
           paste(absent, collapse = ", "), ".", call. = FALSE)
    }
  }

  tms <- lapply(terms_list, stats::delete.response)
  n <- nrow(newdata)
  mfs <- lapply(seq_along(tms), function(i) {
    tryCatch(
      stats::model.frame(
        tms[[i]],
        data = newdata,
        na.action = stats::na.pass,
        xlev = xlev_list[[i]]
      ),
      error = function(e) {
        msg <- conditionMessage(e)
        m <- regexec("^object '([^']+)' not found$", msg)
        hit <- regmatches(msg, m)[[1L]]
        if (length(hit) == 2L) {
          stop("Variable(s) required by the model are missing from 'newdata': ",
               hit[2L], ".", call. = FALSE)
        }
        stop(e)
      }
    )
  })
  names(mfs) <- names(terms_list)

  keep <- if (length(mfs)) {
    Reduce("&", lapply(mfs, stats::complete.cases))
  } else {
    rep(TRUE, n)
  }

  frames <- if (all(keep)) {
    mfs
  } else {
    lapply(mfs, function(mf_i) mf_i[keep, , drop = FALSE])
  }

  matrices <- lapply(seq_along(tms), function(i) {
    mm <- stats::model.matrix(
      tms[[i]],
      data = frames[[i]],
      contrasts.arg = contrasts_list[[i]]
    )
    storage.mode(mm) <- "double"
    mm
  })
  names(matrices) <- names(terms_list)

  list(matrices = matrices, frames = frames, keep = keep, n = n)
}


# Internal helper: re-expand a prediction computed on the complete rows back to
# the full length of `newdata`, with NA where a row was dropped.
.simplex_expand <- function(values, keep) {
  if (all(keep)) return(values)
  out <- rep(NA_real_, length(keep))
  out[keep] <- values
  out
}


# Internal: detect columns of a design matrix that are aliased (linearly
# dependent on earlier columns). Uses a fast Cholesky check on crossprod(M) for
# well-conditioned full-rank designs and falls back to LINPACK pivoted QR for
# exact left-to-right aliasing detection matching stats::lm().
.simplex_aliased <- function(M) {
  p <- ncol(M)
  if (p == 0L) return(logical(0))
  if (nrow(M) >= p) {
    G <- crossprod(M)
    if (all(is.finite(G))) {
      ch <- tryCatch(suppressWarnings(chol(G, pivot = TRUE)), error = function(e) NULL)
      if (!is.null(ch) && attr(ch, "rank") == p) {
        rc <- tryCatch(rcond(G), error = function(e) 0)
        if (is.finite(rc) && rc > 1e-10) {
          return(rep(FALSE, p))
        }
      }
    }
  }
  qrM <- qr(M, tol = 1e-7, LAPACK = FALSE)
  aliased <- rep(TRUE, p)
  if (qrM$rank > 0L) aliased[qrM$pivot[seq_len(qrM$rank)]] <- FALSE
  aliased
}


# Internal: aliased columns judged from the rows with positive prior weight, as
# stats::glm() does.
.simplex_aliased_weighted <- function(M, weights = NULL) {
  if (!is.null(weights) && any(weights == 0)) {
    M <- M[weights > 0, , drop = FALSE]
  }
  .simplex_aliased(M)
}


# Internal: detect aliased columns of the mean design X and the dispersion
# design Z, warn naming them, and stop when a whole design is aliased. Shared by
# the fixed-effects, mixed-effects and GEE fitters.
.simplex_check_alias <- function(X, Z, weights = NULL) {
  alias_x <- .simplex_aliased_weighted(X, weights)
  alias_z <- .simplex_aliased_weighted(Z, weights)
  if (any(alias_x) || any(alias_z)) {
    warning("Design is rank deficient: ",
            paste(c(colnames(X)[alias_x], colnames(Z)[alias_z]),
                  collapse = ", "),
            " ", if (sum(alias_x, alias_z) == 1L) "is" else "are",
            " a linear combination of the other columns",
            if (!is.null(weights) && any(weights == 0)) {
              " in the rows with positive weight"
            },
            " and cannot be estimated. Coefficient(s) reported as NA.",
            call. = FALSE)
  }
  if (all(alias_x) || all(alias_z)) {
    stop("Every column of the ", if (all(alias_x)) "mean" else "dispersion",
         " design is aliased; the model has no estimable parameters.",
         call. = FALSE)
  }
  list(x = alias_x, z = alias_z)
}


# Internal helper: offset-aware, link-specific starting values c(beta, gamma).
.simplex_start <- function(y, X, Z, link, offset_mu = NULL, offset_phi = NULL,
                           n_threads = 1L, link.phi = "log", weights = NULL) {
  link_id <- unname(.simplex_links[[link]])
  disp_id <- .normalize_disp_link(link.phi)$id
  as.numeric(simplex_start_cpp(
    y = .as_double_fast(y),
    X = X,
    Z = Z,
    mean_link = link_id,
    off_mu_ = if (is.null(offset_mu) || !length(offset_mu)) NULL else .as_double_fast(offset_mu),
    off_phi_ = if (is.null(offset_phi) || !length(offset_phi)) NULL else .as_double_fast(offset_phi),
    n_threads = as.integer(n_threads),
    disp_link = disp_id,
    weights_ = if (is.null(weights) || !length(weights)) NULL else .as_double_fast(weights)
  ))
}


# Internal helper: REML starting values. The REML iterations start from the ML
# fit when it converges; with a constant dispersion and no dispersion offset, gamma starts at the
# closed-form REML estimate sum(w d) / (sum(w) - p) evaluated at the ML means.
.simplex_reml_start <- function(start, y, X, Z, link_spec, disp_spec, ctrl,
                                n_threads, off_mu, off_phi, w) {
  ml <- tryCatch(
    simplex_bfgs_cpp(
      start = start, y = y, X = X, Z = Z, mean_link = link_spec$id,
      maxit = ctrl$maxit, rel_tol = ctrl$rel_tol, grad_tol = ctrl$grad_tol,
      n_threads = n_threads, trace = FALSE, off_mu_ = off_mu,
      off_phi_ = off_phi, disp_link = disp_spec$id, weights_ = w
    ),
    error = function(e) NULL
  )
  if (is.null(ml) || !identical(as.integer(ml$convergence), 0L) ||
      !all(is.finite(ml$par))) {
    return(start)
  }
  start <- as.numeric(ml$par)

  p <- ncol(X)
  z1 <- if (ncol(Z) == 1L) Z[1L, 1L] else NA_real_
  constant_disp <- ncol(Z) == 1L && is.finite(z1) && z1 != 0 &&
    all(Z[, 1L] == z1) && !length(off_phi)
  if (constant_disp) {
    eta <- if (p > 0L) drop(X %*% start[seq_len(p)]) else rep(0, length(y))
    if (length(off_mu)) eta <- eta + off_mu
    mu <- simplex_linkinv(eta, link = link_spec$name)
    dev <- (y - mu)^2 / (y * (1 - y) * mu^2 * (1 - mu)^2)
    ww <- if (is.null(w)) rep(1, length(y)) else w
    phi <- sum(ww * dev) / (sum(ww) - p)
    eta_phi <- switch(disp_spec$name, log = log(phi), sqrt = sqrt(phi),
                      identity = phi)
    if (is.finite(eta_phi) && is.finite(phi) && phi > 0) {
      start[p + 1L] <- eta_phi / z1
    }
  }
  start
}


# Internal: ML fit with constant dispersion, as starting values c(beta, gamma) of
# a REML run. NULL when Z has no constant column or the fit does not converge.
.simplex_constant_disp_start <- function(start, y, X, Z, link_spec, disp_spec,
                                         ctrl, n_threads, off_mu, off_phi, w) {
  p <- ncol(X)
  rows <- if (is.null(w)) seq_along(y) else which(w > 0)
  is_const <- apply(Z[rows, , drop = FALSE], 2L, function(z) {
    z[1L] != 0 && all(z == z[1L])
  })
  j <- match(TRUE, is_const)
  if (is.na(j)) return(NULL)
  res <- tryCatch(
    simplex_bfgs_cpp(
      start = start[c(seq_len(p), p + j)], y = y, X = X, Z = Z[, j, drop = FALSE],
      mean_link = link_spec$id, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
      grad_tol = ctrl$grad_tol, n_threads = n_threads, trace = FALSE,
      off_mu_ = off_mu, off_phi_ = off_phi, disp_link = disp_spec$id, weights_ = w
    ),
    error = function(e) NULL
  )
  if (is.null(res) || !identical(as.integer(res$convergence), 0L)) return(NULL)
  out <- numeric(p + ncol(Z))
  out[c(seq_len(p), p + j)] <- as.numeric(res$par)
  out
}


# Internal: run the REML optimizer from each starting vector. The restricted
# likelihood can have several local maxima and can be unbounded near a singular
# mean information matrix. With `all = TRUE` every start is run and the converged
# run with the largest restricted log-likelihood is returned (the first one in a
# tie); with `all = FALSE` the first converged run is returned. When no run
# converges, the start given by `fallback()` is tried. Failing that, the run closest to stationarity (smallest gradient of the scaled
# problem) is returned; an error is raised only if no run produced estimates.
.simplex_reml_multistart <- function(run, starts, all = TRUE,
                                     fallback = function() NULL) {
  best <- NULL
  fits <- list()
  errs <- character(0)
  tried <- list()
  for (i in seq_len(length(starts) + 1L)) {
    last <- i > length(starts)
    if (last && !is.null(best)) break
    st <- if (last) fallback() else starts[[i]]
    if (is.null(st) || any(vapply(tried, identical, logical(1), st))) next
    tried <- c(tried, list(st))
    res <- tryCatch(run(st), error = function(e) {
      errs <<- c(errs, conditionMessage(e))
      NULL
    })
    if (is.null(res)) next
    if (identical(as.integer(res$convergence), 0L)) {
      if (!all) return(res)
      tie <- 1e-8 * (1 + abs(res$reml_value))
      if (is.null(best) || res$reml_value < best$reml_value - tie) best <- res
    }
    fits <- c(fits, list(res))
  }
  if (!is.null(best)) return(best)
  if (!length(fits)) stop(errs[1L], call. = FALSE)
  g <- vapply(fits, function(f) f$max_scaled_gradient, numeric(1))
  g[!is.finite(g)] <- Inf
  fits[[which.min(g)]]
}


# Internal: detect a fitted dispersion that collapses toward zero. Returns NULL
# when there is none, otherwise `note` (text for the user) and `unbounded`
# (affine dispersion predictor at zero: the log-likelihood has no maximum).
.simplex_dispersion_collapse <- function(phi, eta_phi, link.phi,
                                         weights = NULL) {
  keep <- is.finite(phi) & is.finite(eta_phi)
  if (!is.null(weights)) keep <- keep & weights > 0
  phi <- phi[keep]
  eta_phi <- eta_phi[keep]
  if (length(phi) < 2L) return(NULL)
  affine <- link.phi %in% c("sqrt", "identity")
  at_zero <- if (affine) {
    eta_phi < sqrt(.Machine$double.eps) * max(eta_phi)
  } else {
    rep(FALSE, length(phi))
  }
  hit <- at_zero | phi < 1e-10 * max(phi)
  if (!any(hit)) return(NULL)
  list(
    unbounded = any(at_zero),
    note = paste0(
      "The fitted dispersion collapses toward 0 at ", sum(hit),
      " observation(s) (min phi = ", format(min(phi), digits = 3),
      ", max phi = ", format(max(phi), digits = 3), "): ",
      if (affine) {
        paste0("the likelihood is unbounded as the dispersion linear ",
               "predictor approaches 0. Consider a simpler dispersion ",
               "submodel or link.phi = \"log\".")
      } else {
        paste0("the likelihood can be unbounded when observations are fitted ",
               "almost exactly. Consider a simpler dispersion submodel.")
      }
    )
  )
}


# Internal core fitter shared by fastsimplexreg() and fastsimplexreg.fit().
.simplex_fit_core <- function(
    y, X, Z, link_spec, start, ctrl, n_threads,
    inference, information, offset_mu, offset_phi, trace,
    obs_names = NULL, what = "fastsimplexreg()",
    disp_spec = .normalize_disp_link("log"),
    type = "ML",
    weights = NULL) {

  w <- if (is.null(weights)) NULL else .as_double_fast(weights)
  alias <- .simplex_check_alias(X, Z, w)
  alias_x <- alias$x
  alias_z <- alias$z
  X_full <- X
  Z_full <- Z
  X_est <- X[, !alias_x, drop = FALSE]
  Z_est <- Z[, !alias_z, drop = FALSE]
  p <- ncol(X_est)
  q <- ncol(Z_est)

  off_mu <- if (is.null(offset_mu)) numeric(0) else offset_mu
  off_phi <- if (is.null(offset_phi)) numeric(0) else offset_phi

  if (type == "REML") {
    # The restricted likelihood has the term ((sum(w) - p) / 2) log(phi), so it
    # is unbounded or flat unless the weights exceed the mean coefficients.
    sum_w <- if (is.null(w)) length(y) else sum(w)
    n_pos <- if (is.null(w)) length(y) else sum(w > 0)
    if (!(sum_w - p > 0) || n_pos <= p) {
      stop("REML is undefined here: the sum of the prior weights (",
           format(sum_w), ") and the number of observations with positive ",
           "weight (", n_pos, ") must exceed the number of estimable mean ",
           "coefficients (", p, "). Use type = \"ML\".", call. = FALSE)
    }
  }

  user_start <- !is.null(start)
  if (is.null(start)) {
    start <- .simplex_start(
      y, X_est, Z_est,
      link = link_spec$name,
      offset_mu = offset_mu,
      offset_phi = offset_phi,
      n_threads = n_threads,
      link.phi = disp_spec$name,
      weights = w
    )
  } else {
    start <- as.numeric(start)
  }
  if (length(start) != p + q || any(!is.finite(start))) {
    stop("'start' must be a finite numeric vector of length ncol(X) + ncol(Z).",
         call. = FALSE)
  }

  if (type == "REML") {
    run_reml <- function(st) {
      simplex_reml_cpp(
        start = st,
        y = y,
        X = X_est,
        Z = Z_est,
        mean_link = link_spec$id,
        maxit = ctrl$maxit,
        rel_tol = ctrl$rel_tol,
        grad_tol = ctrl$grad_tol,
        n_threads = n_threads,
        trace = isTRUE(trace),
        off_mu_ = off_mu,
        off_phi_ = off_phi,
        disp_link = disp_spec$id,
        weights_ = w
      )
    }
    opt <- if (user_start) {
      run_reml(start)
    } else {
      .simplex_reml_multistart(
        run_reml,
        starts = list(
          .simplex_reml_start(start, y, X_est, Z_est, link_spec, disp_spec,
                              ctrl, n_threads, off_mu, off_phi, w),
          start
        ),
        # Multiple stationary points are mainly a small-sample feature.
        all = n_pos <= 200L,
        fallback = function() {
          .simplex_constant_disp_start(start, y, X_est, Z_est, link_spec,
                                       disp_spec, ctrl, n_threads, off_mu,
                                       off_phi, w)
        }
      )
    }
    reml_logLik <- -as.numeric(opt$reml_value)
  } else {
    opt <- simplex_bfgs_cpp(
      start = start,
      y = y,
      X = X_est,
      Z = Z_est,
      mean_link = link_spec$id,
      maxit = ctrl$maxit,
      rel_tol = ctrl$rel_tol,
      grad_tol = ctrl$grad_tol,
      n_threads = n_threads,
      trace = isTRUE(trace),
      off_mu_ = off_mu,
      off_phi_ = off_phi,
      disp_link = disp_spec$id,
      weights_ = w
    )
    reml_logLik <- NULL
  }

  theta_est <- as.numeric(opt$par)
  est_names <- .simplex_par_names(colnames(X_est), colnames(Z_est))
  names(theta_est) <- est_names

  aliased <- c(alias_x, alias_z)
  names(aliased) <- .simplex_par_names(colnames(X_full), colnames(Z_full))
  p_full <- ncol(X_full)
  q_full <- ncol(Z_full)

  pred <- simplex_predict_cpp(
    theta_est, X_est, Z_est,
    mean_link = link_spec$id,
    off_mu_ = off_mu,
    off_phi_ = off_phi,
    n_threads = n_threads,
    disp_link = disp_spec$id
  )
  logLik_value <- -as.numeric(opt$value)
  k <- length(theta_est)
  # Zero-weight observations are not counted, as in stats::glm().
  n <- if (is.null(w)) length(y) else sum(w > 0)

  conv_code <- as.integer(opt$convergence)
  conv_msg <- as.character(opt$message)
  collapse <- .simplex_dispersion_collapse(
    phi = as.numeric(pred$phi), eta_phi = as.numeric(pred$eta_phi),
    link.phi = disp_spec$name, weights = w
  )
  if (!is.null(collapse)) {
    # An affine dispersion predictor that reaches zero has no interior maximum.
    if (collapse$unbounded && conv_code == 0L) conv_code <- 2L
    if (conv_code == 0L) {
      warning(what, ": ", collapse$note, call. = FALSE)
    } else {
      conv_msg <- paste(conv_msg, collapse$note)
    }
  }
  converged <- conv_code == 0L
  if (!converged) {
    warning(what, " did not converge (code ", conv_code, ": ", conv_msg,
            "). Estimates and standard errors are unreliable.", call. = FALSE)
  }

  vc <- NULL
  se <- stats::setNames(rep(NA_real_, k), est_names)
  hessian <- NULL
  vcov_rank <- NA_integer_
  vcov_pseudo <- NA
  vcov_eigenvalues <- NULL
  vcov_condition <- NA_real_

  if (isTRUE(inference) && converged) {
    if (information == "expected") {
      hessian <- simplex_expected_info_cpp(
        eta_mu = as.numeric(pred$eta_mu),
        eta_phi = as.numeric(pred$eta_phi),
        X = X_est,
        Z = Z_est,
        mean_link = link_spec$id,
        n_threads = n_threads,
        disp_link = disp_spec$id,
        weights_ = w
      )
    } else if (!is.null(opt$hessian_obs) &&
               is.matrix(opt$hessian_obs) &&
               nrow(opt$hessian_obs) == k &&
               ncol(opt$hessian_obs) == k) {
      hessian <- opt$hessian_obs
    } else {
      hessian <- simplex_hessian_cpp(
        theta = theta_est,
        y = y,
        X = X_est,
        Z = Z_est,
        mean_link = link_spec$id,
        n_threads = n_threads,
        off_mu_ = off_mu,
        off_phi_ = off_phi,
        disp_link = disp_spec$id,
        weights_ = w
      )
    }
    dimnames(hessian) <- list(est_names, est_names)

    inf <- .simplex_vcov(hessian, est_names, what = what,
                         reml = type == "REML")
    vc <- inf$vcov
    se <- inf$se
    vcov_rank <- inf$rank
    vcov_pseudo <- inf$pseudo
    vcov_eigenvalues <- inf$eigenvalues
    vcov_condition <- inf$condition
  }

  theta <- theta_est
  if (any(aliased)) {
    theta <- stats::setNames(rep(NA_real_, length(aliased)), names(aliased))
    theta[!aliased] <- theta_est
    se_full <- stats::setNames(rep(NA_real_, length(aliased)), names(aliased))
    se_full[!aliased] <- se
    se <- se_full
  }

  .warn_saturated(opt$n_saturated, n, what = what)

  coefficients <- list(
    mean = stats::setNames(theta[seq_len(p_full)], colnames(X_full)),
    dispersion = stats::setNames(theta[p_full + seq_len(q_full)], colnames(Z_full))
  )

  mu_hat <- as.numeric(pred$mu)
  phi_hat <- as.numeric(pred$phi)
  eta_mu_hat <- as.numeric(pred$eta_mu)
  eta_phi_hat <- as.numeric(pred$eta_phi)
  resid_hat <- y - mu_hat
  pseudo_r2 <- .simplex_pseudo_r2(
    y = y,
    eta_mu = eta_mu_hat,
    link = link_spec$name,
    n_threads = n_threads,
    weights = w
  )
  prior_weights <- w
  if (!is.null(obs_names)) {
    names(mu_hat) <- obs_names
    names(phi_hat) <- obs_names
    names(eta_mu_hat) <- obs_names
    names(eta_phi_hat) <- obs_names
    names(resid_hat) <- obs_names
    if (!is.null(prior_weights)) names(prior_weights) <- obs_names
  }

  list(
    link = list(mean = link_spec$name, dispersion = disp_spec$name),
    estimation_type = type,
    reml_logLik = reml_logLik,
    prior.weights = prior_weights,
    coefficients = coefficients,
    par = theta,
    aliased = aliased,
    standard_errors = stats::setNames(se, names(theta)),
    vcov = vc,
    vcov_rank = vcov_rank,
    vcov_pseudo = vcov_pseudo,
    vcov_eigenvalues = vcov_eigenvalues,
    vcov_condition = vcov_condition,
    n_saturated = as.integer(opt$n_saturated),
    hessian = hessian,
    inference = isTRUE(inference),
    information = information,
    fitted.values = mu_hat,
    dispersion.values = phi_hat,
    linear.predictors = list(
      mean = eta_mu_hat,
      dispersion = eta_phi_hat
    ),
    residuals = resid_hat,
    pseudo.r.squared = pseudo_r2,
    logLik = logLik_value,
    AIC = -2 * logLik_value + 2 * k,
    BIC = -2 * logLik_value + log(n) * k,
    nobs = n,
    df.residual = n - k,
    convergence = conv_code,
    message = conv_msg,
    iterations = as.integer(opt$iterations),
    function_evaluations = as.integer(opt$function_evaluations),
    gradient_evaluations = as.integer(opt$gradient_evaluations),
    gradient = stats::setNames(as.numeric(opt$gradient), est_names),
    offset = list(mean = offset_mu, dispersion = offset_phi),
    n_threads = n_threads
  )
}


#' @title Fit a Fast Simplex Regression with Variable Dispersion
#'
#' @description
#' Fits, by maximum likelihood, a simplex regression model with separate
#' submodels for the mean and the dispersion. The formula interface uses the
#' multi-part formulas of the \pkg{Formula} package:
#'
#' `y ~ x1 + x2 | z1 + z2`
#'
#' The first right-hand side component models the mean \eqn{\mu}; the second
#' component models the dispersion \eqn{\phi}. When the second component is
#' omitted, as in `y ~ x1 + x2`, the dispersion is constant (equivalent to
#' `| 1`). A low-level matrix interface, `fastsimplexreg.fit()`, is also
#' provided for direct calls without formula parsing.
#'
#' The mean supports the `logit`, `probit`, `cloglog`, `neglog` (`loglog`) and
#' `cauchit` links; the dispersion supports the `log` (default), `sqrt` and
#' `identity` links. Estimation defaults to maximum likelihood (`type = "ML"`)
#' with optional restricted maximum likelihood (`type = "REML"`) for
#' small-sample dispersion bias reduction. The log-likelihood, analytic score,
#' analytic observed and expected information matrices, link transformations and
#' native optimizer run entirely in C++ with optional OpenMP parallelism.
#'
#' @details
#' With prior weights \eqn{w_i}, the log-likelihood is
#' \eqn{\ell(\beta, \gamma) = \sum_i w_i \{-\frac{1}{2}\log(2\pi\phi_i) -
#' \frac{3}{2}\log[y_i(1 - y_i)] - d(y_i; \mu_i)/(2\phi_i)\}}, with unit
#' deviance \eqn{d(y; \mu) = (y - \mu)^2 / \{y(1 - y)\mu^2(1 - \mu)^2\}}.
#'
#' **REML.** With `type = "REML"`, the dispersion coefficients maximize the
#' Cox--Reid (1987) adjusted profile log-likelihood
#' \deqn{\ell_R(\gamma) = \ell(\hat\beta_\gamma, \gamma) -
#'   \frac{1}{2} \log\det J_{\beta\beta}(\hat\beta_\gamma, \gamma),}
#' where \eqn{\hat\beta_\gamma} is the maximum likelihood estimate of
#' \eqn{\beta} for fixed \eqn{\gamma} and
#' \deqn{J_{\beta\beta} = -\frac{\partial^2 \ell}{\partial\beta\,
#'   \partial\beta^\top} = X^\top \mathrm{diag}\{w_i c_i / \phi_i\} X,
#'   \qquad c_i = \frac{1}{2} \frac{\partial^2 d(y_i; \mu_i)}{\partial
#'   \eta_i^2} = \frac{1}{2}\{d_{\mu\mu}(\mu_i')^2 + d_\mu \mu_i''\},}
#' is the observed information of the mean coefficients (\eqn{\mu_i'} and
#' \eqn{\mu_i''} are derivatives of the inverse mean link). The mean and
#' dispersion parameters are orthogonal, so the adjustment accounts for the
#' \eqn{p} estimable mean coefficients. The reported mean coefficients are
#' \eqn{\hat\beta_{\hat\gamma}}. \eqn{\ell_R} is maximized by BFGS on its
#' analytic gradient, which includes the dependence of \eqn{\hat\beta_\gamma}
#' on \eqn{\gamma}. \eqn{\ell_R} is defined only where
#' \eqn{J_{\beta\beta}} is positive definite, and it can be unbounded above
#' near dispersion values where \eqn{J_{\beta\beta}} becomes singular, so the
#' reported estimate is an interior local maximum of \eqn{\ell_R}. Trial
#' points where \eqn{J_{\beta\beta}} is not positive definite are rejected by
#' the line search. Unless `start` is supplied, the optimizer starts from the
#' maximum likelihood estimates and, if that run does not converge, restarts
#' from the default starting values and then from the maximum likelihood fit with
#' constant dispersion; when no run reaches a stationary point, the fit is
#' returned with `convergence = 2`. With at most 200
#' observations of positive weight, the first two runs are always made and the stationary
#' point with the larger \eqn{\ell_R} is returned. Other local maxima can exist;
#' supply `start` to check for them.
#'
#' **Units of the covariates.** The optimizer works with the columns of both
#' design matrices divided by their root mean squares, and all results are
#' returned in the original units. Multiplying a covariate by \eqn{s} divides its
#' coefficient and standard error by \eqn{s} and leaves the fitted values and the
#' log-likelihood unchanged. The restricted log-likelihood \eqn{\ell_R} contains
#' \eqn{\log\det J_{\beta\beta}} in the units of the data, so it decreases by
#' \eqn{\log s} when the covariate is in the mean submodel.
#'
#' **Convergence.** At the returned estimate, with gradient \eqn{g} and
#' Hessian \eqn{H} of the minimized objective (the negative log-likelihood or,
#' for the REML dispersion coefficients, \eqn{-\ell_R}), `convergence = 0`
#' means that the Newton decrement \eqn{g^\top H^{-1} g \le} `grad_tol` when
#' \eqn{H} is positive definite, and that \eqn{\max_j |g_j| \le} `grad_tol`,
#' with the columns of the designs scaled to unit root mean square, when it is
#' not. The Newton decrement does not depend on the units of the covariates; it
#' is proportional to the weights, as the information is. To first order,
#' \eqn{|\hat\theta_j - \theta^*_j| \le
#' (g^\top H^{-1} g)^{1/2}\,\mathrm{SE}(\hat\theta_j)}, with the standard
#' error from \eqn{H^{-1}}, so with a positive definite \eqn{H} the default
#' bounds the error by \eqn{10^{-3}} standard errors. Weights with a very small
#' sum give large standard errors and therefore a loose bound.
#' `convergence = 1` means that `maxit` iterations were used without meeting
#' this condition, and `convergence = 2` that the optimizer stopped at a
#' point that does not meet it; `message` states the final
#' \eqn{\max_j |g_j|} in the original units and the Newton decrement.
#'
#' With the `sqrt` and `identity` dispersion links, the likelihood is unbounded
#' when the dispersion linear predictor of an observation fitted almost exactly
#' can approach zero, and then no maximum likelihood estimate exists. A fitted
#' dispersion that collapses toward zero produces a warning; with these two
#' links it is also reported as `convergence = 2`.
#'
#' With constant dispersion (intercept-only dispersion submodel without a
#' dispersion offset), \eqn{J_{\beta\beta} \propto 1/\phi} and
#' \eqn{\hat\beta} does not depend on \eqn{\phi}, so the REML estimate has
#' the closed form
#' \deqn{\hat\phi_{\mathrm{REML}} = \frac{\sum_i w_i\, d(y_i;
#'   \hat\mu_i)}{\sum_i w_i - p},}
#' with \eqn{\hat\mu_i} the maximum likelihood fitted means. For REML fits,
#' standard errors come from the information matrix of \eqn{\ell} (observed
#' or expected, as set by `information`) evaluated at the REML estimates, and
#' `logLik`, `AIC` and `BIC` use \eqn{\ell} evaluated at the REML estimates,
#' which is not a maximized log-likelihood. `AIC()`, `BIC()` and `glance()`
#' warn for REML fits; compare models by AIC or BIC with `type = "ML"` fits.
#'
#' @param formula A multi-part formula, for example `y ~ x1 + x2 | z1 + z2`.
#'   Each part may carry its own `offset()` term: in
#'   `y ~ x1 + offset(a) | z1 + offset(b)`, `a` is added to the mean linear
#'   predictor and `b` to the dispersion linear predictor, each on its own link
#'   scale, and neither is estimated. The two are kept separate and are rebuilt
#'   from `newdata` in [predict.simplex_fast()].
#' @param data A `data.frame` (or object coercible to one) containing the
#'   response and covariates.
#' @param link Character string selecting the mean link: `"logit"`, `"probit"`,
#'   `"cloglog"`, `"neglog"`, `"loglog"` (alias for `"neglog"`) or `"cauchit"`.
#' @param start Optional numeric starting vector `c(beta, gamma)`. When `NULL`,
#'   offset-aware link-specific starting values are computed in C++. `beta` and
#'   `gamma` correspond to the non-aliased columns of `X` and `Z`.
#' @param maxit Integer; the maximum number of optimizer iterations.
#' @param rel_tol Numeric; tolerance on the relative change of the objective
#'   between iterations, \eqn{|f_{k-1} - f_k| / (1 + |f_{k-1}|)}.
#' @param grad_tol Numeric; convergence tolerance on the Newton decrement
#'   \eqn{g^\top H^{-1} g} when the Hessian \eqn{H} is positive definite, and on
#'   \eqn{\max_j |g_j|} otherwise (see Details).
#' @param n_threads Integer number of OpenMP threads. Use `0L` to request all
#'   threads available to the backend. Defaults to `1L` (serial). Results are
#'   reproducible for a fixed `n_threads`; across different thread counts,
#'   floating-point reduction order can introduce rounding-level differences.
#' @param inference Logical; if `TRUE`, computes the information matrix, the
#'   variance-covariance matrix and the standard errors.
#' @param information Character; which information matrix to invert for the
#'   standard errors. `"observed"` (default) uses the exact analytic observed
#'   information (negative Hessian of the log-likelihood), as recommended by
#'   Efron and Hinkley (1978). `"expected"` uses the
#'   exact closed-form Fisher information, which for the simplex distribution is
#'   block diagonal in \eqn{(\beta, \gamma)} and positive definite by
#'   construction.
#' @param trace Logical; if `TRUE`, prints optimizer progress. The gradient shown
#'   refers to covariates scaled to unit root mean square.
#' @param subset Optional expression selecting a subset of observations,
#'   evaluated inside `data` as in [stats::lm()] -- for example
#'   `subset = x1 > 0`. A plain index, logical or row-name vector also works.
#'   An `NA` in a logical subset drops that row.
#' @param na.action A function indicating how to handle missing values (such as
#'   [stats::na.omit()] or [stats::na.exclude()]).
#' @param model Logical; if `TRUE`, stores the model frame in the fitted object.
#' @param x Logical; if `TRUE`, stores the design matrices `X` and `Z`.
#' @param y Logical; if `TRUE`, stores the response in the fitted object. For
#'   `fastsimplexreg.fit()`, a numeric response vector strictly inside
#'   \eqn{(0, 1)}.
#' @param X For `fastsimplexreg.fit()`, numeric design matrix for the mean
#'   submodel.
#' @param Z For `fastsimplexreg.fit()`, optional numeric design matrix for the
#'   dispersion submodel. When `NULL`, a constant intercept column is used.
#' @param offset_mu,offset_phi For `fastsimplexreg.fit()`, optional numeric
#'   offset vectors for the mean and dispersion linear predictors.
#' @param control Optional control list created by [fastsimplexreg.control()].
#'   When supplied, its entries supply defaults for `maxit`, `rel_tol`,
#'   `grad_tol`, `n_threads`, `inference`, `information` and `trace` unless
#'   overridden by explicit arguments in the call.
#' @param link.phi Character string selecting the dispersion link: `"log"`
#'   (default), `"sqrt"` or `"identity"`.
#' @param type Character string selecting the estimation criterion: `"ML"`
#'   (default, maximum likelihood) or `"REML"` (Cox--Reid restricted maximum
#'   likelihood for the dispersion coefficients, based on the observed
#'   information of the mean coefficients; see Details).
#' @param weights Optional non-negative finite prior observation weights with
#'   strictly positive sum. In `fastsimplexreg()`, evaluated inside `data` first
#'   and then in the calling frame (matching [stats::lm()] and [stats::glm()])
#'   and aligned with `subset` and `na.action`. In `fastsimplexreg.fit()`, a
#'   numeric vector of length `length(y)`. A coefficient that cannot be estimated
#'   from the observations with positive weight is `NA`, as in [stats::glm()].
#'
#' @return For `fastsimplexreg()`, an object of S3 class `"simplex_fast"`: a
#'   list whose main components are `coefficients` (a list with `mean` and
#'   `dispersion` estimates), `par` (the full coefficient vector, with `NA` for
#'   aliased columns), `aliased`, `standard_errors`, `vcov`, `hessian`,
#'   `inference`, `information`, `fitted.values` (fitted means),
#'   `dispersion.values` (fitted dispersions), `linear.predictors`, `residuals`
#'   (response residuals), `pseudo.r.squared` (squared correlation between
#'   \eqn{g(y)} and \eqn{\hat\eta_\mu}, following Ferrari and Cribari-Neto,
#'   2004; `0` for intercept-only fits), `logLik`, `AIC`, `BIC`,
#'   `estimation_type` (`"ML"` or `"REML"`), `reml_logLik` (for `type = "REML"`,
#'   the restricted log-likelihood \eqn{\ell_R(\hat\gamma)} at the estimate, in
#'   the units of the data; `NULL` otherwise), `nobs` (number of observations with positive weight,
#'   also used by `df.residual` and `BIC`), `df.residual`, `convergence`,
#'   `message`, `iterations`, `gradient` and the stored `terms`/`design`
#'   metadata used for prediction. Inference diagnostics are also stored: `vcov_rank`, `vcov_pseudo`,
#'   `vcov_eigenvalues`, `vcov_condition` and `n_saturated`. Standard errors of
#'   unidentified parameters are `NA`, never `0`. For `type = "REML"`,
#'   `logLik`, `AIC` and `BIC` are computed from the log-likelihood evaluated
#'   at the REML estimates, not from the maximized log-likelihood.
#'
#'   For `fastsimplexreg.fit()`, a plain list containing the estimation and
#'   inference components without formula/model-frame metadata.
#'
#' @references
#' Barndorff-Nielsen, O. E. and Jorgensen, B. (1991).
#' Some parametric models on the simplex.
#' *Journal of Multivariate Analysis*, **39**(1), 106--116.
#' \doi{10.1016/0047-259X(91)90008-P}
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
#' Zhang, P., Qiu, Z. and Shi, C. (2016).
#' simplexreg: An R Package for Regression Analysis of Proportional Data Using
#' the Simplex Distribution.
#' *Journal of Statistical Software*, **71**(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' Efron, B. and Hinkley, D. V. (1978).
#' Assessing the accuracy of the maximum likelihood estimator: observed versus
#' expected Fisher information.
#' *Biometrika*, **65**(3), 457--483.
#' \doi{10.1093/biomet/65.3.457}
#'
#' @seealso [fastsimplexreg.control()], [dsimplex()], [rsimplex()],
#'   [simplex_linkinv()], [predict.simplex_fast()], [summary.simplex_fast()]
#'
#' @examples
#' # Simulated data with variable dispersion.
#' set.seed(123)
#' n <- 500
#' dat <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4), z1 = rnorm(n))
#' mu <- simplex_linkinv(-0.4 + 0.8 * dat$x1 - 0.5 * dat$x2, link = "logit")
#' phi <- exp(-1 + 0.6 * dat$z1)
#' dat$y <- rsimplex(n, mu, phi)
#'
#' fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, link = "logit",
#'                       n_threads = 1L)
#' summary(fit)
#' coef(fit)
#' head(predict(fit, type = "both"))
#'
#' # Low-level matrix interface.
#' X <- model.matrix(~ x1 + x2, data = dat)
#' Z <- model.matrix(~ z1, data = dat)
#' raw_fit <- fastsimplexreg.fit(dat$y, X, Z, link = "logit")
#' raw_fit$coefficients
#'
#' # Real data: reading accuracy from the 'betareg' package.
#' if (requireNamespace("betareg", quietly = TRUE)) {
#'   data("ReadingSkills", package = "betareg")
#'   rs <- fastsimplexreg(accuracy ~ dyslexia + iq | dyslexia,
#'                        data = ReadingSkills, link = "logit")
#'   summary(rs)
#' }
#'
#' @export
fastsimplexreg <- function(
    formula,
    data,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    start = NULL,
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
    control = NULL,
    link.phi = c("log", "sqrt", "identity"),
    type = c("ML", "REML"),
    weights = NULL) {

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
  data <- .simplex_check_data(data)

  subset_idx <- .simplex_eval_subset(substitute(subset), data, parent.frame())
  weights_vec <- .simplex_eval_weights(substitute(weights), data, parent.frame())
  design <- .build_simplex_matrices(
    formula = formula,
    data = data,
    subset = subset_idx,
    na.action = na.action,
    weights = weights_vec
  )

  obs_names <- rownames(design$model)
  core <- .simplex_fit_core(
    y = design$y,
    X = design$X,
    Z = design$Z,
    link_spec = link_spec,
    start = start,
    ctrl = ctrl,
    n_threads = n_threads,
    inference = inference,
    information = information,
    offset_mu = design$offset_mu,
    offset_phi = design$offset_phi,
    trace = trace,
    obs_names = obs_names,
    what = "fastsimplexreg()",
    disp_spec = disp_spec,
    type = type,
    weights = design$weights
  )

  na_act <- attr(design$model, "na.action")

  out <- c(
    list(
      call = match.call(),
      formula = design$formula
    ),
    core,
    list(
      na.action = na_act,
      terms = list(mean = design$terms_mean, dispersion = design$terms_dispersion),
      design = design[c(
        "terms_mean",
        "terms_dispersion",
        "xlevels_mean",
        "xlevels_dispersion",
        "contrasts_mean",
        "contrasts_dispersion",
        "has_dispersion_formula"
      )]
    )
  )

  if (isTRUE(model)) out$model <- design$model
  if (isTRUE(x)) out$x <- list(mean = design$X, dispersion = design$Z)
  if (isTRUE(y)) out$y <- design$y

  structure(out, class = "simplex_fast")
}


#' @rdname fastsimplexreg
#' @export
fastsimplexreg.fit <- function(
    y,
    X,
    Z = NULL,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    start = NULL,
    maxit = 300L,
    rel_tol = 1e-9,
    grad_tol = 1e-6,
    n_threads = 1L,
    inference = TRUE,
    information = c("observed", "expected"),
    offset_mu = NULL,
    offset_phi = NULL,
    trace = FALSE,
    control = NULL,
    link.phi = c("log", "sqrt", "identity"),
    type = c("ML", "REML"),
    weights = NULL) {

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

  if (!is.numeric(y) || length(y) == 0L) {
    stop("'y' must be a non-empty numeric vector.", call. = FALSE)
  }
  y <- as.numeric(y)
  n <- length(y)
  if (any(!is.finite(y)) || any(y <= 0 | y >= 1)) {
    stop("All response values must be finite and strictly inside (0, 1).", call. = FALSE)
  }

  if (!is.matrix(X)) X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X) != n || ncol(X) < 1L) {
    stop("'X' must be a numeric matrix with nrow(X) == length(y) and at least one column.",
         call. = FALSE)
  }
  if (anyNA(X)) {
    stop("Missing values in predictors are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }
  if (!all(is.finite(X))) {
    stop("Design matrix 'X' must contain only finite values.", call. = FALSE)
  }
  storage.mode(X) <- "double"
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("X", seq_len(ncol(X)))
  }

  if (is.null(Z)) {
    Z <- matrix(1.0, nrow = n, ncol = 1L,
                dimnames = list(rownames(X), "(Intercept)"))
  } else {
    if (!is.matrix(Z)) Z <- as.matrix(Z)
    if (!is.numeric(Z) || nrow(Z) != n || ncol(Z) < 1L) {
      stop("'Z' must be a numeric matrix with nrow(Z) == length(y) and at least one column.",
           call. = FALSE)
    }
    if (anyNA(Z)) {
      stop("Missing values in predictors are not supported; use na.omit or na.exclude.",
           call. = FALSE)
    }
    if (!all(is.finite(Z))) {
      stop("Design matrix 'Z' must contain only finite values.", call. = FALSE)
    }
    storage.mode(Z) <- "double"
    if (is.null(colnames(Z))) {
      colnames(Z) <- paste0("Z", seq_len(ncol(Z)))
    }
  }

  offset_mu <- .simplex_check_offset(offset_mu, n, "mean")
  offset_phi <- .simplex_check_offset(offset_phi, n, "dispersion")
  weights <- .simplex_check_weights(weights, n)

  .simplex_fit_core(
    y = y,
    X = X,
    Z = Z,
    link_spec = link_spec,
    start = start,
    ctrl = ctrl,
    n_threads = n_threads,
    inference = inference,
    information = information,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    trace = trace,
    obs_names = rownames(X),
    what = "fastsimplexreg.fit()",
    disp_spec = disp_spec,
    type = type,
    weights = weights
  )
}
