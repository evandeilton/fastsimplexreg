# inference.R
# Fail-safe covariance construction, expected information, residuals,
# diagnostics, Wald confidence intervals and likelihood-ratio tables shared
# across fixed-effects and mixed-effects simplex regression fits.

# Internal: eigen-based fail-safe inverse of an information matrix.
# Returns a list with `vcov`, `se`, `rank`, `eigenvalues`, `condition` and
# `pseudo` (TRUE when the plain inverse was not usable and a Moore-Penrose
# pseudo-inverse was taken).
#
# The rank test is performed on the equilibrated matrix D^-1 H D^-1 with
# D = diag(sqrt(diag(H))) (correlation scale) so that differing parameter scales
# across links do not trigger false rank-deficiency diagnostics.
.simplex_vcov <- function(hessian, par_names, what = "fastsimplexreg()") {
  d <- nrow(hessian)
  H <- 0.5 * (hessian + t(hessian))

  if (anyNA(H) || !all(is.finite(H))) {
    warning(what, ": the information matrix contains non-finite ",
            "entries; no standard errors can be computed.", call. = FALSE)
    vc <- matrix(NA_real_, d, d, dimnames = list(par_names, par_names))
    return(list(vcov = vc, se = stats::setNames(rep(NA_real_, d), par_names),
                rank = NA_integer_, eigenvalues = rep(NA_real_, d),
                condition = NA_real_, pseudo = TRUE))
  }

  dg <- diag(H)
  scaled <- all(is.finite(dg)) && all(dg > 0)
  sc <- if (scaled) sqrt(dg) else rep(1, d)
  Hs <- H / outer(sc, sc)

  eg <- eigen(Hs, symmetric = TRUE)
  lambda <- eg$values
  V <- eg$vectors

  tol <- sqrt(.Machine$double.eps) * max(abs(lambda), 1)

  keep <- lambda > tol
  negative <- lambda < -tol
  rank <- sum(keep)
  condition <- if (rank == d) max(lambda) / min(lambda) else Inf

  inv_lambda <- numeric(d)
  inv_lambda[keep] <- 1 / lambda[keep]
  vc <- V %*% (inv_lambda * t(V))
  vc <- vc / outer(sc, sc)
  vc <- 0.5 * (vc + t(vc))
  dimnames(vc) <- list(par_names, par_names)

  affected <- rep(FALSE, d)
  if (any(!keep)) {
    loading <- sqrt(rowSums(V[, !keep, drop = FALSE]^2))
    affected <- loading > 1e-6
  }

  variance <- diag(vc)
  se <- rep(NA_real_, d)
  ok <- is.finite(variance) & variance > 0 & !affected
  se[ok] <- sqrt(variance[ok])
  names(se) <- par_names

  if (any(negative)) {
    warning(what, ": the information matrix is not positive definite (",
            sum(negative), " negative eigenvalue(s) on the correlation scale, ",
            "smallest = ", format(min(lambda), digits = 3),
            "). The optimizer did not reach a maximum, so the covariance matrix ",
            "is not a valid variance estimate; standard errors for ",
            paste(unique(par_names[affected]), collapse = ", "),
            " are reported as NA.", call. = FALSE)
  } else if (rank < d) {
    warning(what, ": the information matrix is rank deficient (rank ",
            rank, " of ", d, "). Parameter(s) ",
            paste(unique(par_names[affected]), collapse = ", "),
            " are not identified by the data -- check for collinear covariates. ",
            "A Moore-Penrose pseudo-inverse was used and their standard errors ",
            "are NA.", call. = FALSE)
  } else if (is.finite(condition) && condition > 1 / sqrt(.Machine$double.eps)) {
    warning(what, ": the information matrix is ill-conditioned ",
            "(condition number ", format(condition, digits = 3),
            " on the correlation scale). The standard errors are valid but ",
            "large; the data identify some parameters only weakly.",
            call. = FALSE)
  }

  list(vcov = vc, se = se, rank = rank, eigenvalues = lambda,
       condition = condition, pseudo = rank < d)
}


# Internal: exact expected (Fisher) information for c(beta, gamma), computed in
# C++ with optional OpenMP parallelism. Because the simplex is a proper
# dispersion model, the beta and gamma blocks are orthogonal and the matrix is
# block diagonal.
.simplex_expected_info <- function(X, Z, eta_mu, eta_phi, link, n_threads = 1L,
                                   link.phi = "log", weights = NULL) {
  disp_id <- .normalize_disp_link(link.phi)$id
  w <- if (is.null(weights)) NULL else .as_double_fast(weights)
  simplex_expected_info_cpp(
    eta_mu = .as_double_fast(eta_mu),
    eta_phi = .as_double_fast(eta_phi),
    X = X,
    Z = Z,
    mean_link = unname(.simplex_links[[link]]),
    n_threads = as.integer(n_threads),
    disp_link = disp_id,
    weights_ = w
  )
}


# Internal: residuals on the complete rows only. The residuals() methods wrap
# this in .simplex_pad(); internal consumers (plot, summary) use it directly so
# that they stay aligned with fitted.values, which is never padded.
.simplex_resid_raw <- function(object, type) {
  type_map <- c(
    quantile = 1L,
    response = 2L,
    pearson = 3L,
    deviance = 4L,
    stdPerr = 5L,
    stdscor = 6L,
    adjvar = 7L
  )
  type_id <- unname(type_map[[type]])
  mu <- object$fitted.values
  y <- .simplex_response(object)
  phi <- object$dispersion.values
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
  res <- simplex_residuals_cpp(
    y = .as_double_fast(y),
    mu = .as_double_fast(mu),
    phi = .as_double_fast(phi),
    type_id = type_id,
    n_threads = nt,
    eta_mu_ = if (type_id == 7L) .as_double_fast(object$linear.predictors$mean) else NULL,
    mean_link = unname(.simplex_links[[object$link$mean]])
  )
  stats::setNames(res, names(mu))
}


# Internal: re-expand a per-observation vector over the rows removed by
# na.action, honoring na.exclude() while remaining a no-op under na.omit().
.simplex_pad <- function(object, values) {
  na_act <- object$na.action
  if (is.null(na_act)) return(values)
  stats::naresid(na_act, values)
}


# Internal: names for the full parameter vector. The dispersion block carries a
# "(phi)_" prefix so that coefficients appearing in both submodels (such as
# "(Intercept)") remain unambiguously addressable by name.
.simplex_par_names <- function(mean_names, disp_names) {
  c(mean_names, paste0("(phi)_", disp_names))
}


# Internal: number of estimable parameters of a fit. `par` keeps one slot per
# column of the full design with NA for aliased fixed-effect columns.
.simplex_n_est <- function(object) {
  al <- object[["aliased"]]
  length(object$par) - if (is.null(al)) 0L else sum(al)
}


# Internal: consistent error reporting when vcov() or confint() is requested on
# an object without an available covariance matrix.
.simplex_vcov_error <- function(object) {
  if (isFALSE(object$inference)) {
    stop("Covariance matrix was not computed. Refit with inference = TRUE.",
         call. = FALSE)
  }
  if (!is.null(object$convergence) && object$convergence != 0L) {
    stop("Model did not converge; covariance matrix is unavailable.",
         call. = FALSE)
  }
  stop("Covariance matrix is unavailable. Refit with inference = TRUE.",
       call. = FALSE)
}


# Internal: print stored inference and numerical-boundary diagnostics in
# summary() output.
.simplex_print_diagnostics <- function(x) {
  if (isFALSE(x$inference)) {
    cat("\nStandard errors: not computed (fitted with inference = FALSE).\n")
  } else if (isTRUE(x$no_inference) && !is.null(x$convergence) && x$convergence != 0L) {
    cat("\nStandard errors: not computed (model did not converge).\n")
  } else if (isTRUE(x$no_inference)) {
    cat("\nStandard errors: not computed.\n")
  }
  if (!is.null(x$aliased) && any(x$aliased)) {
    cat("\nAliased (not estimable): ",
        paste(names(x$aliased)[x$aliased], collapse = ", "), "\n", sep = "")
  }
  if (isTRUE(x$vcov_pseudo)) {
    cat("Information matrix: rank ", x$vcov_rank, " of ", x$npar,
        " (Moore-Penrose pseudo-inverse used).\n", sep = "")
  } else if (is.finite(x$vcov_condition) &&
             x$vcov_condition > 1 / sqrt(.Machine$double.eps)) {
    cat("Information matrix ill-conditioned (condition ",
        format(x$vcov_condition, digits = 3), " on the correlation scale).\n",
        sep = "")
  }
  if (!is.na(x$n_saturated) && x$n_saturated > 0L) {
    cat("Saturated observations: ", x$n_saturated, " of ", x$nobs,
        " hit the numerical boundary of the mean link.\n", sep = "")
  }
  invisible(NULL)
}


# Internal: resolve `parm` and `level` for confidence-interval builders.
# Supports numeric (including negative) indices and character names (preserving
# order and returning NA rows with a warning for unknown parameter names).
.simplex_resolve_parm <- function(est, parm, level, missing_parm) {
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly between 0 and 1.", call. = FALSE)
  }

  pnames <- names(est)
  if (missing_parm || is.null(parm)) {
    idx <- seq_along(est)
    row_names <- pnames
  } else if (is.numeric(parm)) {
    p_int <- as.integer(parm)
    if (!length(p_int) || anyNA(p_int) || any(abs(p_int) > length(est))) {
      stop("Invalid numeric parameter indices in 'parm'.", call. = FALSE)
    }
    idx <- seq_along(est)[p_int]
    if (!length(idx)) {
      stop("No valid parameters selected in 'parm'.", call. = FALSE)
    }
    row_names <- pnames[idx]
  } else {
    parm <- as.character(parm)
    if (!length(parm)) {
      stop("No valid parameters selected in 'parm'.", call. = FALSE)
    }
    idx <- match(parm, pnames)
    if (all(is.na(idx))) {
      stop("No valid parameters selected in 'parm'.", call. = FALSE)
    }
    if (anyNA(idx)) {
      warning("Unknown parameter(s) in 'parm': ",
              paste(unique(parm[is.na(idx)]), collapse = ", "), ".",
              call. = FALSE)
    }
    row_names <- parm
  }

  a <- (1 - level) / 2
  col_names <- paste0(format(100 * c(a, 1 - a), trim = TRUE, digits = 3), " %")
  list(idx = idx, row_names = row_names, col_names = col_names, a = a)
}


# Internal: shared Wald confidence-interval builder for both fit classes.
.simplex_confint <- function(est, se, parm, level, missing_parm) {
  spec <- .simplex_resolve_parm(est, parm, level, missing_parm)
  z <- stats::qnorm(1 - spec$a)
  ci <- cbind(est[spec$idx] - z * se[spec$idx], est[spec$idx] + z * se[spec$idx])
  colnames(ci) <- spec$col_names
  rownames(ci) <- spec$row_names
  ci
}


# Internal: solve the lower and upper profile-likelihood bounds for one
# estimable parameter `k_est` given an analytic-gradient NLL evaluator.
.simplex_profile_1d <- function(k_est, theta_hat, nll_hat, step_init, level,
                                eval_fn, par_name, repair_u = NULL) {
  d <- length(theta_hat)
  crit <- 0.5 * stats::qchisq(level, df = 1L)
  z_init <- stats::qnorm(0.5 * (1 + level))
  val0 <- theta_hat[k_est]

  nuis_env <- new.env(parent = emptyenv())
  nuis_env$u <- if (d > 1L) theta_hat[-k_est] else numeric(0)

  prof_nll <- function(val) {
    if (!is.finite(val)) return(Inf)
    if (d == 1L) {
      ev <- eval_fn(val)
      if (!isTRUE(ev$valid) || !is.finite(ev$value)) return(Inf)
      return(as.numeric(ev$value))
    }

    cache <- new.env(parent = emptyenv())
    cache$u <- NULL
    cache$ev <- NULL

    eval_u <- function(u) {
      if (!is.null(cache$u) && identical(u, cache$u)) return(cache$ev)
      th <- numeric(d)
      th[k_est] <- val
      th[-k_est] <- u
      ev <- eval_fn(th)
      cache$u <- u
      cache$ev <- ev
      ev
    }

    obj <- function(u) {
      ev <- eval_u(u)
      if (!isTRUE(ev$valid) || !is.finite(ev$value)) return(NA_real_)
      as.numeric(ev$value)
    }

    gr <- function(u) {
      ev <- eval_u(u)
      if (!isTRUE(ev$valid) || any(!is.finite(ev$gradient))) {
        return(rep(NA_real_, d - 1L))
      }
      as.numeric(ev$gradient[-k_est])
    }

    u_start <- nuis_env$u
    ev_init <- eval_u(u_start)
    if (!isTRUE(ev_init$valid) || !is.finite(ev_init$value)) {
      u_start <- theta_hat[-k_est]
      ev_init <- eval_u(u_start)
      if ((!isTRUE(ev_init$valid) || !is.finite(ev_init$value)) &&
          is.function(repair_u)) {
        u_rep <- repair_u(val, nuis_env$u)
        if (!is.null(u_rep)) {
          u_start <- u_rep
          ev_init <- eval_u(u_start)
        }
      }
      if (!isTRUE(ev_init$valid) || !is.finite(ev_init$value)) {
        return(Inf)
      }
    }

    opt <- tryCatch(
      suppressWarnings(stats::nlminb(
        start = u_start,
        objective = obj,
        gradient = gr,
        control = list(eval.max = 200L, iter.max = 150L, rel.tol = 1e-8)
      )),
      error = function(e) NULL
    )
    if (is.null(opt) || !is.finite(opt$objective)) {
      return(Inf)
    }
    nuis_env$u <- as.numeric(opt$par)
    as.numeric(opt$objective)
  }

  f_obj <- function(val) {
    v <- prof_nll(val)
    if (!is.finite(v)) return(Inf)
    (v - nll_hat) - crit
  }

  solve_side <- function(dir) {
    nuis_env$u <- if (d > 1L) theta_hat[-k_est] else numeric(0)
    a <- val0
    fa <- -crit
    step <- step_init * z_init
    b <- NA_real_
    fb <- NA_real_
    bracketed <- FALSE

    for (iter in seq_len(12L)) {
      cand <- a + dir * step
      fc <- f_obj(cand)
      if (is.finite(fc)) {
        if (fc >= 0) {
          b <- cand
          fb <- fc
          bracketed <- TRUE
          break
        }
        a <- cand
        fa <- fc
        step <- step * 1.6
      } else {
        # Hit an invalid parameter boundary (e.g., phi <= 0 under identity link):
        # bisect inward between valid `a` and invalid `cand` to find a finite
        # upper bracket where f >= 0, or advance `a` and retry if feasible.
        a_before <- a
        lo_v <- a
        hi_inv <- cand
        for (bi in seq_len(12L)) {
          mid <- 0.5 * (lo_v + hi_inv)
          fm <- f_obj(mid)
          if (is.finite(fm)) {
            if (fm >= 0) {
              b <- mid
              fb <- fm
              bracketed <- TRUE
              break
            }
            lo_v <- mid
            a <- mid
            fa <- fm
          } else {
            hi_inv <- mid
          }
        }
        if (bracketed || abs(a - a_before) <= 1e-12) {
          break
        }
        step <- max(abs(a - a_before), 1e-6)
      }
    }

    if (!bracketed) {
      side_lbl <- if (dir < 0) "lower" else "upper"
      warning("Profile likelihood ", side_lbl, " bound could not be bracketed for '",
              par_name, "'; returning NA.", call. = FALSE)
      return(NA_real_)
    }

    if (abs(fb) <= 1e-8) return(b)
    if (dir < 0) {
      lo <- b
      hi <- a
      flo <- fb
      fhi <- fa
    } else {
      lo <- a
      hi <- b
      flo <- fa
      fhi <- fb
    }
    res <- tryCatch(
      stats::uniroot(f_obj, lower = lo, upper = hi,
                     f.lower = flo, f.upper = fhi,
                     tol = 1e-5, maxiter = 50L)$root,
      error = function(e) NA_real_
    )
    as.numeric(res)
  }

  c(solve_side(-1), solve_side(1))
}


# Internal: profile-likelihood confidence intervals for fixed-effects fits.
.simplex_profile_ci_fixed <- function(object, idx, level) {
  if (!is.null(object$convergence) && object$convergence != 0L) {
    stop("Model did not converge; profile confidence intervals are unavailable.",
         call. = FALSE)
  }

  X <- stats::model.matrix(object, model = "mean")
  Z <- stats::model.matrix(object, model = "dispersion")
  y <- .simplex_response(object)

  p_full <- ncol(X)
  q_full <- ncol(Z)
  al <- object[["aliased"]]
  if (is.null(al)) al <- rep(FALSE, p_full + q_full)
  keep_x <- !al[seq_len(p_full)]
  keep_z <- !al[p_full + seq_len(q_full)]
  X_est <- X[, keep_x, drop = FALSE]
  Z_est <- Z[, keep_z, drop = FALSE]
  storage.mode(X_est) <- "double"
  storage.mode(Z_est) <- "double"

  link_id <- unname(.simplex_links[[object$link$mean]])
  disp_name <- if (is.null(object$link$dispersion)) "log" else object$link$dispersion
  disp_id <- .normalize_disp_link(disp_name)$id
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
  off_mu <- object$offset$mean
  off_phi <- object$offset$dispersion
  w <- object$prior.weights
  y_dbl <- .as_double_fast(y)

  theta_hat <- as.numeric(object$par[!al])
  nll_hat <- -as.numeric(object$logLik)

  if (identical(object$estimation_type, "REML")) {
    warning("Profile likelihood confidence intervals are computed from the ML ",
            "log-likelihood rather than the REML objective.", call. = FALSE)
    opt_ml <- simplex_bfgs_cpp(
      start = theta_hat, y = y_dbl, X = X_est, Z = Z_est,
      mean_link = link_id, maxit = 300L, rel_tol = 1e-9, grad_tol = 1e-6,
      n_threads = nt, trace = FALSE, off_mu_ = off_mu, off_phi_ = off_phi,
      disp_link = disp_id, weights_ = w
    )
    if (!isTRUE(as.integer(opt_ml$convergence) == 0L) ||
        !is.finite(opt_ml$value) || !all(is.finite(opt_ml$par))) {
      stop("The ML refit needed for profile confidence intervals of a REML ",
           "fit did not converge; use method = \"wald\" or refit with ",
           "type = \"ML\".", call. = FALSE)
    }
    theta_hat <- as.numeric(opt_ml$par)
    nll_hat <- as.numeric(opt_ml$value)
  }

  eval_fn <- function(th) {
    simplex_eval_cpp(
      theta = .as_double_fast(th),
      y = y_dbl, X = X_est, Z = Z_est,
      mean_link = link_id, n_threads = nt,
      off_mu_ = off_mu, off_phi_ = off_phi,
      disp_link = disp_id, weights_ = w
    )
  }

  ev0 <- eval_fn(theta_hat)
  if (isTRUE(ev0$valid) && is.finite(ev0$value)) {
    nll_hat <- as.numeric(ev0$value)
  }

  full_to_est <- rep(NA_integer_, length(al))
  full_to_est[!al] <- seq_len(sum(!al))
  se_full <- object$standard_errors
  pnames <- names(object$par)

  p_est <- ncol(X_est)
  q_est <- ncol(Z_est)
  d_est <- p_est + q_est
  z_int_col <- NA_integer_
  if (disp_name %in% c("identity", "sqrt") && q_est > 0L) {
    for (zc in seq_len(q_est)) {
      if (all(Z_est[, zc] == 1.0)) {
        z_int_col <- zc
        break
      }
    }
  }

  ci <- matrix(NA_real_, nrow = length(idx), ncol = 2L)
  for (j in seq_along(idx)) {
    pos <- idx[j]
    if (is.na(pos)) next
    k_est <- full_to_est[pos]
    if (is.na(k_est)) next
    se_j <- if (!is.null(se_full)) se_full[pos] else NA_real_
    step_init <- if (is.finite(se_j) && se_j > 0) se_j else 0.1 * max(1, abs(theta_hat[k_est]))
    rep_fn <- NULL
    if (!is.na(z_int_col) && (p_est + z_int_col) != k_est) {
      int_idx <- p_est + z_int_col
      rep_fn <- function(val, u) {
        th <- numeric(d_est)
        th[k_est] <- val
        th[-k_est] <- u
        gam <- th[p_est + seq_len(q_est)]
        ep <- as.numeric(Z_est %*% gam)
        if (!is.null(off_phi)) ep <- ep + as.numeric(off_phi)
        min_ep <- min(ep)
        if (is.finite(min_ep) && min_ep <= 0) {
          th[int_idx] <- th[int_idx] + (0.05 - min_ep)
          return(th[-k_est])
        }
        NULL
      }
    }
    ci[j, ] <- .simplex_profile_1d(
      k_est = k_est,
      theta_hat = theta_hat,
      nll_hat = nll_hat,
      step_init = step_init,
      level = level,
      eval_fn = eval_fn,
      par_name = pnames[pos],
      repair_u = rep_fn
    )
  }
  ci
}


# Internal: profile-likelihood confidence intervals for mixed-effects fits.
.simplex_profile_ci_mixed <- function(object, idx, level) {
  if (!is.null(object$convergence) && object$convergence != 0L) {
    stop("Model did not converge; profile confidence intervals are unavailable.",
         call. = FALSE)
  }

  X <- stats::model.matrix(object, model = "mean")
  W <- stats::model.matrix(object, model = "dispersion")
  Z <- stats::model.matrix(object, model = "random")
  y <- .simplex_response(object)

  keep <- .simplex_mixed_keep(object)
  X_est <- X[, keep$x, drop = FALSE]
  W_est <- W[, keep$w, drop = FALSE]

  ord <- object$order$ord
  starts <- as.integer(object$order$starts)
  y_ord <- .as_double_fast(y[ord])
  X_ord <- X_est[ord, , drop = FALSE]
  W_ord <- W_est[ord, , drop = FALSE]
  Z_ord <- Z[ord, , drop = FALSE]
  storage.mode(X_ord) <- storage.mode(W_ord) <- storage.mode(Z_ord) <- "double"

  off_mu_ord <- if (is.null(object$offset$mean)) NULL else .as_double_fast(object$offset$mean[ord])
  off_phi_ord <- if (is.null(object$offset$dispersion)) NULL else .as_double_fast(object$offset$dispersion[ord])
  w_ord <- if (is.null(object$prior.weights)) NULL else .as_double_fast(object$prior.weights[ord])

  link_id <- unname(.simplex_links[[object$link$mean]])
  q <- as.integer(object$q)
  nAGQ <- as.integer(object$nAGQ)
  nt <- if (is.null(object$n_threads)) 1L else as.integer(object$n_threads)
  inner_maxit <- if (is.null(object$inner_maxit)) 50L else as.integer(object$inner_maxit)
  inner_tol <- if (is.null(object$inner_tol)) 1e-8 else as.numeric(object$inner_tol)

  m <- length(object$omega)
  est_mask <- c(keep$x, keep$w, rep(TRUE, m))
  theta_hat <- as.numeric(object$par[est_mask])

  # REML fits: profile the marginal (ML) likelihood from its own maximum.
  if (identical(object$estimation_type, "REML")) {
    warning("Profile likelihood confidence intervals are computed from the ML ",
            "marginal log-likelihood rather than the REML objective.",
            call. = FALSE)
    opt_ml <- simplex_mixed_bfgs_cpp(
      start = theta_hat, y = y_ord, X = X_ord, Z = Z_ord, W = W_ord,
      starts = starts, q = q, mean_link = link_id, nAGQ = nAGQ,
      n_threads = nt, inner_maxit = inner_maxit, inner_tol = inner_tol,
      off_mu_ = off_mu_ord, off_phi_ = off_phi_ord, weights_ = w_ord
    )
    if (!isTRUE(as.integer(opt_ml$convergence) == 0L) ||
        !is.finite(opt_ml$value) || !all(is.finite(opt_ml$par))) {
      stop("The ML refit needed for profile confidence intervals of a REML ",
           "fit did not converge; use method = \"wald\" or refit with ",
           "type = \"ML\".", call. = FALSE)
    }
    theta_hat <- as.numeric(opt_ml$par)
  }

  eval_fn <- function(th) {
    simplex_mixed_eval_cpp(
      theta = .as_double_fast(th),
      y = y_ord, X = X_ord, Z = Z_ord, W = W_ord,
      starts = starts, q = q, mean_link = link_id, nAGQ = nAGQ,
      n_threads = nt, inner_maxit = inner_maxit, inner_tol = inner_tol,
      off_mu_ = off_mu_ord, off_phi_ = off_phi_ord, weights_ = w_ord
    )
  }

  ev0 <- eval_fn(theta_hat)
  nll_hat <- if (isTRUE(ev0$valid) && is.finite(ev0$value)) {
    as.numeric(ev0$value)
  } else {
    -as.numeric(object$logLik)
  }

  full_to_est <- rep(NA_integer_, length(est_mask))
  full_to_est[est_mask] <- seq_len(sum(est_mask))
  se_full <- object$standard_errors
  pnames <- names(object$par)

  ci <- matrix(NA_real_, nrow = length(idx), ncol = 2L)
  for (j in seq_along(idx)) {
    pos <- idx[j]
    if (is.na(pos)) next
    k_est <- full_to_est[pos]
    if (is.na(k_est)) next
    se_j <- if (!is.null(se_full)) se_full[pos] else NA_real_
    step_init <- if (is.finite(se_j) && se_j > 0) se_j else 0.1 * max(1, abs(theta_hat[k_est]))
    ci[j, ] <- .simplex_profile_1d(
      k_est = k_est,
      theta_hat = theta_hat,
      nll_hat = nll_hat,
      step_init = step_init,
      level = level,
      eval_fn = eval_fn,
      par_name = pnames[pos]
    )
  }
  ci
}


# Internal: report saturation of the mean link at the numerical boundary.
.warn_saturated <- function(n, nobs, what = "fastsimplexreg()") {
  n <- as.integer(n)
  if (is.na(n) || n <= 0L) return(invisible(FALSE))
  warning(what, ": the mean saturated at the numerical boundary for ", n,
          " of ", nobs, " observation(s) at the final parameter value. Those ",
          "observations contribute exactly zero to the mean score, so the ",
          "corresponding coefficients are only weakly identified -- check for ",
          "separation or extreme covariate values.", call. = FALSE)
  invisible(TRUE)
}


# Internal: response vector of a fit. Prefers the stored copy (y = TRUE), then
# extracts from the stored model frame (model = TRUE), and finally falls back to
# reconstructing y from fitted.values + residuals.
.simplex_response <- function(object) {
  if (!is.null(object$y)) return(.as_double_fast(object$y))
  if (!is.null(object$model) && !is.null(object$formula)) {
    return(as.numeric(Formula::model.part(object$formula, data = object$model,
                                          lhs = 1L, drop = TRUE)))
  }
  as.numeric(object$fitted.values) + as.numeric(object$residuals)
}


# Internal: Ferrari & Cribari-Neto (2004) pseudo-R^2, defined as the squared
# correlation between the link-transformed response g(y) and the mean linear
# predictor eta_mu (weighted when prior weights are supplied). Returns 0 cleanly
# for degenerate or intercept-only fits.
.simplex_pseudo_r2 <- function(y, eta_mu, link, n_threads = 1L, weights = NULL) {
  if (length(y) < 2L || length(eta_mu) != length(y)) return(0)
  g_y <- simplex_linkfun(y, link = link, n_threads = n_threads)
  if (any(!is.finite(g_y)) || any(!is.finite(eta_mu))) return(0)
  if (is.null(weights)) {
    sd_g <- stats::sd(g_y)
    sd_e <- stats::sd(eta_mu)
    if (!is.finite(sd_g) || !is.finite(sd_e) || sd_g == 0 || sd_e == 0) return(0)
    r <- stats::cor(g_y, eta_mu)
    if (!is.finite(r)) return(0)
    return(as.numeric(r^2))
  }
  w <- as.numeric(weights)
  if (length(w) != length(y) || any(!is.finite(w)) || any(w < 0)) return(0)
  sw <- sum(w)
  if (!is.finite(sw) || sw <= 0) return(0)
  wn <- w / sw
  dg <- g_y - sum(wn * g_y)
  de <- eta_mu - sum(wn * eta_mu)
  vg <- sum(wn * dg * dg)
  ve <- sum(wn * de * de)
  if (!is.finite(vg) || !is.finite(ve) || vg <= 0 || ve <= 0) return(0)
  r <- sum(wn * dg * de) / sqrt(vg * ve)
  if (!is.finite(r)) return(0)
  as.numeric(min(1, max(0, r^2)))
}


# Internal: TRUE when every model is a REML mixed fit sharing the mean link,
# nAGQ, response, weights, estimable mean design and mean offset; FALSE when
# none is a REML mixed fit; an error otherwise.
.simplex_anova_reml_check <- function(objects) {
  is_reml <- vapply(objects, function(o) {
    inherits(o, "simplex_fast_mixed") && identical(o$estimation_type, "REML")
  }, logical(1))
  if (!any(is_reml)) return(FALSE)
  refit_msg <- paste0(
    "REML log-likelihoods are comparable only between REML mixed fits with ",
    "the same fixed-effect mean design. Refit all models with type = \"ML\" ",
    "to compare them by likelihood-ratio tests."
  )
  if (!all(is_reml)) stop(refit_msg, call. = FALSE)

  mean_design <- function(o) {
    X <- tryCatch(stats::model.matrix(o, model = "mean"),
                  error = function(e) NULL)
    if (is.null(X)) {
      stop("The mean design of a REML fit is not stored; refit with ",
           "model = TRUE or x = TRUE.", call. = FALSE)
    }
    X <- X[, .simplex_mixed_keep(o)$x, drop = FALSE]
    attributes(X) <- list(dim = dim(X))
    X
  }
  same <- function(a, b) {
    if (is.null(a) || is.null(b)) return(is.null(a) && is.null(b))
    isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-10))
  }
  ref <- objects[[1L]]
  for (o in objects[-1L]) {
    if (!identical(o$link$mean, ref$link$mean) ||
        !identical(as.integer(o$nAGQ), as.integer(ref$nAGQ))) {
      stop("REML fits can be compared only when they share the mean link and ",
           "nAGQ. ", refit_msg, call. = FALSE)
    }
  }
  X_ref <- mean_design(ref)
  y_ref <- .simplex_response(ref)
  for (o in objects[-1L]) {
    if (!same(mean_design(o), X_ref) ||
        !same(.simplex_response(o), y_ref) ||
        !same(o$offset$mean, ref$offset$mean) ||
        !same(o$prior.weights, ref$prior.weights)) {
      stop(refit_msg, call. = FALSE)
    }
  }
  TRUE
}


# Internal: shared likelihood-ratio test table for nested simplex regression
# models (fixed-effects, mixed-effects, or fixed vs mixed). When `boundary` is
# TRUE and a consecutive pair differs solely by adding one random effect
# (constant fixed-effect df, q_re increased by 1), applies the exact 50:50
# chi-bar-squared mixture of Self & Liang (1987) and Stram & Lee (1994).
.simplex_anova <- function(objects, test = c("Chisq", "none"), boundary = TRUE) {
  test <- match.arg(test)
  if (!is.logical(boundary) || length(boundary) != 1L || is.na(boundary)) {
    stop("'boundary' must be a single logical value (TRUE or FALSE).",
         call. = FALSE)
  }
  if (length(objects) < 2L) {
    stop("anova() requires at least two fitted models to compare.", call. = FALSE)
  }
  ok_cls <- vapply(objects, function(o) {
    inherits(o, "simplex_fast") || inherits(o, "simplex_fast_mixed")
  }, logical(1))
  if (!all(ok_cls)) {
    stop("All models must inherit from class 'simplex_fast' or 'simplex_fast_mixed'.",
         call. = FALSE)
  }

  nobs_vec <- vapply(objects, function(o) as.integer(stats::nobs(o)), integer(1))
  if (length(unique(nobs_vec)) > 1L) {
    stop("Models were not all fitted to the same number of observations.",
         call. = FALSE)
  }

  ll_objs <- lapply(objects, stats::logLik)
  df <- vapply(ll_objs, function(l) as.integer(attr(l, "df")), integer(1))
  ll <- vapply(ll_objs, as.numeric, numeric(1))

  # REML mixed fits are comparable only among themselves with a common
  # fixed-effect mean design; their REML log-likelihoods are then used.
  use_reml <- .simplex_anova_reml_check(objects)
  if (use_reml) {
    ll <- vapply(objects, function(o) as.numeric(o$reml_logLik), numeric(1))
  }
  q_re <- vapply(objects, function(o) {
    if (inherits(o, "simplex_fast_mixed")) as.integer(o$q) else 0L
  }, integer(1))
  m_re <- as.integer(q_re * (q_re + 1L) / 2L)
  df_fixed <- df - m_re

  ord <- order(df, q_re)
  objects <- objects[ord]
  df <- df[ord]
  ll <- ll[ord]
  q_re <- q_re[ord]
  m_re <- m_re[ord]
  df_fixed <- df_fixed[ord]

  k <- length(objects)
  df_diff <- c(NA_integer_, diff(df))
  dev_diff <- c(NA_real_, 2 * diff(ll))

  tab <- data.frame(
    Df = df,
    LogLik = ll,
    Deviance = dev_diff,
    check.names = FALSE
  )

  boundary_adj <- rep(FALSE, k)
  if (test == "Chisq") {
    pval <- rep(NA_real_, k)
    for (i in seq.int(2L, k)) {
      ddf <- df_diff[i]
      stat <- dev_diff[i]
      if (ddf > 0L && is.finite(stat)) {
        is_vc_boundary <- isTRUE(boundary) &&
          (df_fixed[i] == df_fixed[i - 1L]) &&
          (q_re[i] == q_re[i - 1L] + 1L)
        if (is_vc_boundary) {
          boundary_adj[i] <- TRUE
          q0 <- q_re[i - 1L]
          if (stat <= 0) {
            pval[i] <- 1.0
          } else if (q0 == 0L) {
            pval[i] <- 0.5 * stats::pchisq(stat, df = 1L, lower.tail = FALSE)
          } else {
            pval[i] <- 0.5 * stats::pchisq(stat, df = q0, lower.tail = FALSE) +
              0.5 * stats::pchisq(stat, df = q0 + 1L, lower.tail = FALSE)
          }
        } else {
          pval[i] <- stats::pchisq(max(0, stat), df = ddf, lower.tail = FALSE)
        }
      }
    }
    tab[["Pr(>Chi)"]] <- pval
  }

  rownames(tab) <- paste("Model", seq_len(k))

  model_desc <- vapply(seq_len(k), function(i) {
    o <- objects[[i]]
    fml_str <- paste(deparse(stats::formula(o), width.cutoff = 500L), collapse = " ")
    if (!is.null(o$random)) {
      re_str <- paste(deparse(o$random, width.cutoff = 500L), collapse = " ")
      paste0("Model ", i, ": ", fml_str, " | random = ", re_str)
    } else {
      paste0("Model ", i, ": ", fml_str)
    }
  }, character(1))

  title <- if (use_reml) {
    "Likelihood Ratio Test Table (REML log-likelihoods)\n"
  } else {
    "Likelihood Ratio Test Table\n"
  }
  heading <- c(title, paste(model_desc, collapse = "\n"))
  if (any(boundary_adj)) {
    heading <- c(
      heading,
      "Boundary-adjusted chi-bar-squared p-value used for variance-component test."
    )
  }

  structure(
    tab,
    heading = heading,
    boundary_adjusted = boundary_adj,
    class = c("anova", "data.frame")
  )
}
