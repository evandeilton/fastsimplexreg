# mixed.R
# R interface for the two-level simplex mixed model with variable dispersion.

# Internal: parse a random-effects specification `~ terms | group` into a
# one-sided random-effects formula and the grouping variable name.
.parse_random <- function(random) {
  if (!inherits(random, "formula") || length(random) != 2L) {
    stop("'random' must be a one-sided formula such as ~ 1 + x1 | group.",
         call. = FALSE)
  }
  bar <- random[[2L]]
  if (!(is.call(bar) && identical(bar[[1L]], as.name("|")))) {
    stop("'random' must contain a single grouping bar, e.g. ~ 1 + x1 | group.",
         call. = FALSE)
  }
  re_expr <- bar[[2L]]
  grp_expr <- bar[[3L]]
  if (is.call(re_expr) && identical(re_expr[[1L]], as.name("|"))) {
    stop("Only one grouping factor is supported (two-level nesting).",
         call. = FALSE)
  }
  if (!is.name(grp_expr)) {
    stop("The grouping factor must be a single variable, e.g. ~ 1 + x1 | group.",
         call. = FALSE)
  }
  env <- environment(random)
  if (is.null(env)) env <- parent.frame()
  re_formula <- stats::reformulate(deparse1(re_expr), env = env)
  if (!is.null(attr(stats::terms(re_formula), "offset"))) {
    stop("offset() terms are not supported in 'random'; place offsets in 'formula' instead.",
         call. = FALSE)
  }
  list(
    re_formula = re_formula,
    group = as.character(grp_expr)
  )
}


# Internal: assemble the response, the three design matrices (mean X,
# dispersion W, random Z) and the grouping factor from one shared model frame,
# so that subsetting, NA handling, factor levels and contrasts are aligned
# across all model parts.
.build_simplex_mixed_matrices <- function(formula, random, data,
                                          subset = NULL, na.action = stats::na.omit,
                                          weights = NULL) {
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required. Install it with install.packages('Formula').",
         call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula such as y ~ x1 + x2 | z1.", call. = FALSE)
  }

  Fu <- Formula::Formula(formula)
  dims <- length(Fu)
  if (dims[1L] != 1L) {
    stop("The model must contain exactly one response component.", call. = FALSE)
  }
  if (dims[2L] < 1L || dims[2L] > 2L) {
    stop("Use one or two RHS components: y ~ mean_terms | dispersion_terms.",
         call. = FALSE)
  }
  has_dispersion <- dims[2L] == 2L

  re <- .parse_random(random)

  # One combined Formula: y ~ mean | dispersion | random | group. Building a
  # single model frame guarantees identical row dropping across all four parts.
  mean_f <- stats::formula(Fu, lhs = 1L, rhs = 1L)
  disp_f <- if (has_dispersion) stats::formula(Fu, lhs = 0L, rhs = 2L) else ~1
  re_env <- environment(re$re_formula)
  if (is.null(re_env)) re_env <- parent.frame()
  grp_f <- stats::reformulate(re$group, env = re_env)
  Fc <- Formula::as.Formula(mean_f, disp_f, re$re_formula, grp_f)

  mf <- .simplex_model_frame(Fc, data = data, subset = subset,
                             na.action = na.action, weights = weights)
  if (nrow(mf) == 0L) {
    stop("0 (non-NA) cases.", call. = FALSE)
  }

  response <- Formula::model.part(Fc, data = mf, lhs = 1L, drop = TRUE)
  X <- stats::model.matrix(Fc, data = mf, rhs = 1L)
  W <- stats::model.matrix(Fc, data = mf, rhs = 2L)
  Z <- stats::model.matrix(Fc, data = mf, rhs = 3L)
  grp <- Formula::model.part(Fc, data = mf, rhs = 4L, drop = TRUE)

  if (anyNA(X) || anyNA(W) || anyNA(Z) || anyNA(grp)) {
    stop("Missing values in predictors or grouping factor are not supported; use na.omit or na.exclude.",
         call. = FALSE)
  }

  if (!is.numeric(response)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  response <- as.numeric(response)
  if (any(!is.finite(response)) || any(response <= 0 | response >= 1)) {
    stop("All response values must be finite and strictly inside (0, 1).", call. = FALSE)
  }
  if (ncol(Z) < 1L) {
    stop("The random-effects design must contain at least one term.", call. = FALSE)
  }

  storage.mode(X) <- "double"
  storage.mode(W) <- "double"
  storage.mode(Z) <- "double"

  mf_terms <- stats::terms(mf)
  tm <- .simplex_attach_predvars(stats::terms(Fc, rhs = 1L), mf_terms)
  td <- .simplex_attach_predvars(stats::terms(Fc, rhs = 2L), mf_terms)
  tr <- .simplex_attach_predvars(stats::terms(Fc, rhs = 3L), mf_terms)

  n_obs <- nrow(X)
  offset_mu <- .simplex_check_offset(.simplex_offset(tm, mf), n_obs, "mean")
  offset_phi <- .simplex_check_offset(.simplex_offset(td, mf), n_obs, "dispersion")
  w_obs <- .simplex_check_weights(stats::model.weights(mf), n_obs)

  group <- droplevels(as.factor(grp))

  list(
    formula = Fu,
    random = random,
    combined = Fc,
    model = mf,
    y = response,
    X = X, W = W, Z = Z,
    weights = w_obs,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    group = group,
    group_name = re$group,
    terms_mean = tm,
    terms_dispersion = td,
    terms_random = tr,
    xlevels_mean = stats::.getXlevels(tm, mf),
    xlevels_dispersion = stats::.getXlevels(td, mf),
    xlevels_random = stats::.getXlevels(tr, mf),
    contrasts_mean = attr(X, "contrasts"),
    contrasts_dispersion = attr(W, "contrasts"),
    contrasts_random = attr(Z, "contrasts"),
    has_dispersion_formula = has_dispersion
  )
}


# Internal: starting values c(beta, gamma, omega). Fixed effects reuse the
# marginal offset-aware starting values; omega starts from Sigma0 = 0.1 * I.
.simplex_mixed_start <- function(y, X, W, Z, link, offset_mu = NULL,
                                 offset_phi = NULL, n_threads = 1L,
                                 weights = NULL) {
  fixed <- .simplex_start(
    y, X, W,
    link = link,
    offset_mu = offset_mu,
    offset_phi = offset_phi,
    n_threads = n_threads,
    weights = weights
  )
  q <- ncol(Z)
  Sigma0 <- diag(0.1, q, q)
  D0 <- t(chol(Sigma0))
  omega0 <- simplex_mixed_omega_from_D_cpp(D0)
  c(fixed, as.numeric(omega0))
}


# Internal: labels for the packed omega (variance-component) parameters, in the
# same column-major lower-triangular order used by the C++ backend.
.omega_labels <- function(re_names) {
  q <- length(re_names)
  labs <- character(0)
  for (j in seq_len(q)) {
    labs <- c(labs, if (q == 1L) paste0("logsd.", re_names[j])
                    else paste0("logchol.", re_names[j], ".", re_names[j]))
    for (r in seq_len(q)[-seq_len(j)]) {
      labs <- c(labs, paste0("chol.", re_names[r], ".", re_names[j]))
    }
  }
  labs
}


# Internal: warn about clusters (rows of `b`) whose conditional mode was not
# found; their modes and posterior covariances are NA.
.warn_mode_failed <- function(b) {
  k <- sum(!stats::complete.cases(b))
  if (k > 0L) {
    warning("The conditional mode of the random effects was not found in ", k,
            " cluster(s); their random effects and posterior covariances are NA.",
            call. = FALSE)
  }
  invisible(k)
}


# Internal: root mean square of each column over the rows with positive weight
# (1 for a column of zeros), used to put the covariates on a common scale.
.column_rms <- function(M, weights = NULL) {
  if (!is.null(weights) && any(weights == 0)) {
    M <- M[weights > 0, , drop = FALSE]
  }
  vapply(seq_len(ncol(M)), function(j) {
    top <- max(abs(M[, j]))
    # Dividing by the maximum first avoids overflow and underflow of squares.
    if (!is.finite(top) || top == 0) 1 else top * sqrt(mean((M[, j] / top)^2))
  }, numeric(1))
}


# Internal: map between the parameters of the original problem and those of the
# problem with columns X / sx, W / sw and Z / sz: theta_s = shift + mult * theta,
# with D_s = diag(sz) D for the Cholesky factor of Sigma.
.mixed_scaling <- function(sx, sw, sz) {
  shift <- numeric(0)
  mult <- numeric(0)
  for (j in seq_along(sz)) {
    below <- sz[-seq_len(j)]
    shift <- c(shift, log(sz[j]), rep(0, length(below)))
    mult <- c(mult, 1, below)
  }
  list(x = sx, w = sw, z = sz,
       shift = c(rep(0, length(sx) + length(sw)), shift),
       mult = c(sx, sw, mult))
}


# Internal: symmetric S with dF = tr(S dSigma), from the gradient of F in the
# packed log-Cholesky vector omega (dF/dD = 2 S D on the lower triangle).
.omega_sigma_score <- function(omega, g_omega, q) {
  D <- simplex_mixed_D_from_omega_cpp(omega, as.integer(q))
  G <- matrix(0, q, q)
  G[lower.tri(G, diag = TRUE)] <- g_omega
  diag(G) <- diag(G) / diag(D)
  S <- matrix(0, q, q)
  for (s in q:1) {
    above <- seq_len(q)[seq_len(q) > s]
    for (r in q:s) {
      S[r, s] <- S[s, r] <-
        (G[r, s] / 2 - sum(S[r, above] * D[above, s])) / D[s, s]
    }
  }
  S
}


# Internal: null space of Sigma (directions of the random effects with standard
# deviation below `cut` on the linear-predictor scale) and the eigenvalues used
# to rebuild Sigma with more variance in them.
.sigma_null <- function(omega, q, cut = exp(-4)) {
  D <- simplex_mixed_D_from_omega_cpp(omega, as.integer(q))
  e <- svd(D, nv = 0L)
  list(V = e$u, sd = e$d, null = which(!(e$d >= cut)))
}


# Internal: packed omega of Sigma = V diag(sd^2) V', with sd at least `floor`.
.omega_from_sd <- function(V, sd, floor = 1e-6) {
  R <- qr.R(qr(t(V %*% diag(pmax(sd, floor), length(sd))), tol = 0))
  D <- t(R) %*% diag(sign(diag(R)), nrow(R))
  as.numeric(simplex_mixed_omega_from_D_cpp(D))
}


# Internal: check of a fit whose Sigma is singular up to `cut`. There the slope
# on the log scale vanishes whatever the likelihood does, so the objective is
# compared at points with more variance in each null direction, and its one-sided
# derivative in the variance is evaluated at the smallest of them. With q > 1 the
# nonzero directions are also moved toward the null ones, which covers a
# correlation that has to change sign through zero variance.
# Returns NULL, or a list with the best starting point `theta` found and
# `rising`: TRUE when the log-likelihood rises from zero variance, so that the
# fit is not a local maximum; FALSE when only points farther away are better.
.mixed_boundary_ascent <- function(theta, q, crit) {
  m <- q * (q + 1L) / 2L
  io <- length(theta) - m + seq_len(m)
  ns <- .sigma_null(theta[io], q)
  if (!length(ns$null)) return(NULL)
  f0 <- crit(theta, FALSE)$value
  if (!is.finite(f0)) return(NULL)
  tol <- 1e-8 * (1 + abs(f0))

  V <- ns$V
  if (length(ns$null) > 1L) {
    # Principal directions of the variance score within the null space.
    sd1 <- ns$sd
    sd1[ns$null] <- exp(-6)
    th <- theta
    th[io] <- .omega_from_sd(V, sd1)
    ev <- crit(th, TRUE)
    if (is.finite(ev$value) && all(is.finite(ev$gradient))) {
      Vn <- V[, ns$null, drop = FALSE]
      S <- .omega_sigma_score(th[io], utils::tail(ev$gradient, m), q)
      V[, ns$null] <- Vn %*% eigen(t(Vn) %*% S %*% Vn, symmetric = TRUE)$vectors
    }
  }

  best <- NULL
  rising <- FALSE
  f_best <- f0 - tol
  for (i in ns$null) {
    first <- TRUE
    for (s in exp(c(-6, -4.5, -3, -2, -1))) {
      if (!(s > 1.5 * ns$sd[i])) next
      sd1 <- ns$sd
      sd1[i] <- s
      th <- theta
      th[io] <- .omega_from_sd(V, sd1)
      ev <- crit(th, first)
      if (first && is.finite(ev$value) && all(is.finite(ev$gradient))) {
        S <- .omega_sigma_score(th[io], utils::tail(ev$gradient, m), q)
        slope <- drop(t(V[, i]) %*% S %*% V[, i])
        if (slope < 0 && ev$value < f0 - tol) rising <- TRUE
      }
      first <- FALSE
      if (is.finite(ev$value) && ev$value < f_best) {
        f_best <- ev$value
        best <- th
      }
    }
  }

  # Descent direction S L of the factor L of the nonzero part of Sigma = L L',
  # restricted to the null space of Sigma.
  if (length(ns$null) < q) {
    sd1 <- ns$sd
    sd1[ns$null] <- exp(-6)
    th <- theta
    th[io] <- .omega_from_sd(ns$V, sd1)
    ev <- crit(th, TRUE)
    if (is.finite(ev$value) && all(is.finite(ev$gradient))) {
      S <- .omega_sigma_score(th[io], utils::tail(ev$gradient, m), q)
      L <- ns$V[, -ns$null, drop = FALSE] %*%
        diag(ns$sd[-ns$null], length(ns$sd) - length(ns$null))
      Vn <- ns$V[, ns$null, drop = FALSE]
      G <- Vn %*% (t(Vn) %*% S %*% L)
      size <- sqrt(sum(G^2))
      if (is.finite(size) && size > 0) {
        for (s in exp(c(-6, -4.5, -3, -2, -1))) {
          e <- svd(L - G * (s / size), nu = q, nv = 0L)
          th[io] <- .omega_from_sd(e$u, c(e$d, rep(0, q - length(e$d))))
          value <- crit(th, FALSE)$value
          if (s == exp(-6) && is.finite(value) && value < f0 - tol) rising <- TRUE
          if (is.finite(value) && value < f_best) {
            f_best <- value
            best <- th
          }
        }
      }
    }
  }
  if (is.null(best)) NULL else list(theta = best, rising = rising)
}


# Internal: the same estimates with the null directions of Sigma raised to the
# standard deviation `sd`.
.raise_null <- function(theta, q, sd) {
  m <- q * (q + 1L) / 2L
  io <- length(theta) - m + seq_len(m)
  ns <- .sigma_null(theta[io], q)
  if (!length(ns$null)) return(theta)
  ns$sd[ns$null] <- sd
  theta[io] <- .omega_from_sd(ns$V, ns$sd)
  theta
}


# Internal: TRUE when Sigma at theta is singular up to the cut of .sigma_null().
.at_boundary <- function(theta, q) {
  m <- q * (q + 1L) / 2L
  length(.sigma_null(utils::tail(theta, m), q)$null) > 0L
}


# Internal: TRUE when the fit `new` replaces `old` (smaller `value` is better). A
# converged fit is replaced only by a better converged one, and a fit that did
# not converge by any converged one: the approximate log-likelihood can rise
# without bound next to points where a conditional mode is degenerate.
.better_fit <- function(new, old, value) {
  if (is.null(new) || inherits(new, "error")) return(FALSE)
  if (is.null(old) || inherits(old, "error")) return(TRUE)
  ok_n <- identical(as.integer(new$convergence), 0L)
  ok_o <- identical(as.integer(old$convergence), 0L)
  if (!ok_n || !ok_o) return(ok_n && !ok_o)
  vo <- as.numeric(old[[value]])
  as.numeric(new[[value]]) < vo - 1e-8 * (1 + abs(vo))
}


# Internal: leave a singular Sigma when the objective decreases with more
# variance. The fit gets code 2 when the log-likelihood rises from zero variance
# but no run from there is better. `run(start)` optimizes and `crit(theta, grad)`
# evaluates the objective.
.mixed_leave_boundary <- function(opt, q, run, crit, value) {
  if (inherits(opt, "error")) return(opt)
  for (it in 1:4) {
    theta <- as.numeric(opt$par)
    if (!.at_boundary(theta, q)) return(opt)
    up <- .mixed_boundary_ascent(theta, q, crit)
    if (is.null(up)) {
      if (identical(as.integer(opt$convergence), 0L)) return(opt)
      # A stop on the way to zero variance: finish next to the boundary, where
      # Sigma is still far enough from singular for accurate derivatives.
      for (sd in exp(c(-6, -8, -10))) {
        low <- run(.raise_null(theta, q, sd))
        if (.better_fit(low, opt, value)) opt <- low
        if (identical(as.integer(opt$convergence), 0L)) break
      }
      return(opt)
    }
    new <- run(up$theta)
    # Zero variance is still a local maximum when only distant points are better.
    if (!up$rising && !.better_fit(new, opt, value)) return(opt)
    opt$convergence <- 2L
    opt$message <- paste0(
      "A variance component is at zero but the log-likelihood increases with ",
      "it (max |gradient| = ", formatC(max(abs(opt$gradient)), digits = 3, format = "g"),
      ").")
    if (!.better_fit(new, opt, value)) return(opt)
    opt <- new
  }
  opt
}


# Internal: covariance matrix of a mixed fit. When Sigma is singular, the
# log-Cholesky directions that the likelihood does not depend on are left out:
# the other standard errors are conditional on the zero variance and the
# parameters that define those directions have none.
.mixed_vcov <- function(hessian, par_names, theta, q, reml) {
  what <- "fastsimplexregmixed()"
  k <- nrow(hessian)
  m <- q * (q + 1L) / 2L
  io <- k - m + seq_len(m)
  if (all(is.finite(hessian)) && .at_boundary(theta, q)) {
    e <- eigen(0.5 * (hessian + t(hessian)), symmetric = TRUE)
    # The cap keeps a small variance that the data identify (tiny dispersion).
    flat <- abs(e$values) <= min(0.5, max(1e-4, 1e-6 * max(abs(e$values)))) &
      colSums(e$vectors[io, , drop = FALSE]^2) >= 0.99
    if (any(flat) && sum(flat) < k) {
      drop_dir <- matrix(0, k, sum(flat))
      drop_dir[io, ] <- e$vectors[io, flat]
      # Orthonormal basis: first the excluded directions, then the others.
      Q <- qr.Q(qr(cbind(drop_dir, diag(k)), tol = 1e-7))[, seq_len(k), drop = FALSE]
      B <- Q[, -seq_len(sum(flat)), drop = FALSE]
      affected <- sqrt(rowSums(Q[, seq_len(sum(flat)), drop = FALSE]^2)) > 1e-3
      B[abs(B) < 1e-12] <- 0
      # Each column is one parameter or a combination of log-Cholesky entries.
      lbl <- apply(abs(B) > 1e-3, 2L, function(i) paste(par_names[i], collapse = "/"))
      inf <- .simplex_vcov(t(B) %*% hessian %*% B, lbl, what, reml)
      vc <- B %*% inf$vcov %*% t(B)
      v <- diag(vc)
      se <- ifelse(is.finite(v) & v > 0 & !affected, sqrt(pmax(v, 0)), NA_real_)
      if (inf$pseudo) se[rowSums(abs(B[, is.na(inf$se), drop = FALSE])) > 1e-6] <- NA_real_
      names(se) <- par_names
      dimnames(vc) <- list(par_names, par_names)
      warning(what, ": the random-effect covariance matrix is singular at the ",
              "estimates (a variance component at zero or a correlation of one). ",
              "No standard error is given for ",
              paste(par_names[affected], collapse = ", "),
              "; the others are conditional on the singular matrix.", call. = FALSE)
      return(list(vcov = vc, se = se, rank = inf$rank, eigenvalues = inf$eigenvalues,
                  condition = inf$condition, pseudo = TRUE))
    }
  }
  .simplex_vcov(hessian, par_names, what, reml)
}


# Internal: status message with the final gradient on the original scale.
.mixed_message <- function(msg, gradient) {
  sub("max \\|gradient\\| = [^,)]+",
      paste0("max |gradient| = ",
             formatC(max(abs(gradient)), digits = 3, format = "g", width = 1)),
      msg)
}


# Internal: ML fit of the scaled problem. From the default start, two more starts
# at the fit without random effects (standard deviations exp(-3) and exp(1)) are
# run when that run does not converge or when some response lies where the
# log-density is not concave in eta (with at most `n_multi` observations).
# Returns the best fit, the distinct converged solutions and that flag.
.simplex_mixed_ml <- function(start, user_start, n_fixed, q, n, run, crit,
                              fixed_start, is_ok, skip = FALSE, n_multi = 1000L) {
  if (skip) return(list(best = NULL, solutions = list(), several = FALSE))
  best <- run(start)
  if (user_start) {
    if (!inherits(best, "error")) {
      best <- .mixed_leave_boundary(best, q, run, crit, "value")
    }
    return(list(best = best, solutions = list(best), several = FALSE))
  }

  solutions <- if (is_ok(best)) list(best) else list()
  several <- n <= n_multi && (inherits(best, "error") || best$n_nonconcave > 0L)
  fx <- tryCatch(fixed_start(), error = function(e) NULL)
  if (!is.null(fx) && all(is.finite(fx))) {
    at_sd <- function(s) c(fx, .omega_from_sd(diag(q), rep(s, q)))
    if (several || !is_ok(best)) {
      for (s in exp(c(-3, 1))) {
        f <- run(at_sd(s))
        if (is_ok(f)) solutions <- c(solutions, list(f))
        if (.better_fit(f, best, "value")) best <- f
      }
    }
    # The fit without random effects is a lower bound for the maximum.
    none <- at_sd(exp(-10))
    v0 <- crit(none, FALSE)$value
    if (!inherits(best, "error") && is.finite(v0) &&
        v0 < best$value - 1e-8 * (1 + abs(best$value))) {
      f <- .mixed_leave_boundary(run(none), q, run, crit, "value")
      if (is_ok(f)) solutions <- c(solutions, list(f))
      if (.better_fit(f, best, "value")) best <- f
    }
  }
  if (!inherits(best, "error")) {
    f <- .mixed_leave_boundary(best, q, run, crit, "value")
    if (is_ok(f) && !identical(f$par, best$par)) solutions <- c(solutions, list(f))
    best <- f
  }

  # Distinct solutions, best first.
  v <- vapply(solutions, function(f) f$value, numeric(1))
  solutions <- solutions[order(v)]
  v <- sort(v)
  keep <- c(TRUE, diff(v) > 1e-4)[seq_along(v)]
  list(best = best, solutions = solutions[keep], several = several)
}


# Internal: REML fit of the scaled problem. The starts are the converged ML
# solutions, with a singular Sigma moved to the interior; the ML fit with more
# quadrature points and the default start follow when none converges (the default
# start also when `ml$several`). The converged run with the largest l_R is kept.
.simplex_mixed_reml <- function(ml, start, user_start, q, n, run, crit, is_ok, fine) {
  best <- NULL
  failed <- 0L
  try_from <- function(s0) {
    if (is.null(s0) || failed >= 3L) return(invisible())
    f <- run(s0)
    if (!is_ok(f)) failed <<- failed + 1L
    if (.better_fit(f, best, "reml_value")) best <<- f
    if (is.null(best)) best <<- f
    invisible()
  }
  finish <- function(f) {
    if (inherits(f, "error")) return(f)
    .mixed_leave_boundary(f, q, run, crit, "reml_value")
  }
  if (user_start) {
    try_from(start)
    return(finish(best))
  }

  for (f in ml$solutions) try_from(.raise_null(as.numeric(f$par), q, exp(-2)))
  if (!is_ok(best)) {
    f <- fine()
    if (is_ok(f)) try_from(.raise_null(as.numeric(f$par), q, exp(-2)))
  }
  if (!is_ok(best) || ml$several) try_from(start)
  if (inherits(best, "error")) return(best)

  best <- finish(best)
  if (.at_boundary(best$par, q)) {
    # An interior maximum can exist next to a maximum at zero variance.
    f <- run(.raise_null(as.numeric(best$par), q, exp(-1)))
    if (.better_fit(f, best, "reml_value")) best <- f
  } else {
    for (f in ml$solutions) {
      if (.at_boundary(f$par, q) &&
          crit(as.numeric(f$par), FALSE)$value <
            best$reml_value - 1e-8 * (1 + abs(best$reml_value))) {
        f <- finish(run(as.numeric(f$par)))
        if (.better_fit(f, best, "reml_value")) best <- f
      }
    }
  }
  best
}


#' Fast Simplex Mixed-Effects Regression with Variable Dispersion
#'
#' @description
#' Fits a two-level (nested) simplex mixed model for continuous proportions in
#' the open interval \eqn{(0, 1)} by maximum marginal likelihood (ML) or
#' restricted maximum likelihood (REML), using adaptive Gauss-Hermite
#' quadrature (AGHQ). Conditional on a cluster random effect
#' \eqn{b_j \sim N_q(0, \Sigma)},
#' \deqn{y_{ij} \mid b_j \sim \mathrm{Simplex}(\mu_{ij}, \phi_{ij}), \quad
#'       g(\mu_{ij}) = x_{ij}^\top\beta + z_{ij}^\top b_j, \quad
#'       \log\phi_{ij} = w_{ij}^\top\gamma.}
#' The fixed-effects mean and dispersion submodels use the same multi-part
#' \pkg{Formula} interface as [fastsimplexreg()]; the random effects and the
#' grouping factor are given through `random`.
#'
#' @details
#' The marginal likelihood integrates the cluster random effects out with AGHQ
#' (Pinheiro and Bates, 1995) with `nAGQ` points per dimension. With
#' \eqn{\Sigma = D D^\top}, \eqn{b_j = D v_j} and \eqn{v_j \sim N_q(0, I)},
#' the integral is computed over the standardized effects \eqn{v_j}. The nodes
#' are \eqn{\hat v_j + \sqrt{2}\, C_j t_k}, where \eqn{\hat v_j(\theta)} is the
#' mode of the log-integrand in \eqn{v}, \eqn{R_j} is the upper-triangular
#' Cholesky factor of its observed curvature
#' \eqn{Q_j(\theta) = R_j^\top R_j} at the mode, and \eqn{C_j = R_j^{-1}} (so
#' \eqn{C_j C_j^\top = Q_j^{-1}}). No inverse of \eqn{\Sigma} is needed, and a
#' singular \eqn{\Sigma} is a regular point. `nAGQ = 1` is the Laplace
#' approximation. The fit maximizes the `nAGQ`-point approximation that is
#' reported as `logLik`, using its exact gradient: the derivative of the
#' quadrature sum at fixed nodes plus the movement of the nodes through
#' \eqn{\hat v_j(\theta)} (implicit function theorem) and through
#' \eqn{C_j}, which involves third derivatives of the simplex log-density in
#' the linear predictor (Stringer, 2023). The Hessian used for standard errors
#' is the central-difference Jacobian of this gradient.
#'
#' The integration error of the approximation depends on the cluster sizes and
#' on the dispersion: it is small for large clusters with moderate dispersion,
#' and small clusters with large dispersion may need many quadrature points.
#' Check that the estimates are stable by refitting with a larger `nAGQ`, for
#' example `update(fit, nAGQ = 25)`. The nodes and weights are accurate to
#' rounding for every allowed `nAGQ` (1 to 200); very small weights are kept on
#' the logarithmic scale.
#'
#' The conditional mode maximizes the log-integrand \eqn{h_j(b)}. When every
#' response of a cluster lies in a link-specific central range (for the logit
#' link, about 0.03 to 0.97), the simplex log-density is concave in the linear
#' predictor and \eqn{h_j} has a single maximum. Otherwise \eqn{h_j} can have
#' several local maxima; the mode is then the highest local maximum found by
#' Newton ascents started from a grid over the region that can contain it
#' (\eqn{q \le 2}) or from several points (\eqn{q \ge 3}). Where two maxima
#' have similar heights, the approximate log-likelihood is discontinuous in
#' \eqn{\theta} at the points where the highest maximum changes from one to the
#' other. The jump is largest for small `nAGQ` and shrinks as `nAGQ` grows,
#' because the exact marginal likelihood is continuous. A fit with several
#' maxima in some cluster at the estimates gives a warning and stores the number
#' of such clusters in `n_multimodal`; use `nAGQ` of 25 or more in that case.
#'
#' **Units of the covariates.** Each column of the three designs is divided by
#' its root mean square before the optimization, and the estimates, covariance
#' matrix, Hessian, gradient, log-likelihoods and random effects are returned in
#' the units of the data. Rescaling a covariate therefore changes only the units
#' of the results (and \eqn{\ell_R}, below, by a constant). `start` is also
#' given in the units of the data.
#'
#' **Convergence.** At the returned estimate, with gradient \eqn{g} and Hessian
#' \eqn{H} of the minimized objective for the scaled columns, `convergence = 0`
#' means that the Newton decrement \eqn{g^\top H^{-1} g \le} `grad_tol` when
#' \eqn{H} is positive definite, and that \eqn{\max_j |g_j| \le} `grad_tol` when
#' it is not. The Newton decrement does not depend on the units of the covariates;
#' it is proportional to the weights, as the information is. Its square root
#' bounds the distance to the optimum of the local quadratic approximation in
#' standard errors. For REML, \eqn{g} holds the score of \eqn{\beta} and the
#' gradient of \eqn{-\ell_R(\psi)}, with the corresponding diagonal blocks of
#' \eqn{H}. `convergence = 1` means that `maxit` iterations were used without
#' meeting this condition, and `convergence = 2` that the optimizer stopped at a
#' point that does not meet it; `message` states the final \eqn{\max_j |g_j|} in
#' the original units and the Newton decrement.
#'
#' **Singular covariance.** The maximum can lie on the boundary, where
#' \eqn{\Sigma} is singular: a variance component at zero or a correlation of
#' one. The gradient in the log-Cholesky parameters \eqn{\omega} then vanishes
#' whatever the likelihood does. When \eqn{\Sigma} has a direction with standard
#' deviation below \eqn{e^{-4}} on the scale of the linear predictor, the
#' log-likelihood is therefore evaluated at larger variances in that direction,
#' together with its one-sided derivative in the variance, and the iterations
#' are restarted from any better point. The fit has code 0 at the boundary only
#' when the log-likelihood does not rise from it, and the better of the
#' solutions is returned. Directions in which \eqn{H} is flat for this reason
#' are left out of the Newton decrement, which is then the one for the other
#' directions. The parameters in \eqn{\omega} that define them have no standard
#' error, and the other standard errors are conditional on the singular
#' \eqn{\Sigma}, with a warning.
#'
#' **Several maxima.** The log-likelihood can have several local maxima, mainly
#' when some responses lie outside the central range described above, and the
#' estimates are a local maximum. Unless `start` is given, two more runs from
#' the fit without random effects, with standard deviations \eqn{e^{-3}} and
#' \eqn{e}, are made when the first one does not converge or, with at most 1000
#' observations, when some response lies outside that range. The converged
#' solution with the highest log-likelihood is returned. With few quadrature
#' points the approximate log-likelihood can rise without bound next to
#' parameter values where a conditional mode is degenerate, so higher values
#' reached by runs that did not converge are not used. When the model without
#' random effects has a higher log-likelihood, the iterations are also started
#' from it. A global maximum is not guaranteed.
#'
#' The per-cluster inner mode-finding, quadrature and gradient are
#' implemented in C++ (`RcppArmadillo`, `BLAS`) and parallelized over clusters
#' with OpenMP, so the fit scales to large nested data sets. The random-effect
#' covariance \eqn{\Sigma = D D^\top} is estimated on an unconstrained
#' log-Cholesky scale, guaranteeing a positive-definite estimate.
#'
#' With `type = "REML"`, the dispersion coefficients and the variance
#' components, \eqn{\psi = (\gamma, \omega)}, maximize the restricted
#' log-likelihood
#' \deqn{\ell_R(\psi) = \ell_m\{\hat\beta(\psi), \psi\} -
#'       \frac{1}{2} \log \det H_{\beta\beta}\{\hat\beta(\psi), \psi\},}
#' where \eqn{\ell_m} is the AGHQ marginal log-likelihood,
#' \eqn{\hat\beta(\psi)} maximizes \eqn{\ell_m(\beta, \psi)} over
#' \eqn{\beta}, and \eqn{H_{\beta\beta} = -\partial^2 \ell_m / \partial\beta
#' \partial\beta^\top} is the observed fixed-effect information, obtained by
#' central differences of the exact gradient of \eqn{\ell_m}. \eqn{\ell_R} is the
#' restricted likelihood obtained by integrating the mean coefficients out of
#' the AGHQ marginal likelihood with the Laplace approximation under a flat
#' prior on \eqn{\beta}, i.e. the Laplace approximation of
#' \eqn{\log \int L_m(\beta, \psi)\, d\beta}; in the linear mixed model
#' this integral gives the REML criterion of Patterson and Thompson (1971).
#' The constant
#' \eqn{(p/2) \log(2\pi)} is omitted, as in [fastsimplexreg()]. The random
#' effects remain integrated by AGHQ; only \eqn{\beta} is integrated by the
#' Laplace approximation. \eqn{\ell_R} is defined at \eqn{\psi} when
#' \eqn{\hat\beta(\psi)} solves the score equation and
#' \eqn{H_{\beta\beta}} is positive definite; the line search rejects other
#' points. The estimates are a local maximum of \eqn{\ell_R}, which is
#' unbounded above where \eqn{H_{\beta\beta}} approaches singularity. With few
#' quadrature points and clusters with several modes, \eqn{\ell_R} can be too
#' irregular to have a local maximum near the ML estimates; the search then stops
#' after 12 consecutive, or 40 in total, trial points without progress, with code 2, and a
#' larger `nAGQ` is needed. The accuracy of the Laplace
#' approximation over \eqn{\beta} is measured at the estimates: along each
#' eigenvector \eqn{v} of \eqn{H_{\beta\beta}} with eigenvalue
#' \eqn{\lambda}, with the columns of the mean design scaled to unit root mean
#' square, `reml_laplace_rise` is the mean increase of
#' \eqn{-\ell_m} at \eqn{\hat\beta \pm v / \sqrt{\lambda}}, which is 0.5
#' when \eqn{\ell_m} is quadratic in \eqn{\beta}. Values outside 0.25 to 0.75
#' give a warning. Unless `start` is given, the iterations start from each
#' converged ML solution, with a singular \eqn{\Sigma} moved to the interior, and,
#' when none of these runs converges, from the ML estimates obtained with more
#' quadrature points and then from the default starting values (also used when
#' ML needed the additional starts). The converged run with the largest
#' \eqn{\ell_R} is returned, after the same check at the boundary as for ML.
#' Multiplying a mean covariate by \eqn{c > 0} lowers \eqn{\ell_R} by the constant
#' \eqn{\log c}, so values of \eqn{\ell_R} are comparable only between fits with
#' the same mean design. \eqn{\ell_R} is maximized by BFGS over \eqn{\psi},
#' followed by Newton refinement, solving for \eqn{\hat\beta(\psi)} by Newton
#' iterations at each step. Its gradient is the total derivative of
#' \eqn{\ell_R} along \eqn{\hat\beta(\psi)}: the exact gradient of
#' \eqn{\ell_m}, with \eqn{\partial\hat\beta / \partial\psi^\top} from
#' the implicit function theorem, plus central differences of
#' \eqn{\log \det H_{\beta\beta}} along the tangent of the profile path.
#' The reported \eqn{\hat\beta} is \eqn{\hat\beta(\hat\psi)}.
#' The covariance of \eqn{\hat\psi}, \eqn{V_\psi}, is the inverse of a
#' finite-difference Hessian of \eqn{-\ell_R}. With
#' \eqn{J = \partial\hat\beta / \partial\psi^\top =
#' -H_{\beta\beta}^{-1} H_{\beta\psi}} at \eqn{\hat\psi}, where
#' \eqn{H_{\beta\psi} = -\partial^2 \ell_m / \partial\beta \partial\psi^\top}
#' is obtained by central differences of the exact gradient, the delta method gives
#' \eqn{\mathrm{Var}(\hat\beta) = H_{\beta\beta}^{-1} + J V_\psi J^\top} and
#' \eqn{\mathrm{Cov}(\hat\beta, \hat\psi) = J V_\psi}, which account for
#' the estimation of \eqn{\psi}. ML estimates of the variance components can
#' be biased in small samples (Bonat et al., 2018), and REML adjusts for the
#' estimation of \eqn{\beta}. `logLik`, `AIC` and `BIC` use the marginal
#' log-likelihood at the REML estimates, and the value of \eqn{\ell_R} is
#' stored as `reml_logLik`.
#' A REML fit takes markedly longer than an ML fit of the same model.
#'
#' This function supports a single grouping factor (two-level nesting), Gaussian
#' random effects in the mean submodel, and fixed-effect (variable) dispersion.
#'
#' Columns of the mean or dispersion design that are linear combinations of
#' earlier columns (aliased) are detected using pivoted QR as in [stats::lm()],
#' reported in a warning and omitted from the numerical optimization. Their
#' coefficients and standard errors are reported as `NA`, while `vcov` and
#' `hessian` cover the estimable parameters only. For REML fits `hessian` is
#' the information matrix whose inverse is the delta-method covariance
#' described above.
#'
#' @param formula A multi-part formula `y ~ mean_terms | dispersion_terms`. When
#'   the dispersion part is omitted the dispersion is constant. Each part may
#'   carry its own `offset()` term, added to the linear predictor of that
#'   submodel on its own link scale, kept separate per submodel and rebuilt from
#'   `newdata` in [predict.simplex_fast_mixed()].
#' @param data A `data.frame` (or object coercible to one) containing the
#'   response, covariates and grouping factor.
#' @param random A one-sided formula giving the random-effects design and the
#'   grouping factor, `~ z1 + z2 | group` (lme4-style bar). `~ 1 | group` is a
#'   random intercept; `~ 1 + x1 | group` a random intercept and slope. Offset
#'   terms are not permitted in `random`. The call stops when a column of the
#'   random-effects design is a linear combination of the others, because
#'   \eqn{\Sigma} is then not identified.
#' @param link Mean link: one of `"logit"`, `"probit"`, `"cloglog"`, `"neglog"`,
#'   `"loglog"` (alias for `"neglog"`) or `"cauchit"`. The dispersion uses a log
#'   link.
#' @param nAGQ Number of adaptive Gauss-Hermite quadrature points per random-
#'   effect dimension; `nAGQ = 1` is the Laplace approximation. The default is
#'   `11L` and the maximum `200L`; the tensor grid has `nAGQ^q` nodes per cluster,
#'   and the call stops when that exceeds `1e5`.
#' @param start Optional starting vector `c(beta, gamma, omega)`. When `NULL`,
#'   offset-aware link-specific starting values are used, and further ones when
#'   needed (see Details). `beta` and `gamma`
#'   correspond to the non-aliased columns of `X` and `W`, so the length is
#'   `ncol(X) + ncol(W) + q * (q + 1) / 2` of the reduced designs.
#' @param maxit Maximum number of BFGS iterations.
#' @param rel_tol Tolerance on the relative change of the objective between two
#'   BFGS iterations, \eqn{|f_{k-1} - f_k| / (1 + |f_{k-1}|)}.
#' @param grad_tol Tolerance on the Newton decrement \eqn{g^\top H^{-1} g} when
#'   the Hessian \eqn{H} is positive definite, and on \eqn{\max_j |g_j|}
#'   otherwise (see Details).
#' @param n_threads Number of OpenMP threads; the loop over clusters is
#'   parallelized. Use `0L` to request all threads available to the backend.
#'   Defaults to `1L`. For higher-dimensional random effects (`q > 3`) with
#'   `n_threads != 1L`, \pkg{RhpcBLASctl} (if installed) temporarily pins BLAS
#'   to one thread during optimization to prevent oversubscription.
#' @param inference Logical; compute the Hessian, covariance matrix and standard
#'   errors.
#' @param hessian_rel_step Relative step for the central-difference Hessian
#'   computed from the exact gradient of the marginal log-likelihood (for
#'   `type = "REML"`, of its \eqn{\beta} block \eqn{H_{\beta\beta}}).
#' @param inner_maxit Maximum iterations of the per-cluster inner solver.
#'   Must be at least `10L` so the inner solver reaches the posterior mode.
#' @param inner_tol Convergence tolerance of the inner Fisher-scoring solver;
#'   the mode is then refined by Newton steps on the observed curvature.
#' @param trace Logical; print optimizer progress.
#' @param subset Optional expression selecting a subset of observations,
#'   evaluated inside `data` as in [stats::lm()] -- for example
#'   `subset = x1 > 0`. A plain index, logical or row-name vector also works.
#' @param na.action Missing-data handler (such as [stats::na.omit()] or
#'   [stats::na.exclude()]).
#' @param model,x,y Logical; store the model frame, the design matrices, and the
#'   response in the fitted object. The stored mean and dispersion designs are
#'   the full ones, aliased columns included.
#' @param control Optional control list created by [fastsimplexreg.control()].
#'   When supplied, its entries supply defaults for `maxit`, `rel_tol`,
#'   `grad_tol`, `n_threads`, `inference`, `hessian_rel_step`, `inner_maxit`,
#'   `inner_tol` and `trace` unless overridden by explicit arguments in the
#'   call.
#' @param weights Optional non-negative finite prior observation weights with
#'   strictly positive sum, evaluated inside `data` first and then in the
#'   calling frame (matching [stats::lm()] and [stats::glm()]) and aligned with
#'   `subset` and `na.action`. Rows with zero weight are left out of the
#'   estimation, of the detection of aliased columns, and of `nobs`, `ngrps`,
#'   `df.residual` and `BIC`, but they have fitted values.
#' @param type Character string selecting the estimation criterion: `"ML"`
#'   (default, maximum marginal likelihood) or `"REML"` (restricted maximum
#'   likelihood; see Details).
#'
#' @return An object of S3 class `"simplex_fast_mixed"`: a list whose main
#'   components are `coefficients` (a list with the `mean` and `dispersion`
#'   fixed-effect estimates), `par` (the full vector `c(beta, gamma, omega)`,
#'   with `NA` for aliased coefficients), `aliased` (a named logical over the
#'   fixed-effect parameters, `TRUE` where aliased), `omega` (the packed
#'   log-Cholesky parameters), `D` (the Cholesky factor) and `Sigma` (the
#'   estimated random-effect covariance), `ranef` (the empirical-Bayes modes, a
#'   groups-by-`q` matrix) with `ranef.postvar`, both evaluated at `par`, `standard_errors` (full length,
#'   `NA` for aliased coefficients), `vcov` and `hessian` (over the estimable
#'   parameters only), `inference`, `fitted.values` (means conditional on the
#'   random-effect modes), `dispersion.values`, `linear.predictors`,
#'   `residuals` (response residuals), `pseudo.r.squared` (squared correlation
#'   between \eqn{g(y)} and the conditional mean linear predictor
#'   \eqn{\hat\eta_\mu}, following Ferrari and Cribari-Neto, 2004; `0` when
#'   \eqn{\hat\eta_\mu} is constant), `logLik` (the marginal log-likelihood),
#'   `estimation_type` (`"ML"` or `"REML"`), `reml_logLik` (the maximized
#'   \eqn{\ell_R} for REML fits, `NULL` otherwise), `reml_laplace_rise` (the
#'   diagnostic of the Laplace approximation over \eqn{\beta} described in
#'   Details, `NULL` for ML fits), `AIC`, `BIC`, `nobs` and `ngrps` (the numbers
#'   of observations with positive weight and of clusters that have any),
#'   `groups`, `nAGQ`, `q`, `n_multimodal` (the number of clusters
#'   whose conditional log-density has more than one local maximum at the
#'   estimates), `df` (the number of estimable parameters),
#'   `df.residual`, `convergence`, `message`, `iterations`, `gradient` (of the
#'   negative marginal log-likelihood; for REML fits, its \eqn{\beta} block
#'   followed by the gradient of \eqn{-\ell_R} in \eqn{\psi}), the `offset`
#'   applied to each submodel and the
#'   stored `terms`/`design` metadata used for prediction. The same inference
#'   diagnostics as [fastsimplexreg()] are stored: `vcov_rank`, `vcov_pseudo`,
#'   `vcov_eigenvalues`, `vcov_condition` and `n_saturated`.
#'
#' @references
#' Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric models on
#' the simplex. *Journal of Multivariate Analysis*, **39**(1), 106--116.
#' \doi{10.1016/0047-259X(91)90008-P}
#'
#' Bonat, W. H., Lopes, J. E., Shimakura, S. E. and Ribeiro Jr., P. J. (2018).
#' Likelihood analysis for a class of simplex mixed models.
#' *Chilean Journal of Statistics*, **9**(2), 3--17.
#'
#' Ferrari, S. L. P. and Cribari-Neto, F. (2004).
#' Beta regression for modelling rates and proportions.
#' *Journal of Applied Statistics*, **31**(7), 799--815.
#' \doi{10.1080/0266476042000214501}
#'
#' Patterson, H. D. and Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. *Biometrika*, **58**(3),
#' 545--554. \doi{10.1093/biomet/58.3.545}
#'
#' Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the log-likelihood
#' function in the nonlinear mixed-effects model. *Journal of Computational and
#' Graphical Statistics*, **4**(1), 12--35.
#' \doi{10.1080/10618600.1995.10474663}
#'
#' Stringer, A. (2023). Exact gradient evaluation for adaptive quadrature
#' approximate marginal likelihood in mixed models for grouped data.
#' *arXiv preprint* arXiv:2310.01589.
#'
#' @seealso [fastsimplexreg()], [fastsimplexreg.control()], [fixef()],
#'   [ranef()], [VarCorr()]
#'
#' @examples
#' set.seed(1)
#' J <- 60; nj <- 8; n <- J * nj
#' dat <- data.frame(
#'   g  = factor(rep(seq_len(J), each = nj)),
#'   x1 = rnorm(n),
#'   z1 = rnorm(n)
#' )
#' b <- rnorm(J, 0, 0.7)[dat$g]
#' mu <- simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit")
#' dat$y <- rsimplex(n, mu, exp(-0.4 + 0.3 * dat$z1))
#' fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
#'                            nAGQ = 7, n_threads = 1)
#' summary(fit)
#' VarCorr(fit)
#'
#' # Restricted maximum likelihood for the dispersion and variance components.
#' fit_reml <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
#'                                 nAGQ = 7, n_threads = 1, type = "REML")
#' VarCorr(fit_reml)
#'
#' # Real data: gasoline yield with a random intercept per crude-oil batch.
#' if (requireNamespace("betareg", quietly = TRUE)) {
#'   data("GasolineYield", package = "betareg")
#'   gy <- fastsimplexregmixed(yield ~ temp, random = ~ 1 | batch,
#'                             data = GasolineYield, link = "logit", nAGQ = 15)
#'   summary(gy)
#' }
#'
#' @export
fastsimplexregmixed <- function(
    formula,
    data,
    random,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    nAGQ = 11L,
    start = NULL,
    maxit = 300L,
    rel_tol = 1e-9,
    grad_tol = 1e-6,
    n_threads = 1L,
    inference = TRUE,
    hessian_rel_step = 1e-5,
    inner_maxit = 50L,
    inner_tol = 1e-8,
    trace = FALSE,
    subset = NULL,
    na.action = stats::na.omit,
    model = TRUE,
    x = FALSE,
    y = TRUE,
    control = NULL,
    weights = NULL,
    type = c("ML", "REML")) {

  if (missing(random)) {
    stop("'random' must be supplied, e.g. random = ~ 1 | group.", call. = FALSE)
  }

  if (!is.null(control)) {
    control <- .simplex_check_control_obj(control)
    if (missing(maxit)) maxit <- control$maxit
    if (missing(rel_tol)) rel_tol <- control$rel_tol
    if (missing(grad_tol)) grad_tol <- control$grad_tol
    if (missing(n_threads)) n_threads <- control$n_threads
    if (missing(inference)) inference <- control$inference
    if (missing(hessian_rel_step)) hessian_rel_step <- control$hessian_rel_step
    if (missing(inner_maxit)) inner_maxit <- control$inner_maxit
    if (missing(inner_tol)) inner_tol <- control$inner_tol
    if (missing(trace)) trace <- control$trace
  }

  type <- match.arg(type)
  n_threads <- .simplex_check_threads(n_threads)
  ctrl <- .simplex_check_control(
    maxit = maxit,
    rel_tol = rel_tol,
    grad_tol = grad_tol,
    hessian_rel_step = hessian_rel_step,
    inner_tol = inner_tol
  )

  nAGQ_in <- nAGQ
  nAGQ <- as.integer(nAGQ)
  if (length(nAGQ) != 1L || is.na(nAGQ) || nAGQ < 1L) {
    stop("'nAGQ' must be a single positive integer.", call. = FALSE)
  }
  if (nAGQ > 200L) {
    stop("'nAGQ' must be at most 200.", call. = FALSE)
  }
  if (length(nAGQ_in) == 1L && is.numeric(nAGQ_in) && !is.na(nAGQ_in) &&
      nAGQ_in != nAGQ) {
    warning("'nAGQ' was truncated from ", format(nAGQ_in), " to ", nAGQ, ".",
            call. = FALSE)
  }

  inner_maxit <- as.integer(inner_maxit)
  if (length(inner_maxit) != 1L || is.na(inner_maxit) || inner_maxit < 1L) {
    stop("'inner_maxit' must be a single positive integer.", call. = FALSE)
  }
  if (inner_maxit < 10L) {
    stop("'inner_maxit' must be at least 10 so the inner solver reaches the ",
         "posterior mode before the AGHQ expansion is formed.", call. = FALSE)
  }

  link_spec <- .normalize_simplex_link(link)
  data <- .simplex_check_data(data)
  subset_idx <- .simplex_eval_subset(substitute(subset), data, parent.frame())
  weights_vec <- .simplex_eval_weights(substitute(weights), data, parent.frame())
  design <- .build_simplex_mixed_matrices(
    formula = formula,
    random = random,
    data = data,
    subset = subset_idx,
    na.action = na.action,
    weights = weights_vec
  )

  response <- design$y
  X <- design$X
  W <- design$W
  Z <- design$Z
  group <- design$group

  # Rows with zero weight are left out of the estimation and only predicted.
  used <- if (is.null(design$weights)) rep(TRUE, length(response)) else design$weights > 0

  alias <- .simplex_check_alias(X, W, design$weights)
  # Aliased random-effect columns leave Sigma unidentified, so they are an error.
  alias_re <- .simplex_aliased_weighted(Z, design$weights)
  if (any(alias_re)) {
    stop("The random-effects design is rank deficient: ",
         paste(colnames(Z)[alias_re], collapse = ", "), " ",
         if (sum(alias_re) == 1L) "is" else "are",
         " a linear combination of the other columns of 'random', so the ",
         "random-effect covariance is not identified. Remove ",
         if (sum(alias_re) == 1L) "it" else "them", " from 'random'.",
         call. = FALSE)
  }
  alias_x <- alias$x
  alias_w <- alias$z
  X_full <- X
  W_full <- W
  X <- X[, !alias_x, drop = FALSE]
  W <- W[, !alias_w, drop = FALSE]
  p <- ncol(X)
  r <- ncol(W)
  q <- ncol(Z)
  J_all <- nlevels(group)
  m <- q * (q + 1L) / 2L
  n_all <- length(response)
  n <- sum(used)
  # Clusters and cluster sizes over the rows with positive weight.
  gi <- as.integer(group)
  sizes_used <- tabulate(gi[used], nbins = J_all)
  has_data <- sizes_used > 0L
  J <- sum(has_data)

  n_nodes <- nAGQ^q
  if (n_nodes > 1e5) {
    stop("The adaptive quadrature grid would have nAGQ^q = ", format(n_nodes),
         " nodes per cluster (q = ", q, " random effects, nAGQ = ", nAGQ,
         "). Reduce 'nAGQ' or the number of random-effect terms.", call. = FALSE)
  }
  if (q > 3L) {
    warning("q = ", q, " random-effect terms: adaptive Gauss-Hermite quadrature ",
            "is intended for q <= 3. Estimation may be slow and less accurate.",
            call. = FALSE)
  }

  if (J < 2L) {
    stop("The grouping factor '", design$group_name, "' has ", J,
         " level(s). A random effect needs at least 2 sampled levels.",
         call. = FALSE)
  }
  grp_sizes <- sizes_used[has_data]
  if (all(grp_sizes <= 1L)) {
    warning("Every cluster of '", design$group_name, "' contains a single ",
            "observation, so the random effect is not separable from the ",
            "residual variation. The variance component will collapse towards ",
            "zero and its standard error is meaningless.", call. = FALSE)
  } else if (min(grp_sizes) < q) {
    warning(sum(grp_sizes < q), " of ", J, " cluster(s) of '",
            design$group_name, "' have fewer than q = ", q, " observations, ",
            "so their random effects are not identified by their own data ",
            "alone and rest entirely on the shrinkage towards Sigma.",
            call. = FALSE)
  }

  # Group-contiguous ordering and CSR offsets in O(N) over all rows.
  starts <- as.integer(c(0L, cumsum(tabulate(gi, nbins = J_all))))
  already_sorted <- !is.unsorted(gi)
  if (already_sorted) {
    ord <- seq_len(n_all)
    inv_ord <- ord
  } else {
    ord <- order(gi, method = "radix")
    inv_ord <- integer(n_all)
    inv_ord[ord] <- seq_len(n_all)
  }

  # Each covariate is divided by its root mean square, so that the optimizer and
  # the difference steps do not depend on the units of the data.
  sc <- .mixed_scaling(.column_rms(X, design$weights),
                       .column_rms(W, design$weights),
                       .column_rms(Z, design$weights))
  scaled_rows <- function(M, s, rows) {
    out <- M[rows, , drop = FALSE]
    for (j in seq_along(s)) out[, j] <- out[, j] / s[j]
    storage.mode(out) <- "double"
    dimnames(out) <- NULL
    out
  }
  take <- function(v, rows) if (is.null(v)) NULL else .as_double_fast(v[rows])

  # Ordered data of the rows used in the estimation.
  fit_rows <- if (n == n_all) ord else ord[used[ord]]
  fit_starts <- as.integer(c(0L, cumsum(grp_sizes)))
  y_fit <- .as_double_fast(response[fit_rows])
  X_fit <- scaled_rows(X, sc$x, fit_rows)
  W_fit <- scaled_rows(W, sc$w, fit_rows)
  Z_fit <- scaled_rows(Z, sc$z, fit_rows)
  off_mu_fit <- take(design$offset_mu, fit_rows)
  off_phi_fit <- take(design$offset_phi, fit_rows)
  w_fit <- take(design$weights, fit_rows)

  user_start <- !is.null(start)
  if (user_start) {
    start <- as.numeric(start)
    if (length(start) != p + r + m || any(!is.finite(start))) {
      stop("'start' must be a finite numeric vector of length ncol(X) + ncol(W) + q(q+1)/2, ",
           "counting only the non-aliased columns of X and W.", call. = FALSE)
    }
    start <- sc$shift + sc$mult * start
  } else {
    start <- .simplex_mixed_start(
      y_fit, X_fit, W_fit, Z_fit,
      link = link_spec$name,
      offset_mu = off_mu_fit,
      offset_phi = off_phi_fit,
      n_threads = n_threads,
      weights = w_fit
    )
  }

  # Pin BLAS threads only when q > 3 (where Armadillo delegates per-cluster
  # linear algebra to BLAS) and OpenMP uses multiple threads.
  if (q > 3L && n_threads != 1L && requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    .blas_old <- try(RhpcBLASctl::blas_get_num_procs(), silent = TRUE)
    if (!inherits(.blas_old, "try-error") && is.numeric(.blas_old) &&
        length(.blas_old) == 1L && !is.na(.blas_old) && .blas_old >= 1L) {
      on.exit(try(RhpcBLASctl::blas_set_num_threads(.blas_old), silent = TRUE),
              add = TRUE)
      try(RhpcBLASctl::blas_set_num_threads(1L), silent = TRUE)
    }
  }

  # Optimizers and objectives on the scaled problem.
  run_ml <- function(s0, points = nAGQ) {
    tryCatch(
      simplex_mixed_bfgs_cpp(
        start = s0, y = y_fit, X = X_fit, Z = Z_fit, W = W_fit,
        starts = fit_starts, q = as.integer(q), mean_link = link_spec$id,
        nAGQ = points, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
        grad_tol = ctrl$grad_tol, n_threads = n_threads,
        inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
        trace = isTRUE(trace) && type == "ML", off_mu_ = off_mu_fit,
        off_phi_ = off_phi_fit, weights_ = w_fit
      ),
      error = identity
    )
  }
  crit_ml <- function(th, grad) {
    ev <- simplex_mixed_eval_cpp(
      theta = th, y = y_fit, X = X_fit, Z = Z_fit, W = W_fit,
      starts = fit_starts, q = as.integer(q), mean_link = link_spec$id,
      nAGQ = nAGQ, n_threads = n_threads, inner_maxit = inner_maxit,
      inner_tol = ctrl$inner_tol, off_mu_ = off_mu_fit, off_phi_ = off_phi_fit,
      weights_ = w_fit
    )
    list(value = if (isTRUE(ev$valid)) ev$value else Inf, gradient = ev$gradient)
  }
  run_reml <- function(s0) {
    tryCatch(
      simplex_mixed_reml_cpp(
        start = s0, y = y_fit, X = X_fit, Z = Z_fit, W = W_fit,
        starts = fit_starts, q = as.integer(q), mean_link = link_spec$id,
        nAGQ = nAGQ, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
        grad_tol = ctrl$grad_tol, n_threads = n_threads,
        inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
        trace = isTRUE(trace), off_mu_ = off_mu_fit, off_phi_ = off_phi_fit,
        weights_ = w_fit, rel_step = ctrl$hessian_rel_step,
        hessian = isTRUE(inference)
      ),
      error = identity
    )
  }
  crit_reml <- function(th, grad) {
    ev <- simplex_mixed_reml_eval_cpp(
      theta = th, y = y_fit, X = X_fit, Z = Z_fit, W = W_fit,
      starts = fit_starts, q = as.integer(q), mean_link = link_spec$id,
      nAGQ = nAGQ, n_threads = n_threads, inner_maxit = inner_maxit,
      inner_tol = ctrl$inner_tol, off_mu_ = off_mu_fit, off_phi_ = off_phi_fit,
      weights_ = w_fit, rel_step = ctrl$hessian_rel_step, need_grad = grad
    )
    list(value = if (isTRUE(ev$valid)) ev$value else Inf,
         gradient = if (is.null(ev$gradient)) NA_real_ else ev$gradient)
  }
  converged_fit <- function(f) {
    !is.null(f) && !inherits(f, "error") &&
      identical(as.integer(f$convergence), 0L) && all(is.finite(f$par))
  }

  ml <- .simplex_mixed_ml(
    start = start, user_start = user_start, n_fixed = p + r, q = q, n = n,
    run = run_ml, crit = crit_ml, is_ok = converged_fit,
    fixed_start = function() {
      fx <- simplex_bfgs_cpp(
        start = start[seq_len(p + r)], y = y_fit, X = X_fit, Z = W_fit,
        mean_link = link_spec$id, maxit = ctrl$maxit, rel_tol = ctrl$rel_tol,
        grad_tol = ctrl$grad_tol, n_threads = n_threads, trace = FALSE,
        off_mu_ = off_mu_fit, off_phi_ = off_phi_fit, weights_ = w_fit
      )
      as.numeric(fx$par)
    },
    skip = type == "REML" && user_start
  )

  if (type == "REML") {
    opt <- .simplex_mixed_reml(
      ml = ml, start = start, user_start = user_start, q = q, n = n,
      run = run_reml, crit = crit_reml, is_ok = converged_fit,
      fine = function() {
        points <- max(nAGQ, if (q == 1L) 25L else if (q == 2L) 11L else 5L)
        if (points > nAGQ) run_ml(start, points) else NULL
      }
    )
  } else {
    opt <- ml$best
  }
  if (inherits(opt, "error")) stop(conditionMessage(opt), call. = FALSE)

  # Back to the units of the data: theta_s = shift + mult * theta.
  theta_s <- as.numeric(opt$par)
  grad_fit <- as.numeric(opt$gradient) * sc$mult
  opt_message <- .mixed_message(as.character(opt$message), grad_fit)
  reml_logLik <- NULL
  laplace_rise <- NULL
  if (type == "REML") {
    # log det H_bb changes by 2 sum(log(sx)) with the units of X.
    reml_logLik <- -as.numeric(opt$reml_value) - sum(log(sc$x))
    laplace_rise <- as.numeric(opt$laplace_rise)
  }

  theta <- (theta_s - sc$shift) / sc$mult
  omega <- theta[p + r + seq_len(m)]

  re_names <- colnames(Z)
  D <- simplex_mixed_D_from_omega_cpp(omega, as.integer(q))
  Sigma <- D %*% t(D)
  dimnames(Sigma) <- list(re_names, re_names)

  # Modes and posterior covariances at `theta`. A cluster whose rows all have
  # zero weight keeps the prior: mode zero and covariance Sigma.
  .warn_mode_failed(opt$b)
  ranef_mat <- matrix(0, J_all, q, dimnames = list(levels(group), re_names))
  ranef_mat[has_data, ] <- opt$b / rep(sc$z, each = J)
  postvar <- array(Sigma, c(q, q, J_all))
  postvar[, , has_data] <- as.numeric(opt$postvar) / as.numeric(outer(sc$z, sc$z))

  pred <- simplex_mixed_predict_cpp(
    theta_s, scaled_rows(X, sc$x, ord), scaled_rows(Z, sc$z, ord),
    scaled_rows(W, sc$w, ord), starts,
    as.integer(q), ranef_mat * rep(sc$z, each = J_all), link_spec$id, TRUE,
    off_mu_ = take(design$offset_mu, ord), off_phi_ = take(design$offset_phi, ord),
    n_threads = n_threads
  )
  mu <- as.numeric(pred$mu)[inv_ord]
  phi <- as.numeric(pred$phi)[inv_ord]
  eta_mu <- as.numeric(pred$eta_mu)[inv_ord]
  eta_phi <- as.numeric(pred$eta_phi)[inv_ord]

  logLik_value <- -as.numeric(opt$value)
  k <- length(theta)

  par_names <- c(.simplex_par_names(colnames(X), colnames(W)),
                 .omega_labels(re_names))
  names(theta) <- par_names
  aliased <- c(alias_x, alias_w)
  names(aliased) <- .simplex_par_names(colnames(X_full), colnames(W_full))
  par_names_full <- c(names(aliased), .omega_labels(re_names))
  est_mask <- c(!aliased, rep(TRUE, m))
  p_full <- ncol(X_full)
  r_full <- ncol(W_full)

  converged <- as.integer(opt$convergence) == 0L
  if (!converged) {
    warning("fastsimplexregmixed() did not converge (code ", opt$convergence, ": ",
            sub("\\.$", "", opt_message), "). Estimates and standard errors are unreliable; try a ",
            "larger 'nAGQ' or different starting values.", call. = FALSE)
  }
  # Clusters whose conditional log-density has several local maxima at the
  # estimates; the quadrature is centered at the highest one.
  n_multimodal <- if (is.null(opt$n_multimodal)) 0L else as.integer(opt$n_multimodal)
  if (n_multimodal > 0L) {
    warning("The conditional density of the random effects has more than one ",
            "local maximum in ", n_multimodal, " cluster(s) at the estimates. ",
            "The quadrature is centered at the highest one, so with few points ",
            "the approximate log-likelihood jumps where the highest maximum ",
            "changes. Refit with nAGQ >= 25, e.g. update(fit, nAGQ = 25), and ",
            "compare the estimates.", call. = FALSE)
  }
  # Diagnostic of the Laplace step over beta in REML: the mean rise of -l_m at
  # one standard error from beta_hat is 1/2 when -l_m is quadratic in beta.
  if (length(laplace_rise) &&
      any(!is.finite(laplace_rise) | abs(laplace_rise - 0.5) > 0.25)) {
    warning("At the REML estimates -l_m is far from quadratic in beta within ",
            "one standard error of beta_hat (mean rise ",
            paste(format(laplace_rise, digits = 3), collapse = ", "),
            "; 0.5 for a quadratic), so the Laplace integration over beta that ",
            "defines l_R is inaccurate. Refit with a larger 'nAGQ' (e.g. 25), ",
            "in particular when clusters have several modes, and compare with ",
            "type = \"ML\".", call. = FALSE)
  }

  vc <- NULL
  se <- stats::setNames(rep(NA_real_, k), par_names)
  hessian <- NULL
  vcov_rank <- NA_integer_
  vcov_pseudo <- NA
  vcov_eigenvalues <- NULL
  vcov_condition <- NA_real_

  if (isTRUE(inference) && converged && type == "REML") {
    # Information whose inverse is the delta-method covariance of
    # (beta_hat(psi_hat), psi_hat): with J = d beta_hat / d psi,
    # Var(beta) = H_bb^{-1} + J V_psi J', Cov(beta, psi) = J V_psi.
    k_psi <- k - p
    ib <- seq_len(p)
    ip <- p + seq_len(k_psi)
    hessian <- matrix(0, k, k)
    hessian[ip, ip] <- opt$hessian_psi
    if (p > 0L) {
      Hbb <- opt$H_bb
      Jb <- opt$dbeta_dpsi
      HJ <- Hbb %*% Jb
      hessian[ib, ib] <- Hbb
      hessian[ib, ip] <- -HJ
      hessian[ip, ib] <- -t(HJ)
      hessian[ip, ip] <- hessian[ip, ip] + t(Jb) %*% HJ
    }
  } else if (isTRUE(inference) && converged && ctrl$hessian_rel_step == 1e-5 &&
             !is.null(opt$hessian)) {
    # The optimizer returns the Hessian with this default step.
    hessian <- opt$hessian
  } else if (isTRUE(inference) && converged) {
    hessian <- simplex_mixed_hessian_fd_cpp(
      theta = theta_s, y = y_fit, X = X_fit, Z = Z_fit, W = W_fit,
      starts = fit_starts, q = as.integer(q), mean_link = link_spec$id, nAGQ = nAGQ,
      rel_step = ctrl$hessian_rel_step, n_threads = n_threads,
      inner_maxit = inner_maxit, inner_tol = ctrl$inner_tol,
      off_mu_ = off_mu_fit, off_phi_ = off_phi_fit,
      b_init_ = opt$b, weights_ = w_fit
    )
  }
  if (!is.null(hessian)) {
    inf <- .mixed_vcov(hessian, par_names, theta_s, q, reml = type == "REML")
    units <- outer(sc$mult, sc$mult)
    hessian <- hessian * units
    dimnames(hessian) <- list(par_names, par_names)
    vc <- inf$vcov / units
    se <- inf$se / sc$mult
    vcov_rank <- inf$rank
    vcov_pseudo <- inf$pseudo
    vcov_eigenvalues <- inf$eigenvalues
    vcov_condition <- inf$condition
  }

  theta_full <- stats::setNames(rep(NA_real_, length(par_names_full)), par_names_full)
  theta_full[est_mask] <- theta
  se_full <- stats::setNames(rep(NA_real_, length(par_names_full)), par_names_full)
  se_full[est_mask] <- se

  .warn_saturated(opt$n_saturated, n, what = "fastsimplexregmixed()")

  obs_names <- rownames(design$model)
  na_act <- attr(design$model, "na.action")
  pseudo_r2 <- .simplex_pseudo_r2(
    y = response,
    eta_mu = eta_mu,
    link = link_spec$name,
    n_threads = n_threads,
    weights = design$weights
  )
  prior_weights <- if (is.null(design$weights)) {
    NULL
  } else {
    stats::setNames(design$weights, obs_names)
  }

  out <- list(
    call = match.call(),
    formula = design$formula,
    random = random,
    link = list(mean = link_spec$name, dispersion = "log"),
    estimation_type = type,
    reml_logLik = reml_logLik,
    reml_laplace_rise = laplace_rise,
    prior.weights = prior_weights,
    coefficients = list(
      mean = stats::setNames(theta_full[seq_len(p_full)], colnames(X_full)),
      dispersion = stats::setNames(theta_full[p_full + seq_len(r_full)],
                                   colnames(W_full))
    ),
    par = theta_full,
    aliased = aliased,
    omega = stats::setNames(omega, .omega_labels(re_names)),
    D = D,
    Sigma = Sigma,
    ranef = ranef_mat,
    ranef.postvar = postvar,
    standard_errors = se_full,
    vcov = vc,
    vcov_rank = vcov_rank,
    vcov_pseudo = vcov_pseudo,
    vcov_eigenvalues = vcov_eigenvalues,
    vcov_condition = vcov_condition,
    n_saturated = as.integer(opt$n_saturated),
    hessian = hessian,
    inference = isTRUE(inference),
    na.action = na_act,
    fitted.values = stats::setNames(mu, obs_names),
    dispersion.values = stats::setNames(phi, obs_names),
    linear.predictors = list(
      mean = stats::setNames(eta_mu, obs_names),
      dispersion = stats::setNames(eta_phi, obs_names)
    ),
    residuals = stats::setNames(response - mu, obs_names),
    pseudo.r.squared = pseudo_r2,
    logLik = logLik_value,
    AIC = -2 * logLik_value + 2 * k,
    BIC = -2 * logLik_value + log(n) * k,
    nobs = n,
    ngrps = J,
    groups = group,
    group_name = design$group_name,
    df = k,
    df.residual = n - k,
    nAGQ = nAGQ,
    q = q,
    n_multimodal = n_multimodal,
    convergence = as.integer(opt$convergence),
    message = opt_message,
    iterations = as.integer(opt$iterations),
    function_evaluations = as.integer(opt$function_evaluations),
    gradient_evaluations = as.integer(opt$gradient_evaluations),
    gradient = stats::setNames(grad_fit, par_names),
    offset = list(mean = design$offset_mu, dispersion = design$offset_phi),
    terms = list(
      mean = design$terms_mean,
      dispersion = design$terms_dispersion,
      random = design$terms_random
    ),
    design = design[c(
      "terms_mean", "terms_dispersion", "terms_random",
      "xlevels_mean", "xlevels_dispersion", "xlevels_random",
      "contrasts_mean", "contrasts_dispersion", "contrasts_random",
      "group_name", "has_dispersion_formula"
    )],
    order = list(ord = ord, inv_ord = inv_ord, starts = starts),
    inner_maxit = inner_maxit,
    inner_tol = ctrl$inner_tol,
    n_threads = n_threads
  )

  if (isTRUE(model)) out$model <- design$model
  if (isTRUE(x)) out$x <- list(mean = X_full, dispersion = W_full, random = Z)
  if (isTRUE(y)) out$y <- response

  structure(out, class = "simplex_fast_mixed")
}
