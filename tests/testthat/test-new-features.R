# Tests covering link inverses/forwards, analytic observed and expected
# information, optimizer regimes, fastsimplexreg.fit(), residual families,
# diagnostic extractors, model comparison, sandwich score/bread, mixed-model
# S3 extractors and multi-dimensional random effects.

# ---------------------------------------------------------------------------
# 1. Link functions: simplex_linkfun() & simplex_linkinv()
# ---------------------------------------------------------------------------

test_that("simplex_linkfun and simplex_linkinv round-trip across all four links", {
  links <- c("logit", "probit", "cloglog", "neglog")
  etas <- c(-8, -3, -1, 0, 1, 3, 8)
  mus <- c(1e-6, 0.01, 0.25, 0.5, 0.75, 0.99, 1 - 1e-6)

  for (lk in links) {
    # eta -> mu -> eta (within IEEE-754 double precision range for each link)
    eta_sub <- switch(
      lk,
      logit = c(-8, -3, -1, 0, 1, 3, 8),
      probit = c(-5, -3, -1, 0, 1, 3, 5),
      cloglog = c(-8, -3, -1, 0, 1, 2.5),
      neglog = c(-2.5, -1, 0, 1, 3, 8)
    )
    mu_from_eta <- simplex_linkinv(eta_sub, link = lk, n_threads = 1L)
    expect_true(all(mu_from_eta > 0 & mu_from_eta < 1))
    expect_equal(simplex_linkfun(mu_from_eta, link = lk, n_threads = 1L),
                 eta_sub, tolerance = 1e-10, info = lk)

    # mu -> eta -> mu
    eta_from_mu <- simplex_linkfun(mus, link = lk, n_threads = 1L)
    expect_true(all(is.finite(eta_from_mu)))
    expect_equal(simplex_linkinv(eta_from_mu, link = lk, n_threads = 1L),
                 mus, tolerance = 1e-10, info = lk)

    # NA propagation
    mu_na <- c(0.2, NA_real_, 0.8)
    eta_na <- simplex_linkfun(mu_na, link = lk, n_threads = 1L)
    expect_true(is.na(eta_na[2L]))
    expect_true(all(is.finite(eta_na[c(1L, 3L)])))

    # Extreme mu near 0 and 1 stay finite
    mu_ext <- c(1e-12, 1 - 1e-12)
    eta_ext <- simplex_linkfun(mu_ext, link = lk, n_threads = 1L)
    expect_true(all(is.finite(eta_ext)))

    # 1 vs 4 threads bit-identical
    set.seed(11)
    big_mu <- runif(20000L, 1e-4, 1 - 1e-4)
    expect_identical(
      simplex_linkfun(big_mu, link = lk, n_threads = 4L),
      simplex_linkfun(big_mu, link = lk, n_threads = 1L)
    )
    big_eta <- rnorm(20000L, 0, 2)
    expect_identical(
      simplex_linkinv(big_eta, link = lk, n_threads = 4L),
      simplex_linkinv(big_eta, link = lk, n_threads = 1L)
    )
  }
})


# ---------------------------------------------------------------------------
# 2. Analytic observed Hessian & expected Fisher information
# ---------------------------------------------------------------------------

test_that("analytic observed Hessian matches finite-difference Hessian across all links and offsets", {
  ns <- getNamespace("fastsimplexreg")
  set.seed(101)
  n <- 400L
  dat <- data.frame(
    x1 = rnorm(n),
    x2 = rbinom(n, 1L, 0.4),
    z1 = rnorm(n),
    om = rnorm(n, 0, 0.25),
    op = rnorm(n, 0, 0.2)
  )

  for (lk in c("logit", "probit", "cloglog", "neglog")) {
    lk_id <- unname(ns$.simplex_links[[lk]])
    eta_m <- 0.1 + 0.5 * dat$x1 - 0.3 * dat$x2
    eta_p <- -0.4 + 0.3 * dat$z1
    dat$y <- rsimplex(n, simplex_linkinv(eta_m, lk), exp(eta_p))

    fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, link = lk,
                          n_threads = 1L, x = TRUE)
    H_fd <- ns$simplex_hessian_fd_cpp(
      fit$par, dat$y, fit$x$mean, fit$x$dispersion,
      mean_link = lk_id, rel_step = 1e-5, n_threads = 1L
    )
    expect_lt(max(abs(fit$hessian - H_fd)) / max(abs(H_fd)), 1e-7)

    # With mean and dispersion offsets
    dat$y_off <- rsimplex(n, simplex_linkinv(eta_m + dat$om, lk), exp(eta_p + dat$op))
    fit_off <- fastsimplexreg(
      y_off ~ x1 + x2 + offset(om) | z1 + offset(op),
      data = dat, link = lk, n_threads = 1L, x = TRUE
    )
    H_fd_off <- ns$simplex_hessian_fd_cpp(
      fit_off$par, dat$y_off, fit_off$x$mean, fit_off$x$dispersion,
      mean_link = lk_id, rel_step = 1e-6, n_threads = 1L,
      off_mu_ = dat$om, off_phi_ = dat$op
    )
    expect_lt(max(abs(fit_off$hessian - H_fd_off)) / max(abs(H_fd_off)), 1e-7)
  }
})

test_that("expected Fisher information matches closed-form block-diagonal formula including extreme eta", {
  ns <- getNamespace("fastsimplexreg")
  set.seed(102)
  n <- 300L
  X <- cbind(1, rnorm(n), rbinom(n, 1L, 0.5))
  Z <- cbind(1, rnorm(n))
  eta_mu <- as.numeric(X %*% c(0.2, 0.6, -0.4))
  eta_phi <- as.numeric(Z %*% c(-0.3, 0.4))

  # Analytical logit check: dmu = u, so w_mu = 1 / (phi * u) + 3 * u
  mu <- simplex_linkinv(eta_mu, "logit")
  u <- mu * (1 - mu)
  phi <- exp(eta_phi)
  w_mu <- 1 / (phi * u) + 3 * u
  I_ref <- matrix(0, 5L, 5L)
  I_ref[1:3, 1:3] <- crossprod(X, X * w_mu)
  I_ref[4:5, 4:5] <- 0.5 * crossprod(Z)

  I_cpp <- ns$simplex_expected_info_cpp(eta_mu, eta_phi, X, Z, mean_link = 1L, n_threads = 1L)
  expect_equal(I_cpp, I_ref, tolerance = 1e-12)
  expect_equal(
    ns$simplex_expected_info_cpp(eta_mu, eta_phi, X, Z, mean_link = 1L, n_threads = 4L),
    I_cpp, tolerance = 1e-12
  )

  # Extreme eta where u^3 would underflow without factored inv_u arithmetic
  eta_ext <- rep(100, 10L)
  X_ext <- cbind(1, seq(-1, 1, length.out = 10L))
  Z_ext <- matrix(1, 10L, 1L)
  I_ext <- ns$simplex_expected_info_cpp(eta_ext, rep(0, 10L), X_ext, Z_ext,
                                        mean_link = 1L, n_threads = 1L)
  expect_true(all(is.finite(I_ext)))

  # End-to-end information = "expected"
  dat <- data.frame(x1 = X[, 2], x2 = X[, 3], z1 = Z[, 2])
  dat$y <- rsimplex(n, mu, phi)
  f_exp <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, information = "expected",
                          n_threads = 1L)
  expect_identical(f_exp$convergence, 0L)
  expect_equal(f_exp$hessian[1:3, 4:5], matrix(0, 3L, 2L),
               ignore_attr = TRUE, tolerance = 1e-15)
  expect_equal(f_exp$vcov[1:3, 4:5], matrix(0, 3L, 2L),
               ignore_attr = TRUE, tolerance = 1e-14)
})


# ---------------------------------------------------------------------------
# 3. Optimizer regimes: hybrid Fisher-Newton (d <= 32) and scaled BFGS (d > 32)
# ---------------------------------------------------------------------------

test_that("hybrid Newton (d <= 32) and scaled-H0 BFGS (d > 32) both reach the exact MLE", {
  skip_if_not_installed("numDeriv")
  ns <- getNamespace("fastsimplexreg")

  # Regime A: d = 6 <= 32 (hybrid Fisher-scoring / Newton)
  set.seed(201)
  n1 <- 500L
  X1 <- cbind(1, matrix(rnorm(n1 * 3L), n1, 3L))
  Z1 <- cbind(1, rnorm(n1))
  b1 <- c(0.1, 0.4, -0.3, 0.25)
  g1 <- c(-0.4, 0.3)
  y1 <- rsimplex(n1, simplex_linkinv(as.numeric(X1 %*% b1), "logit"),
                 exp(as.numeric(Z1 %*% g1)))
  f1 <- fastsimplexreg.fit(y1, X1, Z1, grad_tol = 1e-9, rel_tol = 1e-12, n_threads = 1L)
  opt1 <- stats::optim(
    par = rep(0, 6L),
    fn = function(th) ns$simplex_eval_cpp(th, y1, X1, Z1, 1L, 1L)$value,
    gr = function(th) as.numeric(ns$simplex_eval_cpp(th, y1, X1, Z1, 1L, 1L)$gradient),
    method = "BFGS",
    control = list(reltol = 1e-14)
  )
  # optim() stops at a gradient of ~1e-7, so its parameters are only accurate to
  # ~1e-9 and vary across platforms. Newton steps (numeric Jacobian of the
  # analytic gradient) make the reference exact to ~1e-12.
  ref1 <- opt1$par
  gr1 <- function(th) as.numeric(ns$simplex_eval_cpp(th, y1, X1, Z1, 1L, 1L)$gradient)
  for (i in 1:4) ref1 <- ref1 - solve(numDeriv::jacobian(gr1, ref1), gr1(ref1))
  expect_identical(f1$convergence, 0L)
  expect_equal(f1$logLik, -opt1$value, tolerance = 1e-10)
  expect_equal(unname(f1$par), ref1, tolerance = 1e-9)

  # Regime B: p = 30, q = 10 -> d = 40 > 32 (scaled-H0 BFGS)
  set.seed(202)
  n2 <- 1200L
  p2 <- 30L
  q2 <- 10L
  X2 <- cbind(1, matrix(rnorm(n2 * (p2 - 1L)), n2, p2 - 1L))
  Z2 <- cbind(1, matrix(rnorm(n2 * (q2 - 1L)), n2, q2 - 1L))
  b2 <- c(0.1, rnorm(p2 - 1L, 0, 0.12))
  g2 <- c(-0.3, rnorm(q2 - 1L, 0, 0.12))
  y2 <- rsimplex(n2, simplex_linkinv(as.numeric(X2 %*% b2), "logit"),
                 exp(as.numeric(Z2 %*% g2)))

  f2 <- fastsimplexreg.fit(y2, X2, Z2, n_threads = 2L)
  opt2 <- stats::nlminb(
    start = rep(0, p2 + q2),
    objective = function(th) ns$simplex_eval_cpp(th, y2, X2, Z2, 1L, 1L)$value,
    gradient = function(th) as.numeric(ns$simplex_eval_cpp(th, y2, X2, Z2, 1L, 1L)$gradient),
    control = list(iter.max = 300L, eval.max = 500L)
  )
  expect_identical(f2$convergence, 0L)
  expect_equal(f2$logLik, -opt2$objective, tolerance = 1e-6)
  expect_equal(unname(f2$par), opt2$par, tolerance = 1e-4)
})


# ---------------------------------------------------------------------------
# 4. fastsimplexreg.fit() and fast .simplex_aliased()
# ---------------------------------------------------------------------------

test_that("fastsimplexreg.fit matches fastsimplexreg and handles Z = NULL, offsets and aliasing", {
  set.seed(301)
  n <- 350L
  dat <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z1 = rnorm(n),
    om = rnorm(n, 0, 0.2),
    op = rnorm(n, 0, 0.15)
  )
  dat$x_dup <- 2 * dat$x1 - dat$x2
  dat$y <- rsimplex(
    n,
    simplex_linkinv(0.2 + 0.6 * dat$x1 - 0.3 * dat$x2 + dat$om, "logit"),
    exp(-0.4 + 0.35 * dat$z1 + dat$op)
  )

  # Full model with offsets
  f_fml <- fastsimplexreg(y ~ x1 + x2 + offset(om) | z1 + offset(op),
                          data = dat, n_threads = 1L, x = TRUE)
  f_mat <- fastsimplexreg.fit(dat$y, f_fml$x$mean, f_fml$x$dispersion,
                              offset_mu = dat$om, offset_phi = dat$op,
                              n_threads = 1L)
  expect_equal(f_mat$par, f_fml$par, tolerance = 1e-10)
  expect_equal(f_mat$logLik, f_fml$logLik, tolerance = 1e-10)
  expect_equal(f_mat$hessian, f_fml$hessian, tolerance = 1e-9)
  expect_equal(f_mat$vcov, f_fml$vcov, tolerance = 1e-9)

  # Z = NULL defaults to intercept-only dispersion
  f_const <- fastsimplexreg(y ~ x1 + x2, data = dat, n_threads = 1L, x = TRUE)
  f_znull <- fastsimplexreg.fit(dat$y, f_const$x$mean, Z = NULL, n_threads = 1L)
  expect_equal(f_znull$par, f_const$par, tolerance = 1e-10)
  expect_equal(f_znull$logLik, f_const$logLik, tolerance = 1e-10)

  # Aliased design matrix
  X_al <- cbind("(Intercept)" = 1, x1 = dat$x1, x2 = dat$x2, x_dup = dat$x_dup)
  expect_warning(
    f_al <- fastsimplexreg.fit(dat$y, X_al, Z = NULL, n_threads = 1L),
    "rank deficient"
  )
  expect_true(is.na(f_al$par[["x_dup"]]))
  expect_equal(f_al$logLik, f_const$logLik, tolerance = 1e-8)
  expect_false(anyNA(rownames(f_al$vcov)))
})

test_that(".simplex_aliased Cholesky fast path agrees with QR on full-rank, rank-deficient and near-collinear designs", {
  ns <- getNamespace("fastsimplexreg")
  set.seed(302)
  n <- 300L

  # Full-rank matrix
  X_full <- cbind(1, matrix(rnorm(n * 4L), n, 4L))
  colnames(X_full) <- c("(Intercept)", paste0("x", 1:4))
  al_full <- ns$.simplex_aliased(X_full)
  expect_false(any(al_full))

  # Exact rank deficiency
  X_def <- cbind(X_full, dup = 0.5 * X_full[, 2] - 1.5 * X_full[, 3])
  al_def <- ns$.simplex_aliased(X_def)
  qr_def <- qr(X_def, tol = 1e-7)
  al_qr <- rep(FALSE, ncol(X_def))
  al_qr[qr_def$pivot[seq.int(qr_def$rank + 1L, ncol(X_def))]] <- TRUE
  expect_identical(unname(al_def), al_qr)

  # Near-collinear matrix (condition number ~ 1e9, fails Cholesky or QR tolerance)
  X_near <- cbind(1, x1 = X_full[, 2], x2 = X_full[, 2] + 1e-10 * rnorm(n))
  al_near <- ns$.simplex_aliased(X_near)
  qr_near <- qr(X_near, tol = 1e-7)
  al_near_qr <- rep(FALSE, ncol(X_near))
  if (qr_near$rank < ncol(X_near)) {
    al_near_qr[qr_near$pivot[seq.int(qr_near$rank + 1L, ncol(X_near))]] <- TRUE
  }
  expect_identical(unname(al_near), al_near_qr)
})


# ---------------------------------------------------------------------------
# 5. All 7 residual types & deviance on fixed and mixed models
# ---------------------------------------------------------------------------

test_that("all 7 residual types are accurate and mathematically consistent on fixed and mixed fits", {
  set.seed(401)
  n <- 600L
  dat <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1L, 0.5), z1 = rnorm(n))
  dat$y <- rsimplex(
    n,
    simplex_linkinv(0.15 + 0.65 * dat$x1 - 0.35 * dat$x2, "logit"),
    exp(-0.5 + 0.35 * dat$z1)
  )
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L, x = TRUE)
  mu <- fitted(fit)
  phi <- fitted(fit, "dispersion")
  y <- dat$y
  u <- mu * (1 - mu)

  all_types <- c("quantile", "response", "pearson", "deviance",
                 "stdPerr", "stdscor", "adjvar")
  for (ty in all_types) {
    r <- residuals(fit, type = ty)
    expect_length(r, n)
    expect_true(all(is.finite(r)), info = ty)
  }

  # stdPerr: exact variance via numerical integration matches to < 1e-10
  idx_check <- c(1L, 50L, 150L, 300L, 500L)
  r_stdPerr <- residuals(fit, type = "stdPerr")
  for (i in idx_check) {
    v_num <- stats::integrate(
      function(t) (t - mu[i])^2 * dsimplex(t, mu[i], phi[i]),
      lower = 0, upper = 1, rel.tol = 1e-12, abs.tol = 1e-13
    )$value
    expect_equal(unname(r_stdPerr[i]), unname((y[i] - mu[i]) / sqrt(v_num)), tolerance = 1e-10)
  }

  # stdscor: exact formula and ~N(0, 1) moments on simulated data
  r_stdscor <- residuals(fit, type = "stdscor")
  P <- (y - mu) * (mu^2 - 2 * mu * y + y)
  r_stdscor_ref <- unname((P / (phi * y * (1 - y)) * u^(-1.5)) / sqrt(1 / phi + 3 * u^2))
  expect_equal(unname(r_stdscor), r_stdscor_ref, tolerance = 1e-12)
  expect_lt(abs(mean(r_stdscor)), 0.15)
  expect_gt(stats::var(r_stdscor), 0.7)
  expect_lt(stats::var(r_stdscor), 1.3)

  # adjvar: working response s satisfies X^T W_mu (s - eta_mu) = 0 at MLE
  s <- residuals(fit, type = "adjvar")
  eta_mu <- fit$linear.predictors$mean
  w_mu <- (1 / (phi * u) + 3 * u) # logit: dmu = u, so w_mu = 1/(phi*u) + 3*u
  score_from_adjvar <- as.numeric(crossprod(fit$x$mean, w_mu * (s - eta_mu)))
  expect_lt(max(abs(score_from_adjvar)), 1e-5)

  # Mixed fit: all 7 residual types are finite and match definitions
  set.seed(402)
  J <- 24L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)),
                   x1 = rnorm(nm), z1 = rnorm(nm))
  bm <- rnorm(J, 0, 0.5)[dm$g]
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + bm, "logit"),
                   exp(-0.3 + 0.25 * dm$z1))
  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                              nAGQ = 7L, n_threads = 1L)
  for (ty in all_types) {
    rm <- residuals(mfit, type = ty)
    expect_length(rm, nm)
    expect_true(all(is.finite(rm)), info = paste("mixed", ty))
  }
})

test_that("deviance() C++ matches pure-R unscaled and scaled formulas on fixed and mixed fits", {
  set.seed(403)
  n <- 250L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
  mu <- fitted(fit); phi <- fitted(fit, "dispersion"); y <- dat$y
  d_unit <- (y - mu)^2 / (y * (1 - y) * mu^2 * (1 - mu)^2)
  expect_equal(deviance(fit, "unscaled"), sum(d_unit), tolerance = 1e-12)
  expect_equal(deviance(fit, "scaled"), sum(d_unit / phi), tolerance = 1e-12)
  expect_equal(deviance(fit, "scaled"), sum(residuals(fit, "deviance")^2), tolerance = 1e-12)

  # Thread invariance on deviance
  ns <- getNamespace("fastsimplexreg")
  expect_equal(
    ns$simplex_deviance_cpp(y, mu, phi, scaled = TRUE, n_threads = 4L),
    ns$simplex_deviance_cpp(y, mu, phi, scaled = TRUE, n_threads = 1L),
    tolerance = 1e-13
  )
})


# ---------------------------------------------------------------------------
# 6. hatvalues(), cooks.distance(), anova(), extractAIC(), drop1(), sandwich
# ---------------------------------------------------------------------------

test_that("hatvalues() and cooks.distance() satisfy theoretical invariants and respect na.exclude", {
  set.seed(501)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1 - 0.3 * dat$x2, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L)

  h <- hatvalues(fit)
  expect_length(h, n)
  expect_true(all(h > 0 & h < 1))
  expect_equal(sum(h), 3, tolerance = 1e-10)

  cd <- cooks.distance(fit)
  expect_length(cd, n)
  expect_true(all(is.finite(cd) & cd >= 0))

  # na.exclude padding
  dat_na <- dat
  dat_na$x1[c(4L, 19L)] <- NA_real_
  fit_ex <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat_na,
                           na.action = stats::na.exclude, n_threads = 1L)
  h_ex <- hatvalues(fit_ex)
  cd_ex <- cooks.distance(fit_ex)
  expect_length(h_ex, n)
  expect_length(cd_ex, n)
  expect_identical(unname(which(is.na(h_ex))), c(4L, 19L))
  expect_identical(unname(which(is.na(cd_ex))), c(4L, 19L))
  expect_equal(sum(h_ex, na.rm = TRUE), 3, tolerance = 1e-10)
})

test_that("anova() works on nested fixed and mixed models and validates mismatched nobs", {
  set.seed(502)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.7 * dat$x1 + 0.4 * dat$x2, "logit"),
                    exp(-0.4 + 0.4 * dat$z1))

  f0 <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
  f1 <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L)
  an <- anova(f0, f1)
  expect_s3_class(an, "anova")
  expect_equal(nrow(an), 2L)
  lrt <- 2 * (f1$logLik - f0$logLik)
  df_diff <- attr(logLik(f1), "df") - attr(logLik(f0), "df")
  expect_equal(an$Deviance[2L], lrt, tolerance = 1e-10)
  expect_equal(diff(an$Df), df_diff)
  expect_equal(an[["Pr(>Chi)"]][2L], stats::pchisq(lrt, df = df_diff, lower.tail = FALSE),
               tolerance = 1e-12)

  an_none <- anova(f0, f1, test = "none")
  expect_false("Pr(>Chi)" %in% names(an_none))

  # Mismatched nobs errors
  f_sub <- fastsimplexreg(y ~ x1, data = dat[-1L, ], n_threads = 1L)
  expect_error(anova(f0, f_sub), "same dataset|observations|nobs")

  # Mixed models anova
  set.seed(503)
  J <- 24L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)),
                   x1 = rnorm(nm), x2 = rnorm(nm), z1 = rnorm(nm))
  bm <- rnorm(J, 0, 0.5)[dm$g]
  dm$y <- rsimplex(nm, simplex_linkinv(0.1 + 0.6 * dm$x1 + 0.35 * dm$x2 + bm, "logit"),
                   exp(-0.3 + 0.3 * dm$z1))
  m0 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm, nAGQ = 7L, n_threads = 1L)
  m1 <- fastsimplexregmixed(y ~ x1 + x2 | z1, random = ~ 1 | g, data = dm, nAGQ = 7L, n_threads = 1L)
  am <- anova(m0, m1)
  expect_s3_class(am, "anova")
  expect_equal(am$Deviance[2L], 2 * (m1$logLik - m0$logLik), tolerance = 1e-10)
})

test_that("extractAIC() and stats::drop1() work on fixed and mixed fits", {
  set.seed(504)
  n <- 250L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1 - 0.3 * dat$x2, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L)
  ea <- stats::extractAIC(fit)
  expect_equal(ea, c(attr(logLik(fit), "df"), AIC(fit)))

  d1 <- stats::drop1(fit)
  expect_s3_class(d1, "anova")
  expect_true(all(c("x1", "x2") %in% rownames(d1)))

  # Mixed extractAIC
  set.seed(505)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(nm))
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"), 1)
  mfit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm, nAGQ = 7L, n_threads = 1L)
  expect_equal(stats::extractAIC(mfit), c(attr(logLik(mfit), "df"), AIC(mfit)))
})

test_that("sandwich::estfun() and sandwich::bread() match analytic score and scaled vcov", {
  skip_if_not_installed("sandwich")
  ns <- getNamespace("fastsimplexreg")
  set.seed(506)
  n <- 350L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1 - 0.3 * dat$x2, "logit"),
                    exp(-0.3 + 0.4 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L, x = TRUE)

  ef <- sandwich::estfun(fit)
  expect_identical(dim(ef), c(n, length(fit$par)))
  expect_identical(colnames(ef), names(fit$par))
  # Column sums equal the log-likelihood score, which vanishes at the MLE
  expect_lt(max(abs(colSums(ef))), 1e-4)

  # Matches negative gradient of NLL from simplex_eval_cpp at the MLE and off-MLE
  ev <- ns$simplex_eval_cpp(fit$par, dat$y, fit$x$mean, fit$x$dispersion, 1L, 1L)
  expect_lt(max(abs(unname(colSums(ef)) + as.numeric(ev$gradient))), 1e-12)

  th_off <- fit$par + 0.1
  S_off <- ns$simplex_score_obs_cpp(th_off, dat$y, fit$x$mean, fit$x$dispersion, 1L, 1L)
  ev_off <- ns$simplex_eval_cpp(th_off, dat$y, fit$x$mean, fit$x$dispersion, 1L, 1L)
  expect_equal(colSums(S_off), -as.numeric(ev_off$gradient), tolerance = 1e-12)

  br <- sandwich::bread(fit)
  expect_equal(br, vcov(fit) * nobs(fit), tolerance = 1e-12)

  # Robust sandwich variance matrix is positive definite
  v_hc <- sandwich::sandwich(fit)
  expect_true(all(eigen(v_hc, symmetric = TRUE, only.values = TRUE)$values > 0))
})


# ---------------------------------------------------------------------------
# 7. vcov() slicing, car integration, mixed formula/model.frame/update, ngrps
# ---------------------------------------------------------------------------

test_that("vcov() slicing works on fixed and mixed fits and integrates with car", {
  set.seed(601)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1 - 0.4 * dat$x2, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L)

  expect_identical(dim(vcov(fit, "all")), c(5L, 5L))
  expect_identical(dim(vcov(fit, "mean")), c(3L, 3L))
  expect_identical(dim(vcov(fit, "dispersion")), c(2L, 2L))
  expect_identical(rownames(vcov(fit, "mean")), c("(Intercept)", "x1", "x2"))
  expect_identical(rownames(vcov(fit, "dispersion")), c("(Intercept)", "z1"))

  # Mixed fit: default is "fixed" matching coef()
  set.seed(602)
  J <- 24L; nj <- 8L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)),
                   x1 = rnorm(nm), z1 = rnorm(nm))
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.6 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"),
                   exp(-0.4 + 0.3 * dm$z1))
  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                              nAGQ = 7L, n_threads = 1L)

  expect_identical(dim(vcov(mfit)), c(4L, 4L))
  expect_identical(rownames(vcov(mfit)), names(coef(mfit)))
  expect_identical(dim(vcov(mfit, "all")), c(5L, 5L))
  expect_identical(dim(vcov(mfit, "mean")), c(2L, 2L))
  expect_identical(dim(vcov(mfit, "dispersion")), c(2L, 2L))
  expect_identical(rownames(vcov(mfit, "dispersion")), c("(Intercept)", "z1"))

  if (requireNamespace("car", quietly = TRUE)) {
    an_car <- suppressWarnings(car::Anova(mfit))
    expect_s3_class(an_car, "anova")
    lh_car <- car::linearHypothesis(mfit, "x1 = 0")
    expect_s3_class(lh_car, "anova")
    expect_true(is.finite(lh_car$`Pr(>Chisq)`[2L]))
  }
})

test_that("formula(), model.frame() and update() work on simplex_fast_mixed", {
  set.seed(603)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)),
                   x1 = rnorm(nm), x2 = rnorm(nm), z1 = rnorm(nm))
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"),
                   exp(-0.3 + 0.25 * dm$z1))

  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                              nAGQ = 5L, n_threads = 1L, inference = FALSE)
  expect_true(inherits(formula(mfit), "formula"))
  expect_s3_class(model.frame(mfit), "data.frame")
  expect_identical(nrow(model.frame(mfit)), nm)

  mfit_nomod <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                                    nAGQ = 5L, n_threads = 1L,
                                    inference = FALSE, model = FALSE)
  expect_error(model.frame(mfit_nomod), "model = TRUE")

  mfit_upd <- update(mfit, . ~ . + x2 | .)
  expect_s3_class(mfit_upd, "simplex_fast_mixed")
  expect_true("x2" %in% names(coef(mfit_upd, "mean")))
})

test_that("ngrps() works on both simplex_fast_mixed and lme4::lmer fits", {
  skip_if_not_installed("lme4")
  set.seed(604)
  J <- 18L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(nm))
  b <- rnorm(J, 0, 0.5)[dm$g]
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + b, "logit"), 1)

  mfit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm,
                              nAGQ = 5L, n_threads = 1L, inference = FALSE)
  lfit <- lme4::lmer(y ~ x1 + (1 | g), data = dm)

  expect_identical(ngrps(mfit), J)
  expect_identical(as.integer(lme4::ngrps(lfit)), J)
  expect_identical(as.integer(ngrps(lfit)), J)
})


# ---------------------------------------------------------------------------
# 8. Mixed q = 1, 2, 3: thread determinism, random offset rejection, warm-start Hessian
# ---------------------------------------------------------------------------

test_that("mixed q = 1, 2, 3 fits are deterministic across 1 vs 4 threads and warm-start Hessian matches cold", {
  ns <- getNamespace("fastsimplexreg")
  set.seed(701)
  J <- 30L; nj <- 8L; nm <- J * nj
  g <- factor(rep(seq_len(J), each = nj))
  x1 <- rnorm(nm); x2 <- rnorm(nm)

  # q = 1
  b1 <- rnorm(J, 0, 0.5)[g]
  d1 <- data.frame(g = g, x1 = x1, y = rsimplex(nm, simplex_linkinv(0.2 + 0.5 * x1 + b1, "logit"), 1))
  m1_1t <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = d1, nAGQ = 7L, n_threads = 1L)
  m1_4t <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = d1, nAGQ = 7L, n_threads = 4L)
  expect_equal(m1_4t$logLik, m1_1t$logLik, tolerance = 1e-8)
  expect_equal(m1_4t$par, m1_1t$par, tolerance = 1e-6)
  # Repeatability at fixed thread count
  m1_4t_b <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = d1, nAGQ = 7L, n_threads = 4L)
  expect_identical(m1_4t$par, m1_4t_b$par)

  # q = 2
  set.seed(702)
  B2 <- cbind(rnorm(J, 0, 0.5), rnorm(J, 0, 0.35))
  d2 <- data.frame(g = g, x1 = x1,
                   y = rsimplex(nm, simplex_linkinv(0.2 + 0.5 * x1 + B2[g, 1] + B2[g, 2] * x1, "logit"), 1))
  m2_1t <- fastsimplexregmixed(y ~ x1, random = ~ 1 + x1 | g, data = d2, nAGQ = 5L, n_threads = 1L, x = TRUE)
  m2_4t <- fastsimplexregmixed(y ~ x1, random = ~ 1 + x1 | g, data = d2, nAGQ = 5L, n_threads = 4L)
  expect_identical(m2_1t$q, 2L)
  expect_equal(m2_4t$logLik, m2_1t$logLik, tolerance = 1e-7)
  expect_equal(m2_4t$par, m2_1t$par, tolerance = 1e-5)

  # Warm-started Hessian matches cold-started Hessian
  gi <- as.integer(d2$g); ord <- order(gi)
  starts <- as.integer(c(0, cumsum(tabulate(gi, nlevels(d2$g)))))
  H_cold <- ns$simplex_mixed_hessian_fd_cpp(
    as.numeric(m2_1t$par), d2$y[ord],
    m2_1t$x$mean[ord, , drop = FALSE],
    m2_1t$x$random[ord, , drop = FALSE],
    m2_1t$x$dispersion[ord, , drop = FALSE],
    starts, 2L, 1L, 5L, 1e-5, 1L, 50L, 1e-8, NULL, NULL, NULL
  )
  H_warm <- ns$simplex_mixed_hessian_fd_cpp(
    as.numeric(m2_1t$par), d2$y[ord],
    m2_1t$x$mean[ord, , drop = FALSE],
    m2_1t$x$random[ord, , drop = FALSE],
    m2_1t$x$dispersion[ord, , drop = FALSE],
    starts, 2L, 1L, 5L, 1e-5, 1L, 50L, 1e-8, NULL, NULL, m2_1t$ranef
  )
  expect_lt(max(abs(H_warm - H_cold)) / max(abs(H_cold)), 1e-6)

  # q = 3
  set.seed(703)
  B3 <- cbind(rnorm(J, 0, 0.45), rnorm(J, 0, 0.3), rnorm(J, 0, 0.3))
  d3 <- data.frame(
    g = g, x1 = x1, x2 = x2,
    y = rsimplex(nm, simplex_linkinv(0.1 + 0.4 * x1 - 0.3 * x2 +
                                       B3[g, 1] + B3[g, 2] * x1 + B3[g, 3] * x2, "logit"), 1)
  )
  m3_1t <- fastsimplexregmixed(y ~ x1 + x2, random = ~ 1 + x1 + x2 | g,
                               data = d3, nAGQ = 5L, n_threads = 1L, inference = FALSE)
  m3_4t <- fastsimplexregmixed(y ~ x1 + x2, random = ~ 1 + x1 + x2 | g,
                               data = d3, nAGQ = 5L, n_threads = 4L, inference = FALSE)
  expect_identical(m3_1t$q, 3L)
  expect_equal(dim(m3_1t$Sigma), c(3L, 3L))
  expect_equal(m3_4t$logLik, m3_1t$logLik, tolerance = 1e-7)

  # offset() in random formula is rejected cleanly
  d1$off <- rep(0.1, nm)
  expect_error(
    fastsimplexregmixed(y ~ x1, random = ~ 1 + offset(off) | g, data = d1, n_threads = 1L),
    "offset\\(\\) terms are not supported in 'random'"
  )
})
