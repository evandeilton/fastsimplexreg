# Tests for mean links (cauchit, loglog), dispersion links (sqrt, identity),
# observation weights, and Cox-Reid restricted maximum likelihood (REML).

# ---------------------------------------------------------------------------
# 1. Mean links: cauchit and loglog (alias for neglog)
# ---------------------------------------------------------------------------

test_that("simplex_linkinv() and simplex_linkfun() support cauchit and loglog", {
  eta <- seq(-4, 4, length.out = 25)

  # Cauchit matches Cauchy CDF and quantile formulas
  mu_c <- simplex_linkinv(eta, link = "cauchit", n_threads = 1L)
  expect_equal(mu_c, 0.5 + atan(eta) / pi, tolerance = 1e-14)
  expect_equal(simplex_linkfun(mu_c, link = "cauchit", n_threads = 1L),
               eta, tolerance = 1e-12)

  # loglog is an exact alias for neglog
  mu_ll <- simplex_linkinv(eta, link = "loglog", n_threads = 1L)
  mu_nl <- simplex_linkinv(eta, link = "neglog", n_threads = 1L)
  expect_identical(mu_ll, mu_nl)
  expect_identical(
    simplex_linkfun(mu_ll, link = "loglog", n_threads = 1L),
    simplex_linkfun(mu_nl, link = "neglog", n_threads = 1L)
  )
  expect_equal(simplex_linkfun(mu_ll, link = "loglog", n_threads = 1L),
               eta, tolerance = 1e-12)

  # 1-thread vs 2-thread consistency
  expect_equal(
    simplex_linkinv(eta, link = "cauchit", n_threads = 2L),
    mu_c,
    tolerance = 1e-14
  )
  expect_equal(
    simplex_linkfun(mu_c, link = "cauchit", n_threads = 2L),
    simplex_linkfun(mu_c, link = "cauchit", n_threads = 1L),
    tolerance = 1e-14
  )
})

test_that("cauchit and loglog gradients/Hessians match numDeriv and MLE matches optim", {
  skip_if_not_installed("numDeriv")
  set.seed(401)
  n <- 180
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  X <- model.matrix(~ x1, data = dat)
  Z <- model.matrix(~ z1, data = dat)

  for (lk in c("cauchit", "loglog")) {
    lk_id <- unname(fastsimplexreg:::.simplex_links[[lk]])
    b_true <- c(0.15, 0.55)
    g_true <- c(-0.4, 0.25)
    mu <- simplex_linkinv(as.numeric(X %*% b_true), link = lk)
    phi <- exp(as.numeric(Z %*% g_true))
    y <- rsimplex(n, mu, phi)
    dat$y <- y

    th <- c(0.05, 0.4, -0.2, 0.15)
    ev <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, mean_link = lk_id, n_threads = 1L)
    H <- fastsimplexreg:::simplex_hessian_cpp(th, y, X, Z, mean_link = lk_id, n_threads = 1L)

    nll_r <- function(par) {
      m <- simplex_linkinv(as.numeric(X %*% par[1:2]), link = lk)
      p <- exp(as.numeric(Z %*% par[3:4]))
      -sum(dsimplex(y, m, p, log = TRUE))
    }

    expect_equal(as.numeric(ev$value), nll_r(th), tolerance = 1e-10)
    expect_equal(as.numeric(ev$gradient), numDeriv::grad(nll_r, th), tolerance = 1e-6)
    expect_equal(unname(H), numDeriv::hessian(nll_r, th), tolerance = 1e-5)

    # fastsimplexreg() and fastsimplexreg.fit() vs stats::optim()
    fit <- fastsimplexreg(y ~ x1 | z1, data = dat, link = lk, n_threads = 1L)
    fit_mat <- fastsimplexreg.fit(y, X, Z, link = lk, n_threads = 1L)
    fit_2t <- fastsimplexreg(y ~ x1 | z1, data = dat, link = lk, n_threads = 2L)
    opt <- stats::optim(
      par = c(0, 0, 0, 0), fn = nll_r,
      gr = function(par) numDeriv::grad(nll_r, par),
      method = "BFGS",
      control = list(reltol = 1e-13, maxit = 500)
    )

    expect_equal(fit$convergence, 0L)
    expect_equal(unname(coef(fit)), opt$par, tolerance = 1e-5)
    expect_equal(as.numeric(logLik(fit)), -opt$value, tolerance = 1e-7)
    expect_equal(unname(fit_mat$par), unname(coef(fit)), tolerance = 1e-10)
    expect_equal(unname(coef(fit_2t)), unname(coef(fit)), tolerance = 1e-10)
  }

  # loglog produces identical fit to neglog
  dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.5 * dat$x1, "neglog"), 1.2)
  fit_ll <- fastsimplexreg(y ~ x1 | z1, data = dat, link = "loglog", n_threads = 1L)
  fit_nl <- fastsimplexreg(y ~ x1 | z1, data = dat, link = "neglog", n_threads = 1L)
  expect_equal(unname(coef(fit_ll)), unname(coef(fit_nl)), tolerance = 1e-12)
  expect_equal(as.numeric(logLik(fit_ll)), as.numeric(logLik(fit_nl)), tolerance = 1e-12)
})

test_that("fastsimplexregmixed() supports cauchit and loglog links (1t and 2t)", {
  set.seed(402)
  J <- 25; nj <- 6; n <- J * nj
  dat <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(n)
  )
  b <- rnorm(J, 0, 0.45)[dat$g]

  for (lk in c("cauchit", "loglog")) {
    dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.5 * dat$x1 + b, link = lk), 1.4)
    m1 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                              link = lk, nAGQ = 7L, n_threads = 1L)
    m2 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                              link = lk, nAGQ = 7L, n_threads = 2L)
    expect_equal(m1$convergence, 0L)
    expect_equal(m2$convergence, 0L)
    expect_equal(unname(coef(m1)), unname(coef(m2)), tolerance = 1e-8)
    expect_equal(as.numeric(logLik(m1)), as.numeric(logLik(m2)), tolerance = 1e-8)
    expect_true(all(is.finite(m1$standard_errors)))
  }

  m_nl <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                              link = "neglog", nAGQ = 7L, n_threads = 1L)
  m_ll <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                              link = "loglog", nAGQ = 7L, n_threads = 1L)
  expect_equal(unname(coef(m_ll)), unname(coef(m_nl)), tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# 2. Dispersion links: sqrt and identity
# ---------------------------------------------------------------------------

test_that("sqrt and identity dispersion links match numDeriv and optim", {
  skip_if_not_installed("numDeriv")
  set.seed(403)
  n <- 200
  dat <- data.frame(x1 = rnorm(n), z1 = runif(n, 0, 1))
  X <- model.matrix(~ x1, data = dat)
  Z <- model.matrix(~ z1, data = dat)

  specs <- list(
    sqrt = list(id = 2L, gamma = c(1.1, 0.5), inv = function(e) e^2),
    identity = list(id = 3L, gamma = c(1.2, 0.8), inv = function(e) e)
  )

  for (dlk in names(specs)) {
    sp <- specs[[dlk]]
    beta_true <- c(0.15, 0.6)
    mu <- simplex_linkinv(as.numeric(X %*% beta_true), "logit")
    phi <- sp$inv(as.numeric(Z %*% sp$gamma))
    y <- rsimplex(n, mu, phi)
    dat$y <- y

    th <- c(0.1, 0.5, sp$gamma * 0.9)
    ev <- fastsimplexreg:::simplex_eval_cpp(
      th, y, X, Z, mean_link = 1L, disp_link = sp$id, n_threads = 1L
    )
    H <- fastsimplexreg:::simplex_hessian_cpp(
      th, y, X, Z, mean_link = 1L, disp_link = sp$id, n_threads = 1L
    )

    nll_r <- function(par) {
      m <- simplex_linkinv(as.numeric(X %*% par[1:2]), "logit")
      p <- sp$inv(as.numeric(Z %*% par[3:4]))
      if (any(p <= 0)) return(1e12)
      -sum(dsimplex(y, m, p, log = TRUE))
    }

    expect_equal(as.numeric(ev$value), nll_r(th), tolerance = 1e-10)
    expect_equal(as.numeric(ev$gradient), numDeriv::grad(nll_r, th), tolerance = 1e-6)
    expect_equal(unname(H), numDeriv::hessian(nll_r, th), tolerance = 1e-5)

    fit <- fastsimplexreg(y ~ x1 | z1, data = dat, link.phi = dlk, n_threads = 1L)
    fit_mat <- fastsimplexreg.fit(y, X, Z, link.phi = dlk, n_threads = 1L)
    opt <- stats::optim(
      par = th, fn = nll_r, method = "BFGS",
      control = list(reltol = 1e-13, maxit = 500)
    )

    expect_equal(fit$convergence, 0L)
    expect_equal(fit$link$dispersion, dlk)
    expect_equal(unname(coef(fit)), opt$par, tolerance = 1e-5)
    expect_equal(as.numeric(logLik(fit)), -opt$value, tolerance = 1e-7)
    expect_equal(unname(fit_mat$par), unname(coef(fit)), tolerance = 1e-10)

    # S3 methods under non-log dispersion links
    nd <- data.frame(x1 = c(-0.5, 0.5), z1 = c(0.2, 0.8), row.names = c("a", "b"))
    pr_disp <- predict(fit, newdata = nd, type = "dispersion")
    pr_both <- predict(fit, newdata = nd, type = "both")
    expect_equal(
      unname(pr_disp),
      sp$inv(as.numeric(cbind(1, nd$z1) %*% coef(fit, model = "dispersion"))),
      tolerance = 1e-12
    )
    expect_equal(pr_both$phi, unname(pr_disp), tolerance = 1e-12)
    expect_equal(names(pr_disp), c("a", "b"))

    for (rt in c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor", "adjvar")) {
      r <- residuals(fit, type = rt)
      expect_length(r, n)
      expect_true(all(is.finite(r)))
    }

    hv <- hatvalues(fit)
    expect_length(hv, n)
    expect_equal(sum(hv), ncol(X), tolerance = 1e-6)

    if (requireNamespace("sandwich", quietly = TRUE)) {
      ef <- sandwich::estfun(fit)
      expect_equal(dim(ef), c(n, 4L))
      expect_equal(unname(colSums(ef)), rep(0, 4L), tolerance = 1e-4)
    }

    s <- summary(fit)
    out_p <- capture.output(print(fit))
    out_s <- capture.output(print(s))
    expect_true(any(grepl(dlk, out_p, fixed = TRUE)))
    expect_true(any(grepl(dlk, out_s, fixed = TRUE)))

    if (requireNamespace("generics", quietly = TRUE)) {
      td <- generics::tidy(fit, conf.int = TRUE)
      gl <- generics::glance(fit)
      ag <- generics::augment(fit)
      expect_equal(nrow(td), 4L)
      expect_equal(nrow(gl), 1L)
      expect_equal(nrow(ag), n)
      expect_equal(ag$.fitted.dispersion, unname(fitted(fit, model = "dispersion")),
                   tolerance = 1e-12)
    }
  }
})

# ---------------------------------------------------------------------------
# 3. Observation weights (fixed and mixed)
# ---------------------------------------------------------------------------

test_that("weighted fastsimplexreg() and fastsimplexreg.fit() match integer-replicated rows", {
  set.seed(404)
  n <- 80
  dat <- data.frame(
    x1 = rnorm(n),
    z1 = rnorm(n),
    w = sample(1:4, n, replace = TRUE)
  )
  dat$y <- rsimplex(
    n,
    simplex_linkinv(0.2 + 0.55 * dat$x1, "logit"),
    exp(-0.3 + 0.25 * dat$z1)
  )
  dat_rep <- dat[rep(seq_len(n), dat$w), , drop = FALSE]

  fit_w <- fastsimplexreg(y ~ x1 | z1, data = dat, weights = w, n_threads = 1L)
  fit_rep <- fastsimplexreg(y ~ x1 | z1, data = dat_rep, n_threads = 1L)

  expect_equal(fit_w$convergence, 0L)
  expect_equal(unname(coef(fit_w)), unname(coef(fit_rep)), tolerance = 1e-8)
  expect_equal(unname(vcov(fit_w)), unname(vcov(fit_rep)), tolerance = 1e-7)
  expect_equal(as.numeric(logLik(fit_w)), as.numeric(logLik(fit_rep)), tolerance = 1e-8)
  expect_equal(deviance(fit_w), deviance(fit_rep), tolerance = 1e-8)
  expect_equal(deviance(fit_w, type = "scaled"),
               deviance(fit_rep, type = "scaled"), tolerance = 1e-8)
  expect_equal(fit_w$pseudo.r.squared, fit_rep$pseudo.r.squared, tolerance = 1e-10)

  # Weighted leverages sum to p and match sum of replicated leverages per row
  hv_w <- hatvalues(fit_w)
  hv_rep <- hatvalues(fit_rep)
  expect_equal(sum(hv_w), 2, tolerance = 1e-6)
  hv_rep_sum <- as.numeric(tapply(hv_rep, rep(seq_len(n), dat$w), sum))
  expect_equal(unname(hv_w), hv_rep_sum, tolerance = 1e-6)

  # estfun: row score of weighted fit equals w_i * unweighted row score
  if (requireNamespace("sandwich", quietly = TRUE)) {
    ef_w <- sandwich::estfun(fit_w)
    ef_rep <- sandwich::estfun(fit_rep)
    expect_equal(unname(colSums(ef_w)), rep(0, 4L), tolerance = 1e-4)
    expect_equal(unname(colSums(ef_w)), unname(colSums(ef_rep)), tolerance = 1e-5)
    ef_rep_agg <- rowsum(ef_rep, rep(seq_len(n), dat$w), reorder = FALSE)
    expect_equal(unname(ef_w), unname(as.matrix(ef_rep_agg)), tolerance = 1e-6)
  }

  # fastsimplexreg.fit() with weights matches fastsimplexreg()
  X <- model.matrix(~ x1, data = dat)
  Z <- model.matrix(~ z1, data = dat)
  fit_mat <- fastsimplexreg.fit(dat$y, X, Z, weights = dat$w, n_threads = 1L)
  expect_equal(unname(fit_mat$par), unname(coef(fit_w)), tolerance = 1e-10)
  expect_equal(as.numeric(fit_mat$logLik), as.numeric(logLik(fit_w)), tolerance = 1e-10)

  # Zero weights drop observations identically to subsetting
  dat$w0 <- ifelse(seq_len(n) <= 10L, 0, dat$w)
  fit_w0 <- fastsimplexreg(y ~ x1 | z1, data = dat, weights = w0, n_threads = 1L)
  fit_sub <- fastsimplexreg(y ~ x1 | z1, data = dat[-(1:10), ],
                            weights = w, n_threads = 1L)
  expect_equal(unname(coef(fit_w0)), unname(coef(fit_sub)), tolerance = 1e-8)
  expect_equal(as.numeric(logLik(fit_w0)), as.numeric(logLik(fit_sub)), tolerance = 1e-8)

  # weights() S3 method: unweighted returns NULL, na.exclude pads with NA
  expect_null(weights(fit_rep))
  expect_equal(unname(weights(fit_w)), as.numeric(dat$w))

  dat_na <- dat
  dat_na$x1[c(3L, 15L)] <- NA
  fit_na <- fastsimplexreg(y ~ x1 | z1, data = dat_na, weights = w,
                           subset = z1 > -1.5, na.action = na.exclude,
                           n_threads = 1L)
  w_pad <- weights(fit_na)
  expect_equal(length(w_pad), sum(dat_na$z1 > -1.5))
  expect_true(all(is.na(w_pad[is.na(fitted(fit_na))])))

  # Invalid weights error checks
  dat_bad <- dat
  dat_bad$w_neg <- c(-1, rep(1, n - 1L))
  dat_bad$w_zero <- rep(0, n)
  dat_bad$w_inf <- c(Inf, rep(1, n - 1L))
  expect_error(fastsimplexreg(y ~ x1, data = dat_bad, weights = w_neg), "non-negative")
  expect_error(fastsimplexreg(y ~ x1, data = dat_bad, weights = w_zero), "positive")
  expect_error(fastsimplexreg(y ~ x1, data = dat_bad, weights = w_inf), "finite")
})

test_that("weighted fastsimplexregmixed() matches integer-replicated rows and exposes weights()", {
  set.seed(405)
  J <- 18; nj <- 4; n <- J * nj
  dat <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(n),
    w = sample(1:3, n, replace = TRUE)
  )
  b <- rnorm(J, 0, 0.45)[dat$g]
  dat$y <- rsimplex(n, simplex_linkinv(0.15 + 0.5 * dat$x1 + b, "logit"), 1.3)
  dat_rep <- dat[rep(seq_len(n), dat$w), , drop = FALSE]

  m_w <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                             weights = w, nAGQ = 7L, n_threads = 1L)
  m_rep <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat_rep,
                               nAGQ = 7L, n_threads = 1L)

  expect_equal(m_w$convergence, 0L)
  expect_equal(unname(coef(m_w)), unname(coef(m_rep)), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(m_w)), as.numeric(logLik(m_rep)), tolerance = 1e-6)
  expect_equal(unname(weights(m_w)), as.numeric(dat$w))
  expect_null(weights(m_rep))

  # na.exclude padding on weights()
  dat_na <- dat
  dat_na$x1[c(2L, 19L)] <- NA
  m_na <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat_na,
                              weights = w, na.action = na.exclude,
                              nAGQ = 5L, n_threads = 1L)
  w_mpad <- weights(m_na)
  expect_length(w_mpad, n)
  expect_true(all(is.na(w_mpad[c(2L, 19L)])))
})

# ---------------------------------------------------------------------------
# 4. Cox-Reid REML
# ---------------------------------------------------------------------------

# Negative Cox-Reid adjusted profile log-likelihood in gamma: beta is re-solved
# by Newton at each gamma, and J_bb is the observed information of beta, from
# numDeriv (jac = "numderiv") or from the analytic observed Hessian.
cox_reid_profile <- function(y, X, Z, beta0, disp_id, w = NULL, link_id = 1L,
                             jac = c("analytic", "numderiv")) {
  jac <- match.arg(jac)
  p <- ncol(X)
  nll <- function(b, gam) {
    as.numeric(fastsimplexreg:::simplex_eval_cpp(
      c(b, gam), y, X, Z, mean_link = link_id, disp_link = disp_id,
      weights_ = w)$value)
  }
  hess_b <- function(b, gam) {
    fastsimplexreg:::simplex_hessian_cpp(
      c(b, gam), y, X, Z, mean_link = link_id, disp_link = disp_id,
      weights_ = w)[1:p, 1:p, drop = FALSE]
  }
  function(gam) {
    b <- beta0
    for (it in 1:100) {
      g <- fastsimplexreg:::simplex_eval_cpp(
        c(b, gam), y, X, Z, mean_link = link_id, disp_link = disp_id,
        weights_ = w)$gradient[1:p]
      st <- solve(hess_b(b, gam), g)
      b <- b - st
      if (max(abs(st)) < 1e-13) break
    }
    Jbb <- if (jac == "numderiv") {
      numDeriv::hessian(function(bb) nll(bb, gam), b)
    } else {
      hess_b(b, gam)
    }
    nll(b, gam) + 0.5 * as.numeric(determinant(Jbb, logarithm = TRUE)$modulus)
  }
}

test_that("Cox-Reid REML equals D/(n-p) under constant dispersion and has a zero profile gradient", {
  skip_if_not_installed("numDeriv")
  set.seed(406)

  # Small dispersion constant-dispersion check: phi_REML ~ D / (n - p)
  n <- 35
  X_c <- cbind(1, matrix(rnorm(n * 4L), n, 4L))
  colnames(X_c) <- c("(Intercept)", paste0("x", 1:4))
  dat_c <- as.data.frame(X_c[, -1L])
  mu_c <- simplex_linkinv(as.numeric(X_c %*% c(0.1, 0.3, -0.25, 0.2, -0.15)), "logit")
  dat_c$y <- rsimplex(n, mu_c, phi = 0.04)

  fit_ml <- fastsimplexreg(y ~ x1 + x2 + x3 + x4, data = dat_c, type = "ML", n_threads = 1L)
  fit_reml <- fastsimplexreg(y ~ x1 + x2 + x3 + x4, data = dat_c, type = "REML", n_threads = 1L)
  fit_reml_mat <- fastsimplexreg.fit(dat_c$y, X_c, type = "REML", n_threads = 1L)

  expect_equal(fit_reml$convergence, 0L)
  expect_equal(fit_reml$estimation_type, "REML")
  expect_equal(unname(fit_reml_mat$par), unname(coef(fit_reml)), tolerance = 1e-10)

  # With constant dispersion, REML gives D(mu_hat) / (n - p) and the ML means.
  phi_ml <- unname(fitted(fit_ml, model = "dispersion")[1L])
  phi_reml <- unname(fitted(fit_reml, model = "dispersion")[1L])
  expect_gt(phi_reml, phi_ml)
  expect_equal(phi_reml, deviance(fit_ml) / (n - ncol(X_c)), tolerance = 1e-8)
  expect_equal(coef(fit_reml, "mean"), coef(fit_ml, "mean"), tolerance = 1e-8)

  # Print and summary clearly indicate REML
  expect_true(any(grepl("REML", capture.output(print(fit_reml)), fixed = TRUE)))
  expect_true(any(grepl("REML", capture.output(print(summary(fit_reml))), fixed = TRUE)))

  # Variable dispersion across all 3 link.phi: REML objective and gradient vs numDeriv
  n2 <- 90
  dat2 <- data.frame(
    x1 = rnorm(n2),
    x2 = rnorm(n2),
    z1 = runif(n2, 0.1, 1.2),
    w = sample(1:3, n2, replace = TRUE)
  )
  X2 <- model.matrix(~ x1 + x2, data = dat2)
  Z2 <- model.matrix(~ z1, data = dat2)
  mu2 <- simplex_linkinv(0.1 + 0.5 * dat2$x1 - 0.35 * dat2$x2, "logit")
  dat2$y <- rsimplex(n2, mu2, 0.8 + 0.6 * dat2$z1)

  for (dlk in c("log", "sqrt", "identity")) {
    dlk_id <- unname(fastsimplexreg:::.simplex_disp_links[[dlk]])
    fr <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat2,
                         link.phi = dlk, type = "REML", n_threads = 1L)
    expect_equal(fr$convergence, 0L)
    expect_true(is.finite(fr$reml_logLik))

    beta_hat <- unname(coef(fr, model = "mean"))
    gamma_hat <- unname(coef(fr, model = "dispersion"))
    reml_nll_gamma <- cox_reid_profile(dat2$y, X2, Z2, beta_hat, dlk_id)
    reml_nll_nd <- cox_reid_profile(dat2$y, X2, Z2, beta_hat, dlk_id,
                                    jac = "numderiv")

    expect_equal(-reml_nll_nd(gamma_hat), fr$reml_logLik, tolerance = 1e-6)
    g_num <- numDeriv::grad(reml_nll_gamma, gamma_hat)
    expect_lt(max(abs(g_num)), 1e-5)
  }

  # Weighted REML matches Cox-Reid objective with weights
  fr_w <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat2, weights = w,
                         type = "REML", n_threads = 1L)
  expect_equal(fr_w$convergence, 0L)
  bw <- unname(coef(fr_w, model = "mean"))
  gw <- unname(coef(fr_w, model = "dispersion"))
  reml_nll_w <- cox_reid_profile(dat2$y, X2, Z2, bw, 1L, as.numeric(dat2$w))
  reml_nd_w <- cox_reid_profile(dat2$y, X2, Z2, bw, 1L, as.numeric(dat2$w),
                                jac = "numderiv")
  expect_equal(-reml_nd_w(gw), fr_w$reml_logLik, tolerance = 1e-6)
  expect_lt(max(abs(numDeriv::grad(reml_nll_w, gw))), 1e-5)
})

test_that("REML closed form holds with weights and the profile gradient matches numDeriv for all links", {
  skip_if_not_installed("numDeriv")
  set.seed(407)
  n <- 40
  d <- data.frame(x1 = runif(n, -1, 1), x2 = rnorm(n), z1 = runif(n, -1, 1),
                  w = sample(1:3, n, replace = TRUE))
  X <- model.matrix(~ x1 + x2, data = d)
  Z <- model.matrix(~ z1, data = d)

  # Weighted constant dispersion: phi = sum(w d) / (sum(w) - p) for every link.
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.8 * d$x1 - 0.4 * d$x2, "logit"), 5)
  for (lk in c("logit", "probit", "cloglog", "cauchit")) {
    fm <- fastsimplexreg(y ~ x1 + x2, data = d, link = lk, weights = w,
                         n_threads = 1L)
    fr <- fastsimplexreg(y ~ x1 + x2, data = d, link = lk, weights = w,
                         type = "REML", n_threads = 1L)
    mu <- fitted(fm)
    dev <- (d$y - mu)^2 / (d$y * (1 - d$y) * mu^2 * (1 - mu)^2)
    expect_equal(unname(fitted(fr, model = "dispersion")[1L]),
                 sum(d$w * dev) / (sum(d$w) - ncol(X)), tolerance = 1e-8)
  }

  # Varying dispersion: the analytic gradient is zero at the optimum and
  # matches numDeriv away from it.
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.8 * d$x1 - 0.4 * d$x2, "logit"),
                  exp(1 + d$z1))
  ids <- c(logit = 1L, probit = 2L, cloglog = 3L, cauchit = 5L)
  for (lk in names(ids)) {
    fr <- fastsimplexreg(y ~ x1 + x2 | z1, data = d, link = lk, weights = w,
                         type = "REML", n_threads = 1L)
    expect_identical(fr$convergence, 0L)
    b <- unname(coef(fr, "mean"))
    g <- unname(coef(fr, "dispersion"))
    prof <- cox_reid_profile(d$y, X, Z, b, 1L, d$w, link_id = ids[[lk]])
    expect_lt(max(abs(numDeriv::grad(prof, g))), 1e-5)
    expect_equal(-cox_reid_profile(d$y, X, Z, b, 1L, d$w, link_id = ids[[lk]],
                                   jac = "numderiv")(g),
                 fr$reml_logLik, tolerance = 1e-6)

    g1 <- g + c(0.3, -0.4)
    o <- fastsimplexreg:::simplex_reml_cpp(
      start = c(b, g1), y = d$y, X = X, Z = Z, mean_link = ids[[lk]],
      maxit = 0L, weights_ = d$w)
    expect_equal(as.numeric(o$reml_value), prof(g1), tolerance = 1e-8)
    expect_equal(as.numeric(o$gradient[-(1:3)]), numDeriv::grad(prof, g1),
                 tolerance = 1e-6)
  }
})

test_that("anova() compares fixed REML fits only through reml_logLik", {
  set.seed(408)
  n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z1 = runif(n, -1, 1))
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * d$x1, "logit"), exp(1 + d$z1))

  r0 <- fastsimplexreg(y ~ x1, data = d, type = "REML", n_threads = 1L)
  r1 <- fastsimplexreg(y ~ x1 | z1, data = d, type = "REML", n_threads = 1L)
  a <- anova(r0, r1)
  expect_equal(unname(a$LogLik), c(r0$reml_logLik, r1$reml_logLik))
  expect_equal(a$Deviance[2L], 2 * (r1$reml_logLik - r0$reml_logLik))
  expect_true(any(grepl("REML", attr(a, "heading"), fixed = TRUE)))

  # logLik() of a REML fit is the log-likelihood at the REML estimates.
  mu <- fitted(r1)
  phi <- fitted(r1, model = "dispersion")
  expect_equal(as.numeric(logLik(r1)), sum(dsimplex(d$y, mu, phi, log = TRUE)),
               tolerance = 1e-10)

  m1 <- fastsimplexreg(y ~ x1 | z1, data = d, n_threads = 1L)
  expect_error(anova(r0, m1), "type = \"ML\"", fixed = TRUE)
  r2 <- fastsimplexreg(y ~ x1 + x2 | z1, data = d, type = "REML", n_threads = 1L)
  expect_error(anova(r1, r2), "same mean design", fixed = TRUE)
  r3 <- fastsimplexreg(y ~ x1 | z1, data = d, link = "probit", type = "REML",
                       n_threads = 1L)
  expect_error(anova(r1, r3), "mean link", fixed = TRUE)
  d$w <- rep(1:2, length.out = n)
  r4 <- fastsimplexreg(y ~ x1, data = d, weights = w, type = "REML",
                       n_threads = 1L)
  expect_error(anova(r4, r1), "type = \"ML\"", fixed = TRUE)
})

test_that("anova() on ZOIS fits requires maximum likelihood fits", {
  set.seed(409)
  n <- 120
  d <- data.frame(x1 = rnorm(n))
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * d$x1, "logit"), 3)
  d$y[1:8] <- 0
  z0 <- fastsimplexzois(y ~ 1, data = d, type = "REML", n_threads = 1L)
  z1 <- fastsimplexzois(y ~ x1, data = d, type = "REML", n_threads = 1L)
  expect_error(anova(z0, z1), "type = \"ML\"", fixed = TRUE)
})
