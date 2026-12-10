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

test_that("Cox-Reid REML matches D/(n-p) under small constant dispersion and exact REML gradient", {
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

  # Under small dispersion, REML inflates phi by approximately n / (n - p)
  phi_ml <- unname(fitted(fit_ml, model = "dispersion")[1L])
  phi_reml <- unname(fitted(fit_reml, model = "dispersion")[1L])
  dev_reml <- deviance(fit_reml)
  expect_gt(phi_reml, phi_ml)
  expect_equal(phi_reml, dev_reml / (n - ncol(X_c)), tolerance = 2e-2)

  # Print and summary clearly indicate REML
  expect_true(any(grepl("REML", capture.output(print(fit_reml)), fixed = TRUE)))
  expect_true(any(grepl("REML", capture.output(print(summary(fit_reml))), fixed = TRUE)))

  # Variable dispersion across all 3 link.phi + exact Cox-Reid REML gradient vs numDeriv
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
    p <- ncol(X2)

    reml_nll_gamma <- function(gam) {
      th <- c(beta_hat, gam)
      ev <- fastsimplexreg:::simplex_eval_cpp(
        th, dat2$y, X2, Z2, mean_link = 1L, disp_link = dlk_id, n_threads = 1L
      )
      eta_m <- as.numeric(X2 %*% beta_hat)
      eta_p <- as.numeric(Z2 %*% gam)
      info <- fastsimplexreg:::simplex_expected_info_cpp(
        eta_m, eta_p, X2, Z2, mean_link = 1L, disp_link = dlk_id, n_threads = 1L
      )
      Ibb <- info[seq_len(p), seq_len(p), drop = FALSE]
      as.numeric(ev$value) + 0.5 * as.numeric(determinant(Ibb, logarithm = TRUE)$modulus)
    }

    expect_equal(-reml_nll_gamma(gamma_hat), fr$reml_logLik, tolerance = 1e-8)
    g_num <- numDeriv::grad(reml_nll_gamma, gamma_hat)
    expect_lt(max(abs(g_num)), 1e-4)
  }

  # Weighted REML matches Cox-Reid objective with weights
  fr_w <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat2, weights = w,
                         type = "REML", n_threads = 1L)
  expect_equal(fr_w$convergence, 0L)
  bw <- unname(coef(fr_w, model = "mean"))
  gw <- unname(coef(fr_w, model = "dispersion"))
  reml_nll_w <- function(gam) {
    th <- c(bw, gam)
    ev <- fastsimplexreg:::simplex_eval_cpp(
      th, dat2$y, X2, Z2, mean_link = 1L, disp_link = 1L,
      weights_ = as.numeric(dat2$w), n_threads = 1L
    )
    info <- fastsimplexreg:::simplex_expected_info_cpp(
      as.numeric(X2 %*% bw), as.numeric(Z2 %*% gam), X2, Z2,
      mean_link = 1L, disp_link = 1L, weights_ = as.numeric(dat2$w), n_threads = 1L
    )
    Ibb <- info[seq_len(ncol(X2)), seq_len(ncol(X2)), drop = FALSE]
    as.numeric(ev$value) + 0.5 * as.numeric(determinant(Ibb, logarithm = TRUE)$modulus)
  }
  expect_equal(-reml_nll_w(gw), fr_w$reml_logLik, tolerance = 1e-8)
  expect_lt(max(abs(numDeriv::grad(reml_nll_w, gw))), 1e-4)
})
