# Tests for mixed-model extensions: marginal predictions, AGHQ posterior-mean
# random effects, unconditional simulation, and profile-likelihood confidence
# intervals (fixed and mixed).

# ---------------------------------------------------------------------------
# 1. predict(mfit, type = "marginal", nGH = 21)
# ---------------------------------------------------------------------------

test_that("predict(..., type = 'marginal') matches Monte Carlo across links for q = 1 and q = 2", {
  set.seed(501)
  J <- 24; nj <- 5; n <- J * nj
  dat <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(n),
    z1 = rnorm(n)
  )
  b1 <- rnorm(J, 0, 0.55)[dat$g]

  # All 5 distinct mean links for q = 1
  for (lk in c("logit", "probit", "cloglog", "neglog", "cauchit")) {
    dat$y <- rsimplex(n, simplex_linkinv(0.25 + 0.5 * dat$x1 + b1, link = lk), 1.2)
    mfit <- fastsimplexregmixed(
      y ~ x1 | z1, random = ~ 1 | g, data = dat,
      link = lk, nAGQ = 7L, n_threads = 1L
    )
    expect_equal(mfit$convergence, 0L)

    nd <- data.frame(x1 = c(-1.2, 0.0, 1.2), row.names = c("lo", "mid", "hi"))
    # Out-of-sample without group or dispersion covariates; rownames preserved
    p_marg <- predict(mfit, newdata = nd, type = "marginal", nGH = 21L)
    expect_equal(names(p_marg), c("lo", "mid", "hi"))

    beta_hat <- unname(coef(mfit, model = "mean"))
    sd_b <- sqrt(as.numeric(mfit$Sigma[1L, 1L]))
    set.seed(9001)
    b_mc <- rnorm(40000L, 0, sd_b)
    eta_nd <- as.numeric(cbind(1, nd$x1) %*% beta_hat)
    mc_marg <- vapply(eta_nd, function(e) {
      mean(simplex_linkinv(e + b_mc, link = lk))
    }, numeric(1))
    expect_equal(unname(p_marg), mc_marg, tolerance = 5e-3)

    # Attenuation toward 0.5 vs conditional b = 0 for symmetric links
    if (lk %in% c("logit", "probit", "cauchit")) {
      p_cond0 <- predict(mfit, newdata = nd, re.form = NA)
      expect_lt(abs(p_marg[["hi"]] - 0.5), abs(p_cond0[["hi"]] - 0.5) + 1e-6)
    }
  }

  # q = 2 (random intercept + random slope)
  set.seed(502)
  Sigma_true <- matrix(c(0.55, 0.15, 0.15, 0.35), 2L, 2L)
  L_true <- t(chol(Sigma_true))
  B_true <- matrix(rnorm(J * 2L), J, 2L) %*% t(L_true)
  eta2 <- 0.3 + 0.6 * dat$x1 + B_true[dat$g, 1L] + B_true[dat$g, 2L] * dat$x1
  dat$y <- rsimplex(n, simplex_linkinv(eta2, "logit"), 1.3)
  mfit2 <- fastsimplexregmixed(
    y ~ x1 | z1, random = ~ 1 + x1 | g, data = dat,
    nAGQ = 5L, n_threads = 1L
  )
  expect_equal(mfit2$convergence, 0L)

  nd2 <- data.frame(x1 = c(-1.0, 0.0, 1.0), row.names = c("r1", "r2", "r3"))
  p_marg2 <- predict(mfit2, newdata = nd2, type = "marginal", nGH = 21L)
  expect_equal(names(p_marg2), c("r1", "r2", "r3"))

  set.seed(9002)
  B_mc <- matrix(rnorm(40000L * 2L), 40000L, 2L) %*% t(mfit2$D)
  X_nd2 <- cbind(1, nd2$x1)
  eta_nd2 <- as.numeric(X_nd2 %*% unname(coef(mfit2, model = "mean")))
  mc_marg2 <- vapply(seq_len(nrow(nd2)), function(i) {
    mean(simplex_linkinv(eta_nd2[i] + B_mc[, 1L] + nd2$x1[i] * B_mc[, 2L], "logit"))
  }, numeric(1))
  expect_equal(unname(p_marg2), mc_marg2, tolerance = 5e-3)

  # In-sample na.exclude padding and names
  dat_na <- dat
  rownames(dat_na) <- paste0("obs_", seq_len(n))
  dat_na$x1[c(4L, 27L)] <- NA
  m_na <- fastsimplexregmixed(
    y ~ x1, random = ~ 1 | g, data = dat_na,
    na.action = na.exclude, nAGQ = 5L, n_threads = 1L
  )
  pm_in <- predict(m_na, type = "marginal", nGH = 21L)
  expect_length(pm_in, n)
  expect_equal(names(pm_in), rownames(dat_na))
  expect_true(all(is.na(pm_in[c(4L, 27L)])))
  expect_true(all(is.finite(pm_in[-c(4L, 27L)])))
})

# ---------------------------------------------------------------------------
# 2. ranef(mfit, method = "mean", postVar = TRUE)
# ---------------------------------------------------------------------------

test_that("ranef(..., method = 'mean', postVar = TRUE) matches stats::integrate for q = 1 and works for q = 2 and weighted fits", {
  set.seed(503)
  J <- 16; nj <- 5; n <- J * nj
  dat <- data.frame(
    g = factor(rep(paste0("G", seq_len(J)), each = nj)),
    x1 = rnorm(n),
    w = sample(1:3, n, replace = TRUE)
  )
  b_true <- rnorm(J, 0, 0.7)[dat$g]
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1 + b_true, "logit"), 1.5)

  m1 <- fastsimplexregmixed(
    y ~ x1, random = ~ 1 | g, data = dat,
    nAGQ = 15L, n_threads = 1L
  )
  expect_equal(m1$convergence, 0L)

  re_mean <- ranef(m1, method = "mean", postVar = TRUE)
  pv_mean <- attr(re_mean, "postVar")
  expect_equal(rownames(re_mean), levels(dat$g))
  expect_equal(colnames(re_mean), "(Intercept)")
  expect_equal(dim(pv_mean), c(1L, 1L, J))

  # Compare against exact 1D numerical quadrature (stats::integrate)
  beta_hat <- unname(coef(m1, model = "mean"))
  phi_hat <- exp(unname(coef(m1, model = "dispersion"))[1L])
  sig2 <- as.numeric(m1$Sigma[1L, 1L])
  sd_b <- sqrt(sig2)

  for (j in c(1L, 5L, 10L, 16L)) {
    idx <- which(dat$g == levels(dat$g)[j])
    yj <- dat$y[idx]
    etaj <- beta_hat[1L] + beta_hat[2L] * dat$x1[idx]

    log_joint <- function(b_vec) {
      vapply(b_vec, function(bv) {
        mu_j <- simplex_linkinv(etaj + bv, "logit")
        sum(dsimplex(yj, mu_j, phi_hat, log = TRUE)) +
          stats::dnorm(bv, 0, sd_b, log = TRUE)
      }, numeric(1))
    }
    b_mode <- m1$ranef[j, 1L]
    c_shift <- log_joint(b_mode)
    w_fn <- function(b_vec) exp(log_joint(b_vec) - c_shift)

    lo_int <- b_mode - 12 * sd_b
    hi_int <- b_mode + 12 * sd_b
    Z_int <- stats::integrate(w_fn, lo_int, hi_int,
                              rel.tol = 1e-12, abs.tol = 1e-13)$value
    E_b <- stats::integrate(function(v) v * w_fn(v), lo_int, hi_int,
                            rel.tol = 1e-12, abs.tol = 1e-13)$value / Z_int
    E_b2 <- stats::integrate(function(v) (v - E_b)^2 * w_fn(v), lo_int, hi_int,
                             rel.tol = 1e-12, abs.tol = 1e-13)$value / Z_int

    expect_equal(unname(re_mean[j, 1L]), E_b, tolerance = 1e-10)
    expect_equal(pv_mean[1L, 1L, j], E_b2, tolerance = 1e-9)
  }

  # Weighted q = 1 fit
  m1_w <- fastsimplexregmixed(
    y ~ x1, random = ~ 1 | g, data = dat,
    weights = w, nAGQ = 9L, n_threads = 1L
  )
  re_w <- ranef(m1_w, method = "mean", postVar = TRUE)
  expect_equal(dim(re_w), c(J, 1L))
  expect_true(all(is.finite(re_w)))
  expect_true(all(attr(re_w, "postVar") > 0))

  # q = 2 random intercept + slope (genuine q = 2 data)
  set.seed(5032)
  B2 <- matrix(rnorm(J * 2L), J, 2L) %*% t(chol(matrix(c(0.5, 0.1, 0.1, 0.35), 2L, 2L)))
  dat2 <- dat
  dat2$y <- rsimplex(
    n,
    simplex_linkinv(0.2 + 0.5 * dat2$x1 + B2[dat2$g, 1L] + B2[dat2$g, 2L] * dat2$x1, "logit"),
    1.2
  )
  m2 <- fastsimplexregmixed(
    y ~ x1, random = ~ 1 + x1 | g, data = dat2,
    nAGQ = 5L, n_threads = 1L
  )
  re2 <- ranef(m2, method = "mean", postVar = TRUE)
  pv2 <- attr(re2, "postVar")
  expect_equal(rownames(re2), levels(dat$g))
  expect_equal(colnames(re2), c("(Intercept)", "x1"))
  expect_equal(dim(pv2), c(2L, 2L, J))
  expect_true(all(is.finite(re2)))
  expect_true(all(is.finite(pv2)))
})

# ---------------------------------------------------------------------------
# 3. simulate(mfit, re.form = NA / ~0 / ~-1)
# ---------------------------------------------------------------------------

test_that("simulate() supports unconditional re.form for q = 1 and q = 2 and preserves .Random.seed", {
  set.seed(504)
  J <- 24; nj <- 8; n <- J * nj
  dat <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(n)
  )
  b <- rnorm(J, 0, 0.9)[dat$g]
  dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.4 * dat$x1 + b, "logit"), 0.8)

  m1 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                            nAGQ = 7L, n_threads = 1L)

  # Restore .Random.seed when seed is specified
  set.seed(12345)
  seed_before <- .Random.seed
  sim_na <- simulate(m1, nsim = 12L, seed = 77L, re.form = NA)
  expect_identical(.Random.seed, seed_before)

  sim_z0 <- simulate(m1, nsim = 12L, seed = 77L, re.form = ~ 0)
  sim_m1 <- simulate(m1, nsim = 12L, seed = 77L, re.form = ~ -1)
  expect_identical(sim_na, sim_z0)
  expect_identical(sim_na, sim_m1)
  expect_equal(dim(sim_na), c(n, 12L))
  expect_true(all(as.matrix(sim_na) > 0 & as.matrix(sim_na) < 1))

  # Unconditional simulation has larger variability across draws of cluster means
  # than conditional simulation (which fixes b_hat across draws)
  sim_cond <- simulate(m1, nsim = 12L, seed = 77L, re.form = NULL)
  cluster_sd <- function(sim_df) {
    cm <- apply(sim_df, 2L, function(col) tapply(col, dat$g, mean))
    mean(apply(cm, 1L, stats::sd))
  }
  expect_gt(cluster_sd(sim_na), 2 * cluster_sd(sim_cond))

  # q = 2 works cleanly (genuine q = 2 data)
  set.seed(5042)
  B2 <- matrix(rnorm(J * 2L), J, 2L) %*% t(chol(matrix(c(0.5, 0.12, 0.12, 0.35), 2L, 2L)))
  dat2 <- dat
  dat2$y <- rsimplex(
    n,
    simplex_linkinv(0.1 + 0.4 * dat2$x1 + B2[dat2$g, 1L] + B2[dat2$g, 2L] * dat2$x1, "logit"),
    1.0
  )
  m2 <- fastsimplexregmixed(y ~ x1, random = ~ 1 + x1 | g, data = dat2,
                            nAGQ = 5L, n_threads = 1L)
  sim2 <- simulate(m2, nsim = 3L, seed = 88L, re.form = NA)
  expect_equal(dim(sim2), c(n, 3L))
  expect_true(all(as.matrix(sim2) > 0 & as.matrix(sim2) < 1))

  # Invalid re.form rejected
  expect_error(simulate(m1, re.form = ~ x1), "re.form")
  expect_error(simulate(m1, re.form = "marginal"), "re.form")
})

# ---------------------------------------------------------------------------
# 4. Profile-likelihood confidence intervals (fixed and mixed)
# ---------------------------------------------------------------------------

test_that("confint(..., method = 'profile') satisfies exact LRT condition for fixed fits", {
  set.seed(505)
  n <- 120
  dat <- data.frame(x1 = rnorm(n), z1 = runif(n, 0.2, 1.0))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 1.0 + 0.8 * dat$z1)

  # Standard logit + log dispersion
  fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
  ci_p <- confint(fit, level = 0.90, method = "profile")
  crit <- stats::qchisq(0.90, df = 1L)

  X <- model.matrix(fit, model = "mean")
  Z <- model.matrix(fit, model = "dispersion")
  ll_hat <- as.numeric(logLik(fit))
  th_hat <- unname(coef(fit))

  # Verify 2 * (ll_hat - ll_p(bound)) == qchisq(0.90, 1) for every parameter
  for (k in seq_along(th_hat)) {
    for (side in 1:2) {
      val <- ci_p[k, side]
      obj_u <- function(u) {
        th <- numeric(length(th_hat))
        th[k] <- val
        th[-k] <- u
        ev <- fastsimplexreg:::simplex_eval_cpp(th, dat$y, X, Z, mean_link = 1L, n_threads = 1L)
        if (!isTRUE(ev$valid)) return(1e12)
        as.numeric(ev$value)
      }
      opt_u <- stats::nlminb(th_hat[-k], obj_u)
      lrt <- 2 * (ll_hat + opt_u$objective)
      expect_equal(lrt, crit, tolerance = 1e-3)
    }
  }

  # Identity dispersion link
  fit_id <- fastsimplexreg(y ~ x1 | z1, data = dat, link.phi = "identity", n_threads = 1L)
  ci_id <- confint(fit_id, parm = c("x1", "(phi)_z1"), level = 0.95, method = "profile")
  expect_equal(rownames(ci_id), c("x1", "(phi)_z1"))
  expect_true(all(is.finite(ci_id)))
  expect_true(all(ci_id[, 1L] < coef(fit_id)[c("x1", "(phi)_z1")] &
                  ci_id[, 2L] > coef(fit_id)[c("x1", "(phi)_z1")]))

  # Aliased column produces NA row without failing on estimable columns
  dat$x_dup <- dat$x1
  fit_al <- suppressWarnings(fastsimplexreg(y ~ x1 + x_dup, data = dat, n_threads = 1L))
  ci_al <- confint(fit_al, method = "profile", level = 0.90)
  expect_true(all(is.na(ci_al["x_dup", ])))
  expect_true(all(is.finite(ci_al["x1", ])))

  # Works even when inference = FALSE
  fit_noinf <- fastsimplexreg(y ~ x1, data = dat, inference = FALSE, n_threads = 1L)
  ci_noinf <- confint(fit_noinf, parm = "x1", method = "profile", level = 0.90)
  expect_true(all(is.finite(ci_noinf)))

  # REML fit emits warning that profile CI uses ML log-likelihood
  fit_reml <- fastsimplexreg(y ~ x1, data = dat, type = "REML", n_threads = 1L)
  expect_warning(
    ci_reml <- confint(fit_reml, parm = "x1", method = "profile", level = 0.90),
    "ML log-likelihood"
  )
  expect_true(all(is.finite(ci_reml)))
})

test_that("confint(..., method = 'profile') satisfies exact LRT condition for mixed fits (q = 1 and q = 2)", {
  set.seed(506)
  J <- 20; nj <- 5; n <- J * nj
  dat <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(n)
  )
  b <- rnorm(J, 0, 0.6)[dat$g]
  dat$y <- rsimplex(n, simplex_linkinv(0.15 + 0.55 * dat$x1 + b, "logit"), 1.3)

  m1 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                            nAGQ = 7L, n_threads = 1L)
  expect_equal(m1$convergence, 0L)

  # Profile CI for fixed effect x1 and variance component omega
  omega_nm <- names(m1$omega)[1L]
  ci_m1 <- confint(m1, parm = c("x1", omega_nm), level = 0.90, method = "profile")
  expect_equal(rownames(ci_m1), c("x1", omega_nm))
  expect_true(all(is.finite(ci_m1)))

  # Verify LRT == qchisq(0.90, 1) at the profile bounds
  crit <- stats::qchisq(0.90, df = 1L)
  ord <- m1$order$ord
  starts <- as.integer(m1$order$starts)
  X_ord <- model.matrix(m1, model = "mean")[ord, , drop = FALSE]
  W_ord <- model.matrix(m1, model = "dispersion")[ord, , drop = FALSE]
  Z_ord <- model.matrix(m1, model = "random")[ord, , drop = FALSE]
  y_ord <- dat$y[ord]
  th_hat <- unname(m1$par)
  ll_hat <- as.numeric(logLik(m1))

  for (pnm in c("x1", omega_nm)) {
    k <- match(pnm, names(m1$par))
    for (side in 1:2) {
      val <- ci_m1[pnm, side]
      obj_u <- function(u) {
        th <- numeric(length(th_hat))
        th[k] <- val
        th[-k] <- u
        ev <- fastsimplexreg:::simplex_mixed_eval_cpp(
          th, y_ord, X_ord, Z_ord, W_ord, starts, q = 1L,
          mean_link = 1L, nAGQ = 7L, n_threads = 1L
        )
        if (!isTRUE(ev$valid)) return(1e12)
        as.numeric(ev$value)
      }
      opt_u <- stats::nlminb(th_hat[-k], obj_u)
      lrt <- 2 * (ll_hat + opt_u$objective)
      expect_equal(lrt, crit, tolerance = 1e-3)
    }
  }

  # q = 2 mixed fit profile CI for slope and one variance component
  set.seed(5062)
  B2 <- matrix(rnorm(J * 2L), J, 2L) %*% t(chol(matrix(c(0.5, 0.12, 0.12, 0.35), 2L, 2L)))
  dat2 <- dat
  dat2$y <- rsimplex(
    n,
    simplex_linkinv(0.15 + 0.55 * dat2$x1 + B2[dat2$g, 1L] + B2[dat2$g, 2L] * dat2$x1, "logit"),
    1.1
  )
  m2 <- fastsimplexregmixed(y ~ x1, random = ~ 1 + x1 | g, data = dat2,
                            nAGQ = 5L, n_threads = 1L)
  ci_m2 <- confint(m2, parm = c("x1", names(m2$omega)[1L]),
                   level = 0.90, method = "profile")
  expect_equal(dim(ci_m2), c(2L, 2L))
  expect_true(all(is.finite(ci_m2["x1", ])))
  expect_lt(ci_m2["x1", 1L], coef(m2)["x1"])
  expect_gt(ci_m2["x1", 2L], coef(m2)["x1"])
})
