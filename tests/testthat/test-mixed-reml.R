# Restricted maximum likelihood (REML) for fastsimplexregmixed() and the
# Cox-Reid REML of fastsimplexreg(). Data sets are small and fits use one or
# two threads so the file stays fast.

# Group-sorted simulated data with a random intercept (and optional slope).
sim_reml <- function(J = 20L, nj = 6L, seed = 1L, sd_b = 0.6,
                     slope_sd = 0) {
  set.seed(seed)
  n <- J * nj
  g <- factor(rep(seq_len(J), each = nj))
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  b0 <- rnorm(J, 0, sd_b)[g]
  b1 <- rnorm(J, 0, slope_sd)[g]
  mu <- simplex_linkinv(0.3 - 0.6 * x1 + b0 + b1 * x1, "logit")
  y <- rsimplex(n, mu, exp(0.4 + 0.3 * z1))
  data.frame(g = g, x1 = x1, z1 = z1, y = y)
}

# Ordered inputs of the C++ backend (data are already sorted by group).
reml_inputs <- function(fit, data) {
  keep <- fastsimplexreg:::.simplex_mixed_keep(fit)
  X <- model.matrix(fit, model = "mean")[, keep$x, drop = FALSE]
  W <- model.matrix(fit, model = "dispersion")[, keep$w, drop = FALSE]
  Z <- model.matrix(fit, model = "random")
  attributes(X) <- list(dim = dim(X))
  attributes(W) <- list(dim = dim(W))
  attributes(Z) <- list(dim = dim(Z))
  list(y = data$y, X = X, W = W, Z = Z, q = ncol(Z),
       starts = as.integer(fit$order$starts),
       theta = unname(fit$par[!is.na(fit$par)]))
}

# Marginal negative log-likelihood -l_m(theta) and its exact gradient.
lm_eval <- function(inp, theta, nAGQ) {
  fastsimplexreg:::simplex_mixed_eval_cpp(
    theta, inp$y, inp$X, inp$Z, inp$W, inp$starts, inp$q,
    nAGQ = nAGQ, inner_tol = 1e-10
  )
}

# -l_R(psi) computed independently in R: beta_hat by optim() on -l_m and
# H_bb by numDeriv::jacobian() of the exact beta-gradient.
reml_nll_r <- function(inp, psi, beta0, nAGQ) {
  p <- ncol(inp$X)
  f <- function(b) lm_eval(inp, c(b, psi), nAGQ)$value
  gr <- function(b) lm_eval(inp, c(b, psi), nAGQ)$gradient[seq_len(p)]
  o <- optim(beta0, f, gr, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 500))
  H <- numDeriv::jacobian(gr, o$par)
  H <- 0.5 * (H + t(H))
  o$value + 0.5 * as.numeric(determinant(H, logarithm = TRUE)$modulus)
}

# -l_R(psi) from the C++ evaluator (beta warm-started at beta0).
reml_nll_cpp <- function(inp, psi, beta0, nAGQ, need_grad = FALSE) {
  fastsimplexreg:::simplex_mixed_reml_eval_cpp(
    c(beta0, psi), inp$y, inp$X, inp$Z, inp$W, inp$starts, inp$q,
    nAGQ = nAGQ, need_grad = need_grad
  )
}

fit_reml <- function(formula, data, random = ~ 1 | g, nAGQ = 11L, ...) {
  fastsimplexregmixed(formula, random = random, data = data, nAGQ = nAGQ,
                      n_threads = 1L, type = "REML", ...)
}

dat_r <- sim_reml()
fr <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 15L)
fm <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat_r,
                          nAGQ = 15L, n_threads = 1L)

test_that("REML fit converges and stores the REML components", {
  expect_identical(fr$convergence, 0L)
  expect_identical(fr$estimation_type, "REML")
  expect_identical(fm$estimation_type, "ML")
  expect_null(fm$reml_logLik)
  expect_true(is.finite(fr$reml_logLik))
  expect_true(all(is.finite(fr$standard_errors)))
  expect_true(all(eigen(fr$vcov, symmetric = TRUE, only.values = TRUE)$values > 0))
})

test_that("H_bb matches numDeriv and the stored REML value matches an R evaluation", {
  skip_if_not_installed("numDeriv")
  inp <- reml_inputs(fr, dat_r)
  p <- ncol(inp$X)
  beta_hat <- inp$theta[seq_len(p)]
  psi_hat <- inp$theta[-seq_len(p)]

  # Observed information of the beta block against a numDeriv Hessian.
  H_num <- numDeriv::hessian(function(b) lm_eval(inp, c(b, psi_hat), 15L)$value,
                             beta_hat)
  H_cpp <- unname(fr$hessian[seq_len(p), seq_len(p)])
  expect_equal(H_cpp, H_num, tolerance = 1e-4)

  # beta_hat is the marginal ML solution at psi_hat; l_R agrees with R.
  expect_lt(max(abs(lm_eval(inp, inp$theta, 15L)$gradient[seq_len(p)])), 1e-6)
  expect_equal(-reml_nll_r(inp, psi_hat, beta_hat, 15L), fr$reml_logLik,
               tolerance = 1e-7)
  # logLik is the marginal log-likelihood at the REML estimates.
  expect_equal(as.numeric(logLik(fr)), -lm_eval(inp, inp$theta, 15L)$value,
               tolerance = 1e-10)
})

test_that("the REML gradient vanishes at the optimum and matches numDeriv", {
  skip_if_not_installed("numDeriv")
  inp <- reml_inputs(fr, dat_r)
  p <- ncol(inp$X)
  beta_hat <- inp$theta[seq_len(p)]
  psi_hat <- inp$theta[-seq_len(p)]
  f <- function(psi) reml_nll_cpp(inp, psi, beta_hat, 15L)$value

  # Stationarity of l_R at the estimate.
  expect_lt(max(abs(numDeriv::grad(f, psi_hat))), 1e-3)
  expect_lt(max(abs(fr$gradient[-seq_len(p)])), 1e-3)

  # Total (profile) derivative away from the optimum.
  psi0 <- psi_hat + c(0.15, -0.1, 0.2)
  g_cpp <- as.numeric(reml_nll_cpp(inp, psi0, beta_hat, 15L, TRUE)$gradient)
  g_num <- numDeriv::grad(f, psi0)
  expect_equal(g_cpp, g_num, tolerance = 1e-4)
  # The R and C++ objectives agree away from the optimum as well.
  expect_equal(f(psi0), reml_nll_r(inp, psi0, beta_hat, 15L), tolerance = 1e-8)

  # Covariance of psi_hat against the inverse numDeriv Hessian of -l_R.
  V_psi <- unname(fr$vcov[-seq_len(p), -seq_len(p)])
  expect_equal(V_psi, solve(numDeriv::hessian(f, psi_hat)), tolerance = 1e-3)
})

test_that("REML vcov of beta propagates the uncertainty of psi (delta method)", {
  skip_if_not_installed("numDeriv")
  inp <- reml_inputs(fr, dat_r)
  p <- ncol(inp$X)
  ib <- seq_len(p)
  beta_hat <- inp$theta[ib]
  psi_hat <- inp$theta[-ib]

  # Jacobian of beta_hat(psi) and H_bb from independent numerical derivatives.
  bh <- function(psi) as.numeric(reml_nll_cpp(inp, psi, beta_hat, 15L)$beta)
  J <- numDeriv::jacobian(bh, psi_hat)
  H_bb <- numDeriv::hessian(function(b) lm_eval(inp, c(b, psi_hat), 15L)$value,
                            beta_hat)
  V <- unname(fr$vcov)
  V_psi <- V[-ib, -ib]
  expect_equal(V[ib, ib], solve(H_bb) + J %*% V_psi %*% t(J), tolerance = 1e-3)
  expect_equal(V[ib, -ib], J %*% V_psi, tolerance = 1e-3)
  # Treating psi as known understates the standard errors of beta.
  expect_true(all(sqrt(diag(V[ib, ib])) > sqrt(diag(solve(H_bb)))))
})

test_that("l_R is the Laplace approximation of the integral over beta", {
  inp <- reml_inputs(fr, dat_r)
  p <- ncol(inp$X)
  expect_identical(p, 2L)
  beta_hat <- inp$theta[seq_len(p)]
  psi_hat <- inp$theta[-seq_len(p)]
  H <- unname(fr$hessian[seq_len(p), seq_len(p)])

  # Trapezoid rule on a +-8 sd grid in the eigen-coordinates of H_bb^{-1}.
  e <- eigen(solve(H), symmetric = TRUE)
  A <- e$vectors %*% diag(sqrt(e$values))
  u <- seq(-8, 8, length.out = 61L)
  h <- u[2L] - u[1L]
  lm0 <- -lm_eval(inp, inp$theta, 15L)$value
  vals <- outer(u, u, Vectorize(function(a, b) {
    beta <- beta_hat + as.numeric(A %*% c(a, b))
    -lm_eval(inp, c(beta, psi_hat), 15L)$value - lm0
  }))
  log_int <- lm0 + log(sum(exp(vals)) * h^2) + log(abs(det(A)))

  laplace <- fr$reml_logLik + 0.5 * p * log(2 * pi)
  expect_lt(abs(laplace - log_int), 5e-3)
})

test_that("REML inflates the variance component relative to ML", {
  expect_gt(fr$Sigma[1L, 1L], fm$Sigma[1L, 1L])
  expect_equal(unname(fr$coefficients$mean), unname(fm$coefficients$mean),
               tolerance = 0.05)
  # REML standard errors of beta reflect the larger variance component.
  expect_gt(fr$standard_errors[["(Intercept)"]], fm$standard_errors[["(Intercept)"]])
})

test_that("REML fits are invariant to the number of threads", {
  f1 <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 7L)
  f2 <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat_r,
                            nAGQ = 7L, n_threads = 2L, type = "REML")
  expect_equal(f2$par, f1$par, tolerance = 1e-6)
  expect_equal(f2$reml_logLik, f1$reml_logLik, tolerance = 1e-8)
  expect_equal(f2$standard_errors, f1$standard_errors, tolerance = 1e-4)
})

test_that("integer weights match row replication under REML", {
  set.seed(7)
  w <- sample(1:2, nrow(dat_r), replace = TRUE)
  d_w <- transform(dat_r, w = w)
  d_rep <- dat_r[rep(seq_len(nrow(dat_r)), w), ]
  fw <- fit_reml(y ~ x1 | z1, d_w, nAGQ = 7L, weights = w)
  frp <- fit_reml(y ~ x1 | z1, d_rep, nAGQ = 7L)
  expect_identical(fw$convergence, 0L)
  expect_equal(fw$par, frp$par, tolerance = 1e-6)
  expect_equal(fw$reml_logLik, frp$reml_logLik, tolerance = 1e-8)
})

test_that("mean and dispersion offsets shift REML estimates exactly", {
  # The two fits start from different values, so they agree to the optimizer
  # tolerance rather than to rounding.
  d_o <- transform(dat_r, om = 0.5 * x1, op = -0.2 * z1)
  f0 <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 7L)
  fo <- fit_reml(y ~ x1 + offset(om) | z1 + offset(op), d_o, nAGQ = 7L)
  expect_identical(fo$convergence, 0L)
  expect_equal(fo$coefficients$mean[["x1"]], f0$coefficients$mean[["x1"]] - 0.5,
               tolerance = 1e-4)
  expect_equal(fo$coefficients$dispersion[["z1"]],
               f0$coefficients$dispersion[["z1"]] + 0.2, tolerance = 1e-4)
  expect_equal(fo$Sigma, f0$Sigma, tolerance = 1e-4)
  expect_equal(fo$reml_logLik, f0$reml_logLik, tolerance = 1e-7)
})

test_that("aliased columns are dropped under REML", {
  d_a <- transform(dat_r, x2 = 2 * x1)
  f0 <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 7L)
  expect_warning(fa <- fit_reml(y ~ x1 + x2 | z1, d_a, nAGQ = 7L),
                 "rank deficient")
  expect_true(is.na(fa$par[["x2"]]))
  expect_true(is.na(fa$standard_errors[["x2"]]))
  keep <- !is.na(fa$par)
  expect_equal(unname(fa$par[keep]), unname(f0$par), tolerance = 1e-6)
  expect_equal(fa$reml_logLik, f0$reml_logLik, tolerance = 1e-8)
})

test_that("REML estimates stabilize as nAGQ grows", {
  f11 <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 11L)
  expect_equal(f11$par, fr$par, tolerance = 1e-3)
  f3 <- expect_no_warning(fit_reml(y ~ x1 | z1, dat_r, nAGQ = 3L))
  expect_identical(f3$convergence, 0L)
})

test_that("REML handles a random intercept and slope (q = 2)", {
  skip_if_not_installed("numDeriv")
  d2 <- sim_reml(J = 24L, nj = 6L, seed = 3L, sd_b = 0.6, slope_sd = 0.4)
  f2 <- fit_reml(y ~ x1, d2, random = ~ 1 + x1 | g, nAGQ = 11L)
  expect_identical(f2$convergence, 0L)
  expect_identical(dim(f2$Sigma), c(2L, 2L))
  expect_true(all(is.finite(f2$standard_errors)))

  inp <- reml_inputs(f2, d2)
  p <- ncol(inp$X)
  f <- function(psi) reml_nll_cpp(inp, psi, inp$theta[seq_len(p)], 11L)$value
  expect_lt(max(abs(numDeriv::grad(f, inp$theta[-seq_len(p)]))), 5e-3)
})

test_that("REML method contracts: print, summary, anova, confint, extractors", {
  expect_true(any(grepl("Estimation: REML", capture.output(print(fr)), fixed = TRUE)))
  expect_true(any(grepl("REML log-likelihood", capture.output(print(summary(fr))),
                        fixed = TRUE)))
  expect_identical(summary(fr)$estimation_type, "REML")

  ll <- logLik(fr)
  expect_identical(attr(ll, "df"), 5L)
  expect_warning(aic <- AIC(fr), "REML")
  expect_equal(aic, -2 * as.numeric(ll) + 2 * 5)
  expect_equal(fr$AIC, aic)
  expect_warning(AIC(fm, fr), "REML")
  expect_warning(BIC(fm, fr), "REML")
  expect_no_warning(AIC(fm))

  # REML vs ML, or REML fits with different mean designs: refused.
  expect_error(anova(fm, fr), "type = \"ML\"")
  fr_x0 <- fit_reml(y ~ 1 | z1, dat_r, nAGQ = 7L)
  fr_7 <- fit_reml(y ~ x1 | z1, dat_r, nAGQ = 7L)
  expect_error(anova(fr_x0, fr_7), "same mean design")
  # REML fits with a different mean link or nAGQ: refused.
  fr_pr <- fit_reml(y ~ x1 | 1, dat_r, nAGQ = 7L, link = "probit")
  expect_error(anova(fr_pr, fr_7), "mean link and nAGQ")
  fr_c9 <- fit_reml(y ~ x1 | 1, dat_r, nAGQ = 9L)
  expect_error(anova(fr_c9, fr_7), "mean link and nAGQ")

  # Same mean design: REML log-likelihoods are compared.
  fr_c <- fit_reml(y ~ x1 | 1, dat_r, nAGQ = 7L)
  tab <- anova(fr_c, fr_7)
  expect_equal(tab$LogLik, c(fr_c$reml_logLik, fr_7$reml_logLik))
  expect_match(attr(tab, "heading")[1L], "REML")

  # Profile intervals use the ML likelihood with a warning.
  expect_warning(ci <- confint(fr_7, parm = "x1", method = "profile"),
                 "ML marginal log-likelihood")
  expect_true(all(is.finite(ci)))
  expect_true(ci[1L] < fr_7$par[["x1"]] && fr_7$par[["x1"]] < ci[2L])

  # A failed ML refit stops instead of profiling from the REML estimates.
  local_mocked_bindings(
    simplex_mixed_bfgs_cpp = function(...) {
      list(par = NA_real_, value = NA_real_, convergence = 1L)
    }
  )
  expect_error(suppressWarnings(confint(fr_7, parm = "x1", method = "profile")),
               "ML refit")

  # Random effects, prediction and simulation work unchanged.
  expect_identical(dim(ranef(fr_7)), c(20L, 1L))
  expect_true(all(is.finite(predict(fr_7, type = "response"))))
  expect_true(all(is.finite(predict(fr_7, newdata = dat_r[1:5, ], type = "marginal"))))
  expect_identical(dim(simulate(fr_7, nsim = 2L, seed = 1L)), c(nrow(dat_r), 2L))
})

test_that("fixed-model REML maximizes the Cox-Reid profile likelihood with observed information", {
  skip_if_not_installed("numDeriv")
  set.seed(3)
  n <- 60L
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), z1 = rnorm(n))
  mu <- simplex_linkinv(0.2 - 0.8 * d$x1 + 0.5 * d$x2, "logit")
  d$y <- rsimplex(n, mu, exp(0.5 + 0.9 * d$z1))
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = d, type = "REML", n_threads = 1L)
  expect_identical(fit$convergence, 0L)

  X <- cbind(1, d$x1, d$x2)
  Z <- cbind(1, d$z1)
  p <- ncol(X)
  nll <- function(b, g) fastsimplexreg:::simplex_eval_cpp(c(b, g), d$y, X, Z)
  # Newton solve for beta_hat(gamma) with the analytic observed Hessian.
  beta_hat <- function(g, b) {
    for (it in 1:100) {
      H <- fastsimplexreg:::simplex_hessian_cpp(c(b, g), d$y, X, Z)[1:p, 1:p]
      st <- solve(H, nll(b, g)$gradient[1:p])
      b <- b - st
      if (max(abs(st)) < 1e-13) break
    }
    b
  }
  b0 <- unname(fit$par[1:p])
  # Cox-Reid profile with the observed information J_bb at beta_hat(gamma).
  prof <- function(g) {
    b <- beta_hat(g, b0)
    J <- fastsimplexreg:::simplex_hessian_cpp(c(b, g), d$y, X, Z)[1:p, 1:p]
    -nll(b, g)$value - 0.5 * as.numeric(determinant(J)$modulus)
  }
  o <- optim(unname(fit$par[-(1:p)]), function(g) -prof(g),
             gr = function(g) -numDeriv::grad(prof, g), method = "BFGS",
             control = list(reltol = 1e-15, maxit = 500))

  expect_equal(unname(fit$par[-(1:p)]), o$par, tolerance = 1e-5)
  expect_equal(unname(fit$par[1:p]), beta_hat(o$par, b0), tolerance = 1e-5)
  expect_equal(fit$reml_logLik, -o$value, tolerance = 1e-9)
  expect_lt(max(abs(numDeriv::grad(prof, unname(fit$par[-(1:p)])))), 1e-4)
  expect_lt(max(abs(fit$gradient)), 1e-5)
})

test_that("fixed-model REML reaches a profile gradient below 1e-5 for all links", {
  set.seed(4)
  n <- 70L
  d <- data.frame(x1 = rnorm(n), z1 = rnorm(n), w = sample(1:3, n, TRUE))
  d$y <- rsimplex(n, simplex_linkinv(0.1 - 0.7 * d$x1, "logit"),
                  exp(0.6 + 0.8 * d$z1))
  for (lk in c("logit", "probit", "cloglog", "cauchit")) {
    f0 <- fastsimplexreg(y ~ x1 | z1, data = d, link = lk, type = "REML",
                         n_threads = 1L)
    fw <- fastsimplexreg(y ~ x1 | z1, data = d, link = lk, type = "REML",
                         weights = w, n_threads = 1L)
    expect_identical(f0$convergence, 0L)
    expect_identical(fw$convergence, 0L)
    expect_lt(max(abs(f0$gradient)), 1e-5)
    expect_lt(max(abs(fw$gradient)), 1e-5)
  }
})

test_that("fixed-model profile intervals stop when the ML refit fails", {
  set.seed(5)
  n <- 50L
  d <- data.frame(x1 = rnorm(n))
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * d$x1, "logit"), 2)
  fit <- fastsimplexreg(y ~ x1, data = d, type = "REML", n_threads = 1L)
  local_mocked_bindings(
    simplex_bfgs_cpp = function(...) {
      list(par = NA_real_, value = NA_real_, convergence = 1L)
    }
  )
  expect_error(suppressWarnings(confint(fit, parm = "x1", method = "profile")),
               "ML refit")
})
