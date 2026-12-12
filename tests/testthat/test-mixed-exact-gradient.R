# The mixed-model gradient is the exact gradient of the nAGQ-point AGHQ
# objective reported as logLik, for every nAGQ (nAGQ = 1 is Laplace).

sim_eg <- function(J = 30L, nj = 6L, seed = 11L, q = 1L) {
  set.seed(seed)
  n <- J * nj
  g <- factor(rep(seq_len(J), each = nj))
  x1 <- rnorm(n); z1 <- rnorm(n)
  b0 <- rnorm(J, 0, 0.7)[g]
  b1 <- if (q >= 2L) rnorm(J, 0, 0.4)[g] else 0
  y <- rsimplex(n, simplex_linkinv(0.3 + b0 + (-0.6 + b1) * x1, "logit"),
                exp(-0.8 + 0.3 * z1))
  data.frame(g = g, x1 = x1, z1 = z1, y = y)
}

eg_inputs <- function(dat, q) {
  list(y = dat$y, X = cbind(1, dat$x1), W = cbind(1, dat$z1),
       Z = if (q == 1L) matrix(1, nrow(dat), 1) else cbind(1, dat$x1),
       starts = as.integer(c(0L, cumsum(tabulate(as.integer(dat$g))))), q = q)
}

eg_eval <- function(inp, th, nAGQ, link = 1L) {
  fastsimplexreg:::simplex_mixed_eval_cpp(
    th, inp$y, inp$X, inp$Z, inp$W, inp$starts, inp$q, link,
    nAGQ = nAGQ, n_threads = 1L, inner_maxit = 100L, inner_tol = 1e-10)
}

test_that("the gradient is exact for nAGQ = 1, 3, 5, 11, q = 1, 2 and two links", {
  skip_if_not_installed("numDeriv")
  for (q in 1:2) {
    inp <- eg_inputs(sim_eg(q = q), q)
    th <- c(0.25, -0.5, -0.7, 0.2, if (q == 1L) log(0.6) else c(log(0.6), 0.1, log(0.35)))
    for (link in c(1L, 2L)) for (K in c(1L, 3L, 5L, 11L)) {
      ga <- as.numeric(eg_eval(inp, th, K, link)$gradient)
      gn <- numDeriv::grad(function(t) eg_eval(inp, t, K, link)$value, th)
      # Measured below 1e-7 relative; the tolerance leaves room for platforms.
      expect_lt(max(abs(ga - gn) / pmax(1, abs(gn))), 1e-5)
    }
  }
})

test_that("the nAGQ = 1 fit maximizes the Laplace approximation", {
  skip_if_not_installed("numDeriv")
  dat <- sim_eg(J = 40L, nj = 6L)
  inp <- eg_inputs(dat, 1L)
  fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
                             nAGQ = 1L, n_threads = 1L)
  expect_identical(fit$convergence, 0L)
  th <- unname(fit$par)
  expect_equal(fit$logLik, -eg_eval(inp, th, 1L)$value, tolerance = 1e-10)

  # Independent Laplace approximation in plain R (symbolic derivatives in eta).
  le <- quote(-(y - 1 / (1 + exp(-eta)))^2 /
                (y * (1 - y) * (1 / (1 + exp(-eta)))^2 * (1 - 1 / (1 + exp(-eta)))^2) /
                (2 * phi))
  l1 <- D(le, "eta"); l2 <- D(l1, "eta")
  gi <- as.integer(dat$g)
  laplace <- function(t) {
    eta0 <- drop(inp$X %*% t[1:2]); phi <- exp(drop(inp$W %*% t[3:4]))
    s2 <- exp(2 * t[5]); y <- inp$y; b <- numeric(nlevels(dat$g))
    for (it in 1:100) {
      eta <- eta0 + b[gi]
      g <- rowsum(eval(l1), gi)[, 1] - b / s2
      if (max(abs(g)) < 1e-12) break
      H <- rowsum(eval(l2), gi)[, 1] - 1 / s2
      b <- b - g / H
    }
    eta <- eta0 + b[gi]
    H <- rowsum(eval(l2), gi)[, 1] - 1 / s2
    ll <- -0.5 * log(2 * pi * phi * (y * (1 - y))^3) + eval(le)
    sum(rowsum(ll, gi)[, 1] + dnorm(b, 0, sqrt(s2), log = TRUE) +
          0.5 * log(2 * pi) - 0.5 * log(-H))
  }
  expect_equal(laplace(th), fit$logLik, tolerance = 1e-10)
  # The fit is a stationary point of the plain-R Laplace log-likelihood.
  expect_lt(max(abs(numDeriv::grad(laplace, th))), 1e-3)
})

test_that("the ML Hessian is the Jacobian of the exact gradient", {
  skip_if_not_installed("numDeriv")
  dat <- sim_eg(J = 30L, nj = 6L, q = 2L)
  inp <- eg_inputs(dat, 2L)
  fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x1 | g, data = dat,
                             nAGQ = 3L, n_threads = 1L)
  th <- unname(fit$par)
  Jg <- numDeriv::jacobian(function(t) as.numeric(eg_eval(inp, t, 3L)$gradient), th)
  expect_lt(max(abs(Jg - t(Jg))) / max(abs(Jg)), 1e-6)
  expect_lt(max(abs(unname(fit$hessian) - Jg)) / max(abs(Jg)), 1e-5)
})

test_that("REML: beta_hat maximizes l_m and psi_hat is stationary for l_R", {
  skip_if_not_installed("numDeriv")
  dat <- sim_eg(J = 30L, nj = 6L)
  inp <- eg_inputs(dat, 1L)
  for (K in c(1L, 5L)) {
    fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
                               nAGQ = K, n_threads = 1L, type = "REML")
    expect_identical(fit$convergence, 0L)
    th <- unname(fit$par); psi <- th[-(1:2)]
    gb <- numDeriv::grad(function(b) eg_eval(inp, c(b, psi), K)$value, th[1:2])
    expect_lt(max(abs(gb)), 1e-5)
    lR <- function(s) fastsimplexreg:::simplex_mixed_reml_eval_cpp(
      c(th[1:2], s), inp$y, inp$X, inp$Z, inp$W, inp$starts, 1L, 1L,
      nAGQ = K, inner_tol = 1e-10, need_grad = FALSE)$value
    expect_lt(max(abs(numDeriv::grad(lR, psi))), 1e-4)
    # The reported REML gradient matches numDeriv away from the optimum.
    gr <- fastsimplexreg:::simplex_mixed_reml_eval_cpp(
      c(th[1:2], psi + 0.1), inp$y, inp$X, inp$Z, inp$W, inp$starts, 1L, 1L,
      nAGQ = K, inner_tol = 1e-10, need_grad = TRUE)$gradient
    gn <- numDeriv::grad(lR, psi + 0.1)
    expect_lt(max(abs(as.numeric(gr) - gn) / pmax(1, abs(gn))), 1e-5)
  }
})
