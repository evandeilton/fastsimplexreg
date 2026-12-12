# Convergence reporting, REML definedness and the global conditional mode.

udev <- function(y, mu) (y - mu)^2 / (y * (1 - y) * mu^2 * (1 - mu)^2)

test_that("fixed REML equals the closed form for every dispersion link", {
  set.seed(7)
  for (r in 1:25) {
    n <- sample(8:30, 1); x1 <- rnorm(n); x2 <- rnorm(n)
    s2 <- exp(runif(1, -3, 7))
    y <- pmin(pmax(rsimplex(n, plogis(rnorm(1) + 2 * x1), s2), 1e-9), 1 - 1e-9)
    dd <- data.frame(y, x1, x2)
    fm <- suppressWarnings(fastsimplexreg(y ~ x1 + x2 | 1, data = dd,
                                          rel_tol = 1e-15, grad_tol = 1e-12))
    phi_cf <- sum(udev(y, fitted(fm))) / (n - 3)
    for (lp in c("log", "sqrt", "identity")) {
      f <- suppressWarnings(fastsimplexreg(y ~ x1 + x2 | 1, data = dd,
                                           link.phi = lp, type = "REML"))
      expect_identical(f$convergence, 0L)
      phi <- unname(fitted(f, model = "dispersion")[1])
      expect_lt(abs(phi / phi_cf - 1), 1e-8)
    }
  }
})

test_that("REML stops with an error when the weights leave no residual degrees of freedom", {
  set.seed(11)
  n <- 30; x1 <- runif(n, -1, 1); x2 <- rnorm(n)
  dd <- data.frame(y = rsimplex(n, plogis(0.2 + 0.8 * x1), 3), x1, x2)
  expect_error(fastsimplexreg(y ~ x1 + x2 | 1, data = dd, weights = rep(0.09, n),
                              type = "REML"), "REML is undefined")
  expect_error(fastsimplexreg(y ~ x1 + x2 | 1, data = dd[1:3, ], type = "REML"),
               "REML is undefined")
  # Just above the limit the estimate is the closed form, not an arbitrary point.
  w <- rep((3 + 1e-3) / n, n)
  f <- fastsimplexreg(y ~ x1 + x2 | 1, data = dd, weights = w, type = "REML")
  fm <- fastsimplexreg(y ~ x1 + x2 | 1, data = dd, weights = w,
                       rel_tol = 1e-15, grad_tol = 1e-12)
  expect_identical(f$convergence, 0L)
  phi_cf <- sum(w * udev(dd$y, fitted(fm))) / (sum(w) - 3)
  expect_lt(abs(unname(fitted(f, model = "dispersion")[1]) / phi_cf - 1), 1e-8)
})

test_that("a line-search stop away from a stationary point is not reported as converged", {
  dd <- data.frame(
    y = c(0.638567080440385, 0.596180449477934, 0.690375662174339, 0.960076695707755,
          0.00411214968948713, 0.239328462026442, 0.000966169450502178,
          0.879677397412809, 0.00109286945021332),
    x1 = c(0.359858647558542, 0.349190931785324, 0.540378731757503, 1.00968096695532,
           -1.09818743457614, -0.358190871059862, -2.65755039618703,
           0.547887624234833, -1.63100687436301),
    x2 = c(-0.0097086402054881, 1.25924242897466, -1.55524304916017,
           0.0494547621332235, -0.772101385699865, -0.385330179969414,
           -0.0997353559367889, 0.90799716219597, 0.643862605457679),
    z = c(-0.0820344423825352, 0.382412535184685, 2.0285129026999, -0.239420985057762,
          0.205055780314641, 0.137706565699984, -1.31183283028082, 0.732740970189089,
          1.6282257609195))
  f <- suppressWarnings(fastsimplexreg(y ~ x1 + x2 | z, data = dd, link = "probit",
                                       type = "REML"))
  if (f$convergence == 0L) {
    # A stationary point is recovered from a start nudged away from it.
    f2 <- suppressWarnings(fastsimplexreg(y ~ x1 + x2 | z, data = dd, link = "probit",
                                          type = "REML", start = unname(f$par) + 1e-3))
    expect_equal(unname(f2$par), unname(f$par), tolerance = 1e-8)
    expect_equal(f2$reml_logLik, f$reml_logLik, tolerance = 1e-12)
  } else {
    expect_identical(f$convergence, 2L)
    expect_match(f$message, "gradient")
  }
})

test_that("the concavity range of l(eta) used for the mode search is conservative", {
  # l(eta) = -d(y; mu(eta)) / (2 phi) is concave in eta for y inside these ranges.
  mu <- list(logit = quote(1 / (1 + exp(-eta))), probit = quote(pnorm(eta)),
             cloglog = quote(1 - exp(-exp(eta))), loglog = quote(exp(-exp(-eta))))
  rng <- list(logit = c(0.0295, 0.9705), probit = c(0.0400, 0.9600),
              cloglog = c(0.0270, 0.9465), loglog = c(0.0535, 0.9730))
  eta <- seq(-8, 8, by = 0.005)
  for (lk in names(mu)) {
    l2 <- D(D(substitute(-(y - M)^2 / (y * (1 - y) * M^2 * (1 - M)^2), list(M = mu[[lk]])),
              "eta"), "eta")
    for (y in c(rng[[lk]], mean(rng[[lk]]))) {
      v <- eval(l2, list(eta = eta, y = y))
      expect_true(all(v[is.finite(v)] <= 1e-8), info = paste(lk, y))
    }
  }
})

test_that("AGHQ is centered at the global maximum of a bimodal cluster posterior", {
  y <- 0.9991; phi <- 24.8; sdb <- 0.85; b0 <- -0.1
  lh <- function(b) {
    m <- plogis(b0 + b)
    -0.5 * log(2 * pi * phi * (y * (1 - y))^3) - udev(y, m) / (2 * phi) +
      dnorm(b, 0, sdb, log = TRUE)
  }
  bb <- seq(-7, 7, by = 0.001); hv <- lh(bb)
  pk <- which(diff(sign(diff(hv))) == -2) + 1
  expect_length(pk, 2L)
  g <- bb[pk][which.max(hv[pk])]
  o <- optimize(function(b) -lh(b), g + c(-0.01, 0.01), tol = 1e-12)$minimum
  lap <- -(lh(o) + 0.5 * log(2 * pi) - 0.5 * log(-numDeriv::hessian(lh, o)[1, 1]))
  one <- matrix(1, 1, 1); th <- c(b0, log(phi), log(sdb))
  r1 <- fastsimplexreg:::simplex_mixed_eval_cpp(th, y, one, one, one, c(0L, 1L), 1L,
                                                mean_link = 1L, nAGQ = 1L)
  expect_true(r1$valid)
  expect_equal(r1$value, lap, tolerance = 1e-6)
  expect_identical(r1$n_multimodal, 1L)
  ref <- -log(integrate(function(b) exp(lh(b)), -10, 10, subdivisions = 5000L,
                        rel.tol = 1e-12)$value)
  r51 <- fastsimplexreg:::simplex_mixed_eval_cpp(th, y, one, one, one, c(0L, 1L), 1L,
                                                 mean_link = 1L, nAGQ = 51L)
  expect_equal(r51$value, ref, tolerance = 1e-6)
})

test_that("the mixed gradient matches numDeriv when a cluster posterior is bimodal", {
  y <- c(0.9991, 0.42, 0.61, 0.35)
  X <- cbind(1, c(0, 0.3, -0.2, 0.5)); Z <- matrix(1, 4, 1); W <- matrix(1, 4, 1)
  st <- c(0L, 1L, 4L)
  th <- c(-0.1, 0.2, log(24.8), log(0.85))
  f <- function(t) fastsimplexreg:::simplex_mixed_eval_cpp(t, y, X, Z, W, st, 1L,
                                                           mean_link = 1L, nAGQ = 7L)
  r <- f(th)
  expect_true(r$valid)
  expect_identical(r$n_multimodal, 1L)
  expect_equal(drop(r$gradient), numDeriv::grad(function(t) f(t)$value, th),
               tolerance = 1e-6)
})

test_that("mixed fits report multimodal clusters and REML stops quickly where Laplace fails", {
  # The seventh data set of this generator (probit, q = 2).
  set.seed(606)
  for (r in 1:7) {
    lk <- sample(c("logit", "probit", "cloglog", "neglog", "cauchit"), 1)
    q <- sample(1:2, 1, prob = c(.7, .3))
    J <- sample(c(10, 30, 80), 1); nj <- sample(c(1, 2, 4, 8), 1)
    sz <- pmax(1, rpois(J, nj))
    g <- rep(seq_len(J), sz); n <- length(g)
    x1 <- rnorm(n); z1 <- runif(n, -1, 1); t1 <- runif(n, -1, 1)
    sdb <- runif(1, 0, 2); phi <- exp(runif(1, -2, 6))
    eta <- rnorm(1) + x1 + rnorm(J, 0, sdb)[g] + if (q == 2) rnorm(J, 0, sdb / 2)[g] * t1 else 0
    mu <- switch(lk, logit = plogis(eta), probit = pnorm(eta),
                 cloglog = 1 - exp(-exp(eta)), neglog = exp(-exp(-eta)),
                 cauchit = pcauchy(eta))
    mu <- pmin(pmax(mu, 1e-3), 1 - 1e-3)
    y <- pmin(pmax(rsimplex(n, mu, phi * exp(.3 * z1)), 1e-8), 1 - 1e-8)
  }
  d <- data.frame(y, x1, z1, t1, g = factor(g))
  expect_warning(
    fm <- fastsimplexregmixed(y ~ x1 | z1, data = d, random = ~ 1 + t1 | g,
                              link = "probit", nAGQ = 5,
                              start = c(0.795, 0.409, 4.82, 0.414, 0.339, -0.208, -1.03)),
    "more than one local maximum")
  expect_identical(fm$convergence, 0L)
  expect_gte(fm$n_multimodal, 1L)
  t0 <- proc.time()[["elapsed"]]
  fr <- suppressWarnings(
    fastsimplexregmixed(y ~ x1 | z1, data = d, random = ~ 1 + t1 | g,
                        link = "probit", nAGQ = 5, type = "REML", start = fm$par))
  expect_identical(fr$convergence, 2L)
  expect_lt(proc.time()[["elapsed"]] - t0, 30)
  f7 <- suppressWarnings(update(fm, nAGQ = 7))
  expect_identical(f7$nAGQ, 7L)
})
