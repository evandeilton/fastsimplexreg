# Convergence status of the mixed fits, domain of the restricted likelihood,
# identifiability of the random design and consistency of the stored modes.

# Data set number `r` of a generator that covers links, cluster sizes and
# dispersions, including fits with responses close to 0 and 1.
status_data <- local({
  cache <- NULL
  function(r) {
    if (is.null(cache)) {
      set.seed(606)
      cache <<- lapply(1:37, function(i) {
        lk <- sample(c("logit", "probit", "cloglog", "neglog", "cauchit"), 1)
        q <- sample(1:2, 1, prob = c(.7, .3))
        J <- sample(c(10, 30, 80), 1); nj <- sample(c(1, 2, 4, 8), 1)
        sz <- pmax(1, rpois(J, nj))
        g <- rep(seq_len(J), sz); n <- length(g)
        x1 <- rnorm(n); z1 <- runif(n, -1, 1); t1 <- runif(n, -1, 1)
        sdb <- runif(1, 0, 2); phi <- exp(runif(1, -2, 6))
        eta <- rnorm(1) + x1 + rnorm(J, 0, sdb)[g] +
          if (q == 2) rnorm(J, 0, sdb / 2)[g] * t1 else 0
        mu <- switch(lk, logit = plogis(eta), probit = pnorm(eta),
                     cloglog = 1 - exp(-exp(eta)), neglog = exp(-exp(-eta)),
                     cauchit = pcauchy(eta))
        mu <- pmin(pmax(mu, 1e-3), 1 - 1e-3)
        y <- pmin(pmax(rsimplex(n, mu, phi * exp(.3 * z1)), 1e-8), 1 - 1e-8)
        list(d = data.frame(y, x1, z1, t1, g = factor(g)), link = lk, q = q)
      })
    }
    cache[[r]]
  }
})

fit_status <- function(r, nAGQ, type = "ML", formula = y ~ x1 | z1, data = NULL, ...) {
  e <- status_data(r)
  if (is.null(data)) data <- e$d
  fastsimplexregmixed(formula, data = data, link = e$link, nAGQ = nAGQ, type = type,
                      random = if (e$q == 1) ~ 1 | g else ~ 1 + t1 | g, ...)
}

# Low-level inputs (y, X, Z, W, cluster offsets) of data set `r`.
status_args <- function(r) {
  e <- status_data(r); d <- e$d
  one <- rep(1, nrow(d))
  list(y = d$y, X = cbind(one, d$x1),
       Z = if (e$q == 1) matrix(one) else cbind(one, d$t1),
       W = cbind(one, d$z1), starts = as.integer(c(0, cumsum(table(d$g)))),
       q = e$q, mean_link = unname(fastsimplexreg:::.simplex_links[[e$link]]))
}

quiet <- suppressWarnings

test_that("REML is defined where l_m is far from quadratic in beta, with a diagnostic", {
  skip_if_not_installed("numDeriv")
  expect_warning(f <- fit_status(37, 11L, "REML"), "far from quadratic in beta")
  expect_identical(f$convergence, 0L)
  expect_length(f$reml_laplace_rise, 2L)
  expect_gt(max(abs(f$reml_laplace_rise - 0.5)), 0.25)
  expect_true(all(is.finite(f$standard_errors)))
  expect_null(quiet(fit_status(37, 11L))$reml_laplace_rise)

  # The stored rise agrees with its definition, along the eigenvectors of the
  # Hessian for mean columns of unit root mean square.
  a <- status_args(37)
  u <- 1 / sqrt(colMeans(a$X^2))
  nll <- function(b) do.call(fastsimplexreg:::simplex_mixed_eval_cpp,
                             c(list(theta = c(b, f$par[-(1:2)])), a, nAGQ = 11L))$value
  b <- unname(f$par[1:2])
  E <- eigen(numDeriv::hessian(nll, b) * outer(u, u))
  rise <- vapply(2:1, function(i) {
    v <- u * E$vectors[, i] / sqrt(E$values[i])
    (nll(b + v) + nll(b - v)) / 2 - nll(b)
  }, 0)
  expect_equal(f$reml_laplace_rise, rise, tolerance = 1e-4)
})

test_that("the REML gradient matches numDeriv where l_m is far from quadratic", {
  skip_if_not_installed("numDeriv")
  a <- status_args(37)
  th <- unname(quiet(fit_status(37, 11L))$par)
  lr <- function(psi, grad = FALSE) {
    do.call(fastsimplexreg:::simplex_mixed_reml_eval_cpp,
            c(list(theta = c(th[1:2], psi)), a, nAGQ = 11L, need_grad = grad))
  }
  r <- lr(th[-(1:2)], TRUE)
  expect_true(r$valid)
  expect_equal(drop(r$gradient), numDeriv::grad(function(p) lr(p)$value, th[-(1:2)]),
               tolerance = 1e-4)
})

test_that("REML without a reachable maximum ends with code 2 after few trial points", {
  skip_on_cran()
  # A maximum at which one conditional density has two modes.
  st <- c(0.795, 0.409, 4.82, 0.414, 0.339, -0.208, -1.03)
  expect_warning(fm <- fit_status(7, 5L, start = st), "nAGQ >= 25")
  f <- quiet(fit_status(7, 5L, "REML", start = fm$par))
  expect_identical(f$convergence, 2L)
  expect_lte(f$function_evaluations, 60L)
  # The message quotes the returned gradient.
  quoted <- sub(".*max \\|gradient\\| = ([^,)]+).*", "\\1", f$message)
  expect_equal(as.numeric(quoted), max(abs(f$gradient)), tolerance = 6e-3)
})

test_that("convergence is judged by the Newton decrement, whatever the scale", {
  # A stationary point with a very large curvature in one direction.
  f <- quiet(fit_status(18, 11L))
  expect_identical(f$convergence, 0L)
  a <- status_args(18)
  H <- do.call(fastsimplexreg:::simplex_mixed_hessian_fd_cpp,
               c(list(theta = unname(f$par)), a, nAGQ = 11L))
  g <- unname(f$gradient)
  expect_gt(max(abs(g)), 1e-6)
  expect_lte(sum(g * solve(H, g)), 1e-6)

  # Rescaling a covariate changes neither the status nor the maximum.
  set.seed(4)
  g <- rep(1:20, each = 6)
  d <- data.frame(g = factor(g), x1 = rnorm(120), z1 = runif(120, -1, 1))
  d$y <- rsimplex(120, plogis(0.2 + 0.5 * d$x1 + rnorm(20, 0, 0.6)[g]),
                  exp(-0.5 + 0.4 * d$z1))
  fit_k <- function(k, type) {
    fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, nAGQ = 11L, type = type,
                        data = transform(d, x1 = k * x1))
  }
  for (type in c("ML", "REML")) {
    f1 <- fit_k(1, type)
    for (k in c(1e-3, 1e3)) {
      fk <- fit_k(k, type)
      expect_identical(fk$convergence, 0L)
      expect_equal(fk$logLik, f1$logLik, tolerance = 1e-8)
      expect_equal(fk$par[["x1"]] * k, f1$par[["x1"]], tolerance = 1e-4)
      expect_equal(fk$standard_errors[["x1"]] * k, f1$standard_errors[["x1"]],
                   tolerance = 1e-3)
    }
  }
})

test_that("a variance component at zero is a converged fit", {
  f <- quiet(fit_status(1, 11L, "REML"))
  expect_lt(f$Sigma[1, 1], 1e-6)
  expect_identical(f$convergence, 0L)
})

test_that("aliased random-effect columns stop the fit and are named", {
  d <- status_data(33)$d
  d$t2 <- 2 * d$t1 - 1
  expect_error(
    fastsimplexregmixed(y ~ x1, random = ~ 1 + t1 + t2 | g, data = d, nAGQ = 3L),
    "rank deficient: t2 is a linear combination")
})

test_that("the stored modes and covariances belong to the returned estimates", {
  for (type in c("ML", "REML")) {
    f <- quiet(fit_status(33, 11L, type))
    a <- status_args(33)
    r <- do.call(fastsimplexreg:::simplex_mixed_ranef_cpp,
                 c(list(theta = unname(f$par)), a, inner_tol = 1e-12))
    expect_equal(unname(f$ranef), r$b, tolerance = 1e-8)
    expect_equal(f$ranef.postvar, r$postvar, tolerance = 1e-8)
  }
})

test_that("a cluster without a conditional mode gives NA and a warning", {
  # Probit, one response of 1e-12 under a negligible dispersion.
  th <- c(3.2508319711323548 + 2.7282320987559041 * 0.098704438128066438,
          -11.0207328328397125, -2.7502000022720994)
  y <- c(0.4, 0.6, 1e-12)
  X <- matrix(1, 3, 1)
  th0 <- c(0, th[2:3])
  off <- c(0, 0, th[1])
  r <- fastsimplexreg:::simplex_mixed_ranef_cpp(
    th0, y, X, X, X, 0:3, 1L, 2L, off_mu_ = off)
  expect_identical(is.na(r$b[, 1]), c(FALSE, FALSE, TRUE))
  expect_identical(is.na(r$postvar[1, 1, ]), c(FALSE, FALSE, TRUE))
  r2 <- fastsimplexreg:::simplex_mixed_ranef_aghq_cpp(
    th0, y, X, X, X, 0:3, 1L, 2L, nAGQ = 5L, off_mu_ = off)
  expect_identical(is.na(r2$b[, 1]), c(FALSE, FALSE, TRUE))
  expect_identical(is.na(r2$postvar[1, 1, ]), c(FALSE, FALSE, TRUE))
  expect_warning(fastsimplexreg:::.warn_mode_failed(r$b), "not found in 1 cluster")
  expect_silent(fastsimplexreg:::.warn_mode_failed(r$b[1:2, , drop = FALSE]))
})

test_that("simulate() keeps the rows omitted by na.exclude as NA", {
  d <- status_data(33)$d
  d$x1[c(2, 9)] <- NA
  f <- quiet(fit_status(33, 3L, data = d, na.action = na.exclude))
  for (re in list(NULL, NA)) {
    s <- simulate(f, nsim = 2, seed = 1, re.form = re)
    expect_identical(dim(s), c(nrow(d), 2L))
    expect_identical(which(is.na(s$sim_1)), c(2L, 9L))
    expect_identical(rownames(s), rownames(d))
    expect_false(is.null(attr(s, "seed")))
    f0 <- quiet(fit_status(33, 3L, data = d, na.action = na.omit))
    s0 <- simulate(f0, nsim = 2, seed = 1, re.form = re)
    expect_equal(unname(s$sim_2[-c(2, 9)]), s0$sim_2)
  }
})
