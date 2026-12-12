# Fits must not depend on the units of the covariates: multiplying a column by
# s divides its coefficient and standard error by s and changes nothing else,
# except the REML log-likelihood, which falls by log(s) for a mean covariate.

quiet <- function(expr) suppressWarnings(expr)

units_data <- function(n = 200L) {
  set.seed(5)
  d <- data.frame(x = rnorm(n), z = runif(n, 0.2, 2))
  d$y <- rsimplex(n, plogis(0.3 + 0.8 * d$x), (0.6 + 0.8 * d$z)^2)
  d$w <- rep(c(1, 2, 0.5, 1), length.out = n)
  d$a <- rep(c(-0.1, 0.2), length.out = n)
  d$b <- rep(c(0.05, 0.1), length.out = n)
  d
}

# Largest difference in standard errors and relative difference of the SEs.
expect_same_fit <- function(f, f0, s, p_mean, info, tol = 1e-6) {
  expect_identical(f$convergence, f0$convergence, info = info)
  expect_lt(max(abs(f$par * s - f0$par) / f0$standard_errors), tol, label = info)
  expect_equal(unname(f$standard_errors * s), unname(f0$standard_errors),
               tolerance = tol, info = info)
  expect_equal(unname(f$fitted.values), unname(f0$fitted.values),
               tolerance = tol, info = info)
  expect_equal(unname(f$dispersion.values), unname(f0$dispersion.values),
               tolerance = tol, info = info)
  expect_equal(f$logLik, f0$logLik, tolerance = tol, info = info)
  if (!is.null(f0$reml_logLik)) {
    expect_equal(f$reml_logLik, f0$reml_logLik - sum(log(s[seq_len(p_mean)])),
                 tolerance = tol, info = info)
  }
  H <- f$hessian / outer(s, s)
  expect_equal(unname(H), unname(f0$hessian), tolerance = tol, info = info)
  expect_lt(max(abs(f$vcov * outer(s, s) - f0$vcov) /
                  outer(f0$standard_errors, f0$standard_errors)), tol)
}

test_that("ML and REML fits are equivariant to the units of x and z", {
  d <- units_data()
  scales <- c(1e-8, 1e-4, 1e4, 1e8)
  for (lphi in c("log", "sqrt", "identity")) {
    for (type in c("ML", "REML")) {
      f0 <- fastsimplexreg(y ~ x | z, d, link.phi = lphi, type = type)
      expect_identical(f0$convergence, 0L)
      for (s in scales) {
        for (s2 in list(c(s, 1), c(1, s), c(s, 1 / s))) {
          info <- paste(lphi, type, s2[1], s2[2])
          dd <- transform(d, x = x * s2[1], z = z * s2[2])
          f <- tryCatch(
            quiet(fastsimplexreg(y ~ x | z, dd, link.phi = lphi, type = type)),
            error = function(e) conditionMessage(e))
          expect_true(is.list(f), info = paste(info, f[1]))
          if (is.list(f)) {
            expect_same_fit(f, f0, c(1, s2[1], 1, s2[2]), 2L, info)
          }
        }
      }
    }
  }
})

test_that("start, weights, offsets and aliased columns keep the units of the data", {
  d <- units_data()
  fml <- y ~ x + x2 + offset(a) | z + offset(b)
  for (type in c("ML", "REML")) {
    run <- function(sx, sz, start = NULL) {
      dd <- transform(d, x = x * sx, x2 = 2 * x * sx, z = z * sz)
      quiet(fastsimplexreg(fml, dd, weights = w, type = type, start = start))
    }
    f0 <- run(1, 1)
    expect_identical(names(which(f0$aliased)), "x2")
    f <- run(1e7, 1e-7)
    s <- c(1, 1e7, 1, 1e-7)
    keep <- !f0$aliased
    expect_identical(f$convergence, 0L)
    expect_equal(unname(f$par[keep] * s), unname(f0$par[keep]), tolerance = 1e-6)
    expect_equal(unname(f$standard_errors[keep] * s),
                 unname(f0$standard_errors[keep]), tolerance = 1e-6)
    expect_true(is.na(coef(f, "mean")[["x2"]]))

    # The same user starting values in both sets of units.
    st <- c(0.1, 0.5, 0.2, 0.3)
    g0 <- run(1, 1, start = st)
    g <- run(1e7, 1e-7, start = st / s)
    expect_identical(g$convergence, 0L)
    expect_identical(g$iterations, g0$iterations)
    expect_equal(unname(g$par[keep] * s), unname(g0$par[keep]), tolerance = 1e-6)
  }
})

test_that("covariates far from zero converge in ML and REML", {
  set.seed(5)
  n <- 200
  x <- rnorm(n)
  z <- rnorm(n)
  y <- rsimplex(n, plogis(0.3 + 0.8 * x), exp(0.2 + 0.7 * z))
  f0 <- fastsimplexreg(y ~ x | z, data.frame(y, x, z), type = "REML")
  cases <- list(pop = 1e6 * c(3, 1), year = c(2000, 10), seconds = c(1.7e9, 1e7))
  for (nm in names(cases)) {
    k <- cases[[nm]]
    dd <- data.frame(y, x, z, xs = k[1] + k[2] * x, zs = k[1] + k[2] * z)
    for (fml in list(y ~ xs | z, y ~ x | zs, y ~ xs | zs)) {
      f <- tryCatch(quiet(fastsimplexreg(fml, dd, type = "REML")),
                    error = function(e) list(convergence = 99L))
      expect_identical(f$convergence, 0L, info = paste(nm, deparse(fml)))
      if (f$convergence == 0L) {
        expect_equal(unname(f$dispersion.values), unname(f0$dispersion.values),
                     tolerance = 1e-6, info = nm)
        expect_true(all(is.finite(f$standard_errors)))
      }
    }
  }
})

test_that("a REML dispersion slope is found for a covariate with tiny units", {
  set.seed(11)
  n <- 150
  conc <- abs(rnorm(n, 5e-9, 2e-9))
  x <- rnorm(n)
  y <- rsimplex(n, plogis(0.2 + 0.5 * x), exp(-1 + 4e8 * conc))
  a <- fastsimplexreg(y ~ x | nM, data.frame(y, x, nM = conc * 1e9), type = "REML")
  b <- fastsimplexreg(y ~ x | conc, data.frame(y, x, conc), type = "REML")
  expect_identical(b$convergence, 0L)
  expect_equal(b$par[["(phi)_conc"]] * 1e-9, a$par[["(phi)_nM"]], tolerance = 1e-6)
  expect_equal(b$reml_logLik, a$reml_logLik, tolerance = 1e-9)
})

test_that("gradients and messages are in the units of the data", {
  skip_if_not_installed("numDeriv")
  d <- units_data(60L)
  X <- cbind(1, d$x * 1e3)
  Z <- cbind(1, d$z * 1e-3)
  g0 <- c(0.1, 200)
  # With maxit = 0 the profile criterion and its gradient are returned at `start`.
  at <- function(gam) fastsimplexreg:::simplex_reml_cpp(
    start = c(0.2, 5e-4, gam), y = d$y, X = X, Z = Z, maxit = 0L, weights_ = d$w)
  num <- numDeriv::grad(function(g) at(g)$reml_value, g0)
  expect_equal(as.numeric(at(g0)$gradient)[3:4], num, tolerance = 1e-6)

  # l_R from its definition, with log det J_bb in the original units.
  r <- at(g0)
  th <- as.numeric(r$par)
  H <- fastsimplexreg:::simplex_hessian_cpp(th, d$y, X, Z, weights_ = d$w)
  expect_equal(r$reml_value,
               r$value + 0.5 * as.numeric(determinant(H[1:2, 1:2])$modulus),
               tolerance = 1e-10)

  # ML: returned gradient equals the score of the original problem, and the
  # message quotes its largest component.
  for (n_it in c(1L, 2L)) {
    m <- fastsimplexreg:::simplex_bfgs_cpp(c(0, 0, 0, 0), d$y, X, Z, maxit = n_it)
    nll <- function(t) fastsimplexreg:::simplex_eval_cpp(t, d$y, X, Z)$value
    sc <- c(1, 1e-3, 1, 1e3)
    num <- numDeriv::grad(function(u) nll(u * sc), as.numeric(m$par) / sc) / sc
    expect_equal(as.numeric(m$gradient), num, tolerance = 1e-6)
    expect_match(m$message, paste0("max |gradient| = ",
                                   sprintf("%.3g", max(abs(m$gradient)))), fixed = TRUE)
  }
})

test_that("wide ML fits by BFGS do not depend on the units", {
  set.seed(3)
  n <- 600
  X <- cbind(1, matrix(rnorm(n * 34), n))
  y <- rsimplex(n, plogis(drop(X %*% c(0.2, rnorm(34, 0, 0.1)))), 1)
  f0 <- fastsimplexreg.fit(y, X)
  s <- c(1, rep(c(1e-6, 1e6), 17))
  f <- quiet(fastsimplexreg.fit(y, sweep(X, 2, s, "*")))
  expect_identical(c(f0$convergence, f$convergence), c(0L, 0L))
  expect_equal(unname(f$fitted.values), unname(f0$fitted.values), tolerance = 1e-6)
  expect_equal(unname(f$standard_errors * c(s, 1)), unname(f0$standard_errors),
               tolerance = 1e-6)
})

test_that("zero/one-inflated fits are equivariant in all four parts", {
  d <- units_data(300L)
  set.seed(8)
  u <- runif(300)
  d$y[u < plogis(-2 + 0.5 * d$x)] <- 0
  d$y[u > plogis(2 + 0.3 * d$x)] <- 1
  for (type in c("ML", "REML")) {
    f0 <- fastsimplexzois(y ~ x | z | x | x, d, type = type)
    for (k in c(1e-8, 1e-4, 1e4, 1e8)) {
      f <- quiet(fastsimplexzois(y ~ x | z | x | x,
                                 transform(d, x = x * k, z = z / k), type = type))
      s <- c(1, k, 1, 1 / k, 1, k, 1, k)
      info <- paste(type, k)
      expect_identical(f$convergence, 0L, info = info)
      expect_lt(max(abs(f$par * s - f0$par) / f0$standard_errors), 1e-6, label = info)
      expect_equal(unname(f$standard_errors * s), unname(f0$standard_errors),
                   tolerance = 1e-6, info = info)
      expect_equal(unname(f$pi0), unname(f0$pi0), tolerance = 1e-6, info = info)
    }
  }
})

test_that("profile intervals follow the units of the covariates", {
  d <- units_data(60L)
  f0 <- fastsimplexreg(y ~ x | z, d)
  f <- quiet(fastsimplexreg(y ~ x | z, transform(d, x = x * 1e6, z = z * 1e-6)))
  s <- c(1, 1e6, 1, 1e-6)
  ci0 <- confint(f0, method = "profile")
  ci <- quiet(confint(f, method = "profile"))
  expect_lt(max(abs(ci * s - ci0) / f0$standard_errors), 1e-3)
  expect_equal(unname(hatvalues(f)), unname(hatvalues(f0)), tolerance = 1e-8)
})

test_that("the Newton decrement decides convergence when the Hessian is positive definite", {
  # A small gradient in the units of a tiny covariate is not enough.
  d <- units_data()
  X <- cbind(1, d$x)
  Z <- cbind(1, d$z * 1e-9)
  st <- c(0.3, 0.8, 0.5, 0)
  f <- fastsimplexreg.fit(d$y, X, Z, start = st)
  g <- fastsimplexreg.fit(d$y, X, cbind(1, d$z), start = st)
  expect_identical(f$convergence, 0L)
  expect_equal(f$logLik, g$logLik, tolerance = 1e-10)

  # The decrement is proportional to the weights, as the information is.
  dec <- vapply(c(1e-2, 1, 1e2), function(w) {
    e <- fastsimplexreg:::simplex_eval_cpp(st, d$y, X, cbind(1, d$z),
                                           weights_ = rep(w, 200))
    H <- fastsimplexreg:::simplex_hessian_cpp(st, d$y, X, cbind(1, d$z),
                                              weights_ = rep(w, 200))
    sum(e$gradient * solve(H, e$gradient)) / w
  }, numeric(1))
  expect_equal(dec[c(1, 3)], dec[c(2, 2)], tolerance = 1e-10)
})
