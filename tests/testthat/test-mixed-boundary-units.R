# Quadrature rule, singular random-effect covariance, units of the covariates,
# zero-weight rows, weighted residuals and profile bounds of the mixed model.

quiet <- suppressWarnings
ns <- asNamespace("fastsimplexreg")

# Random-intercept data with J clusters of size n.
bu_data <- function(J, n, sd, seed, phi = 1, link = "logit", unbalanced = FALSE) {
  set.seed(seed)
  size <- if (unbalanced) sample(1:n, J, TRUE) else rep(n, J)
  g <- rep(seq_len(J), size)
  N <- length(g)
  x <- rnorm(N)
  z <- runif(N, -1, 1)
  mu <- simplex_linkinv(0.3 - 0.6 * x + rnorm(J, 0, sd)[g], link)
  mu <- pmin(pmax(mu, 0.005), 0.995)
  y <- pmin(pmax(rsimplex(N, mu, phi * exp(0.3 * z)), 1e-6), 1 - 1e-6)
  data.frame(y, x, z, g = factor(g))
}

# Data set `s` of a generator over links, cluster sizes and dispersions.
bu_set <- function(s) {
  set.seed(s)
  link <- sample(c("logit", "probit", "cloglog", "neglog", "cauchit"), 1)
  J <- sample(c(8, 15, 30, 60), 1)
  n <- sample(c(2, 4, 8), 1)
  sd <- sample(c(0, 0.15, 0.4, 1, 2), 1)
  phi <- exp(runif(1, -2, 5))
  d <- bu_data(J, n, sd, s + 1e4, phi, link, runif(1) < 0.5)
  list(d = d[order(d$g), ], link = link, nAGQ = sample(c(1L, 11L), 1))
}

bu_fit <- function(e, ...) {
  quiet(fastsimplexregmixed(y ~ x | z, data = e$d, random = ~ 1 | g,
                            link = e$link, nAGQ = e$nAGQ, ...))
}

test_that("Gauss-Hermite weights are accurate for 1 to 200 points", {
  # E Phi(a + s Z) = Phi(a / sqrt(1 + s^2)) for a standard normal Z.
  a <- c(-1, 0.2, 1.5)
  s <- c(0.3, 0.2, 0.4)
  one <- matrix(1, 1, 1)
  for (K in c(21L, 40L, 61L, 101L, 151L, 200L)) {
    m <- vapply(1:3, function(i) ns$simplex_mixed_marginal_predict_cpp(
      a[i], one, one, matrix(s[i]), mean_link = 2L, nGH = K), 0)
    expect_equal(m, pnorm(a / sqrt(1 + s^2)), tolerance = 1e-13, info = paste(K))
  }

  # Moments of a cluster with zero weight, whose random effect is N(0, s^2): its
  # integral is one and its variance s^2 for every rule.
  X <- matrix(1, 2, 1)
  th <- c(0.2, 0.1, log(0.7))
  ev <- function(K, w, i = 1:2, st = 0:2) {
    ns$simplex_mixed_eval_cpp(th, c(0.4, 0.6)[i], X[i, , drop = FALSE],
                              X[i, , drop = FALSE], X[i, , drop = FALSE], st, 1L,
                              nAGQ = K, weights_ = w)$value
  }
  for (K in 2:200) {
    r <- ns$simplex_mixed_ranef_aghq_cpp(th, c(0.4, 0.6), X, X, X, 0:2, 1L,
                                         nAGQ = K, weights_ = c(1, 0))
    expect_equal(r$postvar[1, 1, 2], 0.49, tolerance = 1e-12, info = paste(K))
    expect_equal(ev(K, c(1, 0)), ev(K, 1, 1L, 0:1), tolerance = 1e-12, info = paste(K))
  }
  expect_error(ns$simplex_mixed_eval_cpp(th, c(0.4, 0.6), X, X, X, 0:2, 1L,
                                         nAGQ = 201L), "At most 200")
})

test_that("the log-likelihood with many points equals direct integration", {
  # Small dispersion relative to the cluster size and responses close to one.
  d <- bu_data(6, 3, 1, 3, 30, "probit")
  th <- c(0.3, -0.6, log(30), 0.3, 0)
  X <- cbind(1, d$x)
  W <- cbind(1, d$z)
  one <- matrix(1, nrow(d), 1)
  st <- as.integer(c(0, cumsum(table(d$g))))
  ref <- -quiet(sum(vapply(split(seq_len(nrow(d)), d$g), function(i) {
    h <- function(b) vapply(b, function(v) {
      sum(dsimplex(d$y[i], pnorm(drop(X[i, ] %*% th[1:2]) + v),
                   exp(drop(W[i, ] %*% th[3:4])), log = TRUE)) + dnorm(v, log = TRUE)
    }, 0)
    # The trapezoidal rule converges geometrically for this smooth integrand.
    u <- seq(-9, 9, length.out = 6001)
    v <- h(u)
    v[!is.finite(v)] <- -Inf
    max(v) + log(sum(exp(v - max(v))) * (u[2] - u[1]))
  }, 0)))
  val <- function(K) ns$simplex_mixed_eval_cpp(th, d$y, X, one, W, st, 1L,
                                               mean_link = 2L, nAGQ = K)$value
  err <- abs(vapply(c(61L, 101L, 200L), val, 0) - ref)
  expect_lt(max(err), 0.02)
  expect_lt(err[3], 1e-4)
  expect_error(fastsimplexregmixed(y ~ x, data = d, random = ~ 1 | g, nAGQ = 201L),
               "at most 200")
  f <- quiet(fastsimplexregmixed(y ~ x, data = d, random = ~ 1 | g, nAGQ = 3L))
  expect_error(predict(f, type = "marginal", nGH = 201L), "at most 200")
})

test_that("a start next to zero variance reaches the interior maximum", {
  d <- bu_data(80, 6, 0.6, 1)
  for (type in c("ML", "REML")) {
    f0 <- fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, type = type)
    for (l in c(-8, -12)) {
      f <- fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, type = type,
                               start = c(f0$par[1:4], l))
      expect_identical(f$convergence, 0L)
      expect_equal(f$logLik, f0$logLik, tolerance = 1e-9)
      expect_equal(f$par, f0$par, tolerance = 1e-5)
    }
  }
})

test_that("REML leaves a zero ML variance when l_R increases", {
  # ML gives zero variance in all of these; l_R rises from zero in the first
  # five and has a higher interior maximum in the last one.
  for (s in c(32, 68, 167, 185, 196, 75)) {
    e <- bu_set(s)
    ml <- bu_fit(e)
    expect_lt(ml$Sigma[1, 1], 1e-6)
    r <- bu_fit(e, type = "REML")
    expect_identical(r$convergence, 0L)
    best <- max(vapply(c(-3, -2, -1, 0), function(l) {
      f <- tryCatch(bu_fit(e, type = "REML", start = c(ml$par[1:4], l)),
                    error = function(err) list(convergence = -1L))
      if (f$convergence == 0L) f$reml_logLik else -Inf
    }, 0))
    expect_gt(r$Sigma[1, 1], 1e-3)
    expect_gte(r$reml_logLik, best - 1e-6)
  }
})

test_that("zero variance is kept where the likelihood falls from it", {
  e <- bu_set(81)
  d <- e$d
  a <- list(y = d$y, X = cbind(1, d$x), Z = matrix(1, nrow(d), 1), W = cbind(1, d$z),
            starts = as.integer(c(0, cumsum(table(d$g)))), q = 1L, mean_link = 4L,
            nAGQ = e$nAGQ)
  for (type in c("ML", "REML")) {
    expect_warning(
      f <- fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, type = type,
                               link = e$link, nAGQ = e$nAGQ),
      "covariance matrix is singular")
    expect_identical(f$convergence, 0L)
    expect_lt(f$Sigma[1, 1], 1e-6)
    expect_identical(is.na(unname(f$standard_errors)), c(rep(FALSE, 4), TRUE))
    # One-sided derivative of the objective in the variance is positive.
    fun <- if (type == "ML") ns$simplex_mixed_eval_cpp else ns$simplex_mixed_reml_eval_cpp
    g <- do.call(fun, c(list(theta = c(unname(f$par[1:4]), -6)), a))$gradient
    expect_gt(g[length(g)] / (2 * exp(-12)), 0)
  }
})

test_that("the score in Sigma matches numDeriv", {
  skip_if_not_installed("numDeriv")
  set.seed(3)
  for (q in 1:3) {
    A <- crossprod(matrix(rnorm(q^2), q)) + diag(q)
    M <- crossprod(matrix(rnorm(q^2), q))
    f <- function(om) {
      D <- ns$simplex_mixed_D_from_omega_cpp(om, q)
      S <- D %*% t(D)
      sum(M * S) + log(det(S))
    }
    om <- drop(ns$simplex_mixed_omega_from_D_cpp(t(chol(A))))
    expect_equal(ns$.omega_sigma_score(om, numDeriv::grad(f, om), q),
                 M + solve(A), tolerance = 1e-7)
  }
})

test_that("two random effects reach and leave a singular covariance matrix", {
  set.seed(21)
  J <- 40
  g <- rep(seq_len(J), each = 6)
  n <- length(g)
  x <- rnorm(n)
  t <- runif(n, -1, 1)
  u <- rnorm(J)
  sim <- function(b0, b1) {
    data.frame(y = rsimplex(n, plogis(0.2 - 0.5 * x + b0[g] + b1[g] * t), 1),
               x, t, g = factor(g))
  }
  sets <- list(no_slope = sim(0.6 * u, 0 * u), no_intercept = sim(0 * u, 0.6 * u),
               correlated = sim(0.6 * u, 0.6 * u))
  fit <- function(d, ...) quiet(fastsimplexregmixed(
    y ~ x, data = d, random = ~ 1 + t | g, nAGQ = 5L, ...))
  for (nm in names(sets)) {
    d <- sets[[nm]]
    f <- fit(d)
    expect_identical(f$convergence, 0L, info = nm)
    expect_true(all(is.finite(f$standard_errors[1:3])), info = nm)
    # Starts with one or both standard deviations next to zero.
    for (om in list(c(-8, 0, -1), c(-1, 0, -8), c(-8, 0, -8), c(-1, 0.4, -8))) {
      h <- fit(d, start = c(f$par[1:3], om), inference = FALSE)
      expect_identical(h$convergence, 0L, info = nm)
      expect_equal(h$logLik, f$logLik, tolerance = 1e-6, info = nm)
    }
    r <- fit(d, type = "REML")
    expect_identical(r$convergence, 0L, info = nm)
    expect_true(all(is.finite(r$standard_errors[1:3])), info = nm)
  }
})

test_that("ML compares several starts", {
  e <- bu_set(153)
  f <- bu_fit(e)
  expect_identical(f$convergence, 0L)
  expect_equal(f$logLik, 79.3492, tolerance = 1e-5)
  # Not below the fit without random effects.
  for (s in c(63, 266)) {
    e <- bu_set(s)
    f0 <- quiet(fastsimplexreg(y ~ x | z, data = e$d, link = e$link))
    f <- bu_fit(e)
    expect_identical(f$convergence, 0L)
    expect_gte(f$logLik, f0$logLik - 1e-6)
  }
})

test_that("ML and REML are equivariant to the units of all covariates", {
  skip_if_not_installed("numDeriv")
  set.seed(8)
  J <- 40
  g <- rep(seq_len(J), each = 5)
  n <- length(g)
  b <- matrix(rnorm(2 * J), J) %*% chol(matrix(c(0.5, 0.15, 0.15, 0.4), 2))
  d <- data.frame(x = rnorm(n), z = runif(n, -1, 1), t = rnorm(n), g = factor(g))
  d$y <- rsimplex(n, plogis(0.3 - 0.6 * d$x + b[g, 1] + b[g, 2] * d$t),
                  exp(-0.5 + 0.4 * d$z))
  st <- c(0.1, -0.2, 0.1, 0.2, log(0.5), 0.1, log(0.5))
  for (type in c("ML", "REML")) {
    run <- function(s, ...) fastsimplexregmixed(
      y ~ x | z, random = ~ 1 + t | g, nAGQ = 3L, type = type,
      data = transform(d, x = x * s[1], z = z * s[2], t = t * s[3]), ...)
    f0 <- run(c(1, 1, 1))
    for (s in list(rep(1e-8, 3), rep(1e8, 3), c(1e-3, 1e4, 1e-6), c(1, 1, 1e6))) {
      info <- paste(type, paste(s, collapse = " "))
      f <- run(s)
      m <- c(1, s[1], 1, s[2], 1, s[3], 1)
      shift <- c(rep(0, 6), log(s[3]))
      se <- f0$standard_errors
      expect_identical(f$convergence, f0$convergence, info = info)
      expect_lt(max(abs(f$par * m + shift - f0$par) / se), 1e-5)
      expect_equal(unname(f$standard_errors * m), unname(se), tolerance = 1e-4, info = info)
      expect_lt(max(abs(f$vcov * outer(m, m) - f0$vcov) / outer(se, se)), 1e-4)
      expect_equal(unname(f$hessian / outer(m, m)), unname(f0$hessian),
                   tolerance = 1e-4, info = info)
      zs <- c(1, s[3])
      expect_equal(unname(f$Sigma) * outer(zs, zs), unname(f0$Sigma),
                   tolerance = 1e-5, info = info)
      expect_equal(unname(ranef(f)) %*% diag(zs), unname(ranef(f0)),
                   tolerance = 1e-5, info = info)
      expect_equal(unname(ranef(f, method = "mean")) %*% diag(zs),
                   unname(ranef(f0, method = "mean")), tolerance = 1e-5, info = info)
      expect_equal(f$logLik, f0$logLik, tolerance = 1e-7, info = info)
      expect_equal(fitted(f), fitted(f0), tolerance = 1e-6, info = info)
      if (type == "REML") {
        expect_equal(f$reml_logLik, f0$reml_logLik - log(s[1]), tolerance = 1e-7, info = info)
        expect_equal(f$reml_laplace_rise, f0$reml_laplace_rise, tolerance = 1e-5, info = info)
      }
      # A start given in the units of the data follows the same path.
      h0 <- run(c(1, 1, 1), start = st, inference = FALSE)
      h <- run(s, start = (st - shift) / m, inference = FALSE)
      expect_identical(h$iterations, h0$iterations, info = info)
      quoted <- sub(".*max \\|gradient\\| = ([^,)]+).*", "\\1", h$message)
      expect_equal(as.numeric(quoted), max(abs(h$gradient)), tolerance = 6e-3)
    }
  }

  # The stored gradient is the one of the problem in the units of the data.
  f <- fastsimplexregmixed(y ~ x | z, random = ~ 1 + t | g, nAGQ = 3L, maxit = 2,
                           data = transform(d, x = x * 100, t = t / 10),
                           inference = FALSE) |> quiet()
  one <- rep(1, n)
  nll <- function(th) ns$simplex_mixed_eval_cpp(
    th, d$y, cbind(one, d$x * 100), cbind(one, d$t / 10), cbind(one, d$z),
    as.integer(5 * (0:J)), 2L, nAGQ = 3L)$value
  expect_equal(unname(f$gradient), numDeriv::grad(nll, unname(f$par)), tolerance = 1e-5)
})

test_that("rows with zero weight count nowhere and are predicted", {
  d <- bu_data(20, 5, 0.6, 5)
  d$w <- rep(c(1, 2, 0.5), length.out = nrow(d))
  d$w[c(1, 12, 33)] <- 0
  d$w[d$g == "7"] <- 0
  d$y[12] <- 1 - 1e-12
  # A level and a factor column seen only in rows with zero weight.
  d$f <- factor(ifelse(d$g == "7", "b", "a"))
  keep <- d$w > 0
  for (type in c("ML", "REML")) {
    expect_warning(
      f <- fastsimplexregmixed(y ~ x + f | z, data = d, random = ~ 1 | g,
                               weights = w, type = type),
      "fb is a linear combination")
    r <- fastsimplexregmixed(y ~ x | z, data = droplevels(d[keep, ]),
                             random = ~ 1 | g, weights = w, type = type)
    expect_identical(nobs(f), sum(keep))
    expect_identical(ngrps(f), 19L)
    expect_identical(f$df.residual, r$df.residual)
    expect_identical(f$df, r$df)
    expect_equal(quiet(BIC(f)), quiet(BIC(r)), tolerance = 1e-12)
    expect_equal(f$BIC, r$BIC, tolerance = 1e-12)
    expect_equal(f$par[!is.na(f$par)], r$par, tolerance = 1e-10)
    expect_equal(f$vcov, r$vcov, tolerance = 1e-10)
    expect_length(fitted(f), nrow(d))
    expect_true(all(is.finite(fitted(f))))
    expect_equal(unname(fitted(f)[keep]), unname(fitted(r)), tolerance = 1e-10)
    for (m in c("mode", "mean")) {
      u <- ranef(f, method = m, postVar = TRUE)
      v <- ranef(r, method = m, postVar = TRUE)
      expect_identical(rownames(u), levels(d$g))
      expect_equal(u[rownames(v), 1], v[, 1], tolerance = 1e-10)
      expect_identical(u[["7", 1]], 0)
      expect_equal(attr(u, "postVar")[1, 1, 7], f$Sigma[1, 1])
      expect_equal(attr(u, "postVar")[1, 1, -7], attr(v, "postVar")[1, 1, ])
    }
    for (re in list(NULL, NA)) {
      expect_identical(dim(simulate(f, nsim = 2, seed = 1, re.form = re)), c(nrow(d), 2L))
    }
  }
  # Aliasing of the random-effects design is judged on the same rows.
  d$s <- ifelse(d$g == "7", 1, 0)
  expect_error(fastsimplexregmixed(y ~ x, data = d, random = ~ 1 + s | g, weights = w),
               "rank deficient: s")
})

test_that("Pearson-type residuals carry the square root of the prior weights", {
  d <- bu_data(20, 5, 0.6, 5)
  d$w <- rep(c(1, 4, 0.25), length.out = nrow(d))
  f <- fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, weights = w)
  f1 <- f
  f1$prior.weights <- NULL
  for (type in c("pearson", "deviance", "stdPerr", "stdscor")) {
    expect_equal(residuals(f, type = type), residuals(f1, type = type) * sqrt(d$w),
                 info = type)
  }
  for (type in c("response", "quantile", "adjvar")) {
    expect_identical(residuals(f, type = type), residuals(f1, type = type), info = type)
  }
  expect_equal(sum(residuals(f, type = "deviance")^2), deviance(f, type = "scaled"))
})

test_that("a converged fit has a small Newton decrement", {
  d <- bu_data(40, 5, 0.6, 11)
  for (type in c("ML", "REML")) {
    f <- fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, type = type)
    expect_match(f$message, "Newton decrement = ", fixed = TRUE)
    g <- f$gradient
    if (type == "ML") expect_lte(sum(g * solve(f$hessian, g)), 1e-6)
  }
  skip_if_not_installed("numDeriv")
  # The code of an early stop follows the decrement at that point.
  f <- quiet(fastsimplexregmixed(y ~ x | z, data = d, random = ~ 1 | g, maxit = 1))
  H <- numDeriv::jacobian(function(th) drop(ns$simplex_mixed_eval_cpp(
    th, d$y, cbind(1, d$x), matrix(1, 200, 1), cbind(1, d$z), as.integer(5 * (0:40)),
    1L)$gradient), unname(f$par))
  dec <- sum(f$gradient * solve(H, unname(f$gradient)))
  expect_identical(f$convergence == 0L, dec <= 1e-6)
})

test_that("extractAIC() and glance() warn for REML fits", {
  d <- bu_data(20, 5, 0.6, 5)
  f <- fastsimplexregmixed(y ~ x, data = d, random = ~ 1 | g)
  r <- update(f, type = "REML")
  expect_silent(extractAIC(f))
  expect_warning(v <- extractAIC(r), "extractAIC\\(\\) of a REML fit")
  expect_equal(v[2], r$AIC)
  skip_if_not_installed("generics")
  expect_silent(generics::glance(f))
  expect_warning(gl <- generics::glance(r), "glance\\(\\) AIC/BIC of a REML fit")
  expect_equal(c(gl$AIC, gl$BIC), c(r$AIC, r$BIC))
})

test_that("profile bounds equal direct profiling in any unit of the covariate", {
  skip_on_cran()
  d <- bu_data(30, 4, 0.6, 12)
  fit <- function(k, type = "ML") fastsimplexregmixed(
    y ~ x | z, data = transform(d, x = x * k, z = z / k), random = ~ 1 | g, type = type)
  f <- fit(1)
  ci <- confint(f, parm = c("x", "(phi)_z", "logsd.(Intercept)"), method = "profile")

  # Profile deviance at the bounds, with the other parameters optimized here.
  a <- list(y = d$y, X = cbind(1, d$x), Z = matrix(1, nrow(d), 1), W = cbind(1, d$z),
            starts = as.integer(4 * (0:30)), q = 1L)
  ev <- function(th) do.call(ns$simplex_mixed_eval_cpp, c(list(theta = th), a))
  hat <- unname(f$par)
  for (r in 1:3) {
    k <- c(2L, 4L, 5L)[r]
    for (b in ci[r, ]) {
      o <- nlminb(hat[-k], function(p) ev(append(p, b, k - 1L))$value,
                  function(p) ev(append(p, b, k - 1L))$gradient[-k],
                  control = list(rel.tol = 1e-13))
      expect_equal(2 * (o$objective + f$logLik), qchisq(0.95, 1), tolerance = 1e-4)
    }
  }
  for (k in c(1e-6, 1e6)) {
    ck <- confint(fit(k), parm = rownames(ci), method = "profile")
    expect_equal(unname(ck * c(k, 1 / k, 1)), unname(ci), tolerance = 1e-5,
                 info = paste(k))
  }
})

test_that("profile bounds are found where the inner optimization is difficult", {
  skip_on_cran()
  # Set 4: the inner optimization stops early at a trial value inside the
  # interval. Sets 9 and 104: the path of the variance component reaches zero
  # before the bound, where the solution with positive variance is better.
  for (s in c(4, 9, 104)) {
    e <- bu_set(s)
    e$nAGQ <- 25L
    d <- e$d
    f <- bu_fit(e)
    expect_silent(ci <- confint(f, parm = 3, method = "profile"))
    a <- list(y = d$y, X = cbind(1, d$x), Z = matrix(1, nrow(d), 1), W = cbind(1, d$z),
              starts = as.integer(c(0, cumsum(table(d$g)))), q = 1L,
              mean_link = unname(ns$.simplex_links[[e$link]]), nAGQ = 25L)
    hat <- unname(f$par)
    for (b in ci[1, ]) {
      ev <- function(p) do.call(ns$simplex_mixed_eval_cpp,
                                c(list(theta = append(p, b, 2L)), a))
      val <- vapply(c(hat[5], -3, -1, 0), function(l) {
        quiet(nlminb(c(hat[c(1, 2, 4)], l), function(p) ev(p)$value,
                     function(p) ev(p)$gradient[-3]))$objective
      }, 0)
      expect_equal(2 * (min(val) + f$logLik), qchisq(0.95, 1), tolerance = 0.02,
                   info = paste(s))
    }
  }
})

# Random intercept (and slope `s1` with correlation `rho`) on the logit scale.
bu_logit <- function(seed, J, nj, sb, b, gam, s1 = NULL, rho = 0) {
  set.seed(seed)
  size <- sample(nj[1]:nj[2], J, TRUE)
  g <- factor(rep(seq_len(J), size))
  n <- length(g)
  d <- data.frame(g, x1 = rnorm(n), z1 = rnorm(n))
  u <- rnorm(J)
  eta <- b[1] + b[2] * d$x1 + sb * u[g]
  if (!is.null(s1)) {
    eta <- eta + d$x1 * (s1 * (rho * u + sqrt(1 - rho^2) * rnorm(J)))[g]
  }
  d$y <- rsimplex(n, plogis(eta), exp(gam[1] + gam[2] * d$z1))
  d$y <- pmin(pmax(d$y, 1e-6), 1 - 1e-6)
  d
}

test_that("profile bounds leave a zero variance estimate when that is better", {
  set.seed(20195)
  J <- sample(c(20, 30, 50), 1)
  sb <- sample(c(0, 0.2, 0.4), 1)
  g0 <- sample(c(-0.5, 0, 0.7), 1)
  d <- bu_logit(20195, J, c(3, 8), sb, c(0.3, -0.5), c(g0, 0.3))
  f <- quiet(fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = d))
  expect_identical(f$convergence, 0L)
  expect_lt(f$par[[5]], -4)
  ci <- quiet(confint(f, parm = 1:4, method = "profile"))

  X <- cbind(1, d$x1)
  Z <- cbind(1, d$z1)
  st <- c(0L, cumsum(tabulate(d$g)))
  ev <- function(th) {
    ns$simplex_mixed_eval_cpp(th, d$y, X, matrix(1, nrow(d), 1), Z, st, 1L, 1L, 11L)
  }
  for (k in 1:4) {
    for (side in 1:2) {
      at <- function(u) unname(append(u, ci[k, side], after = k - 1))
      best <- min(vapply(c(-6, -2, -1.2, -0.4), function(l) {
        stats::nlminb(unname(c(f$par[1:4], l))[-k],
                      function(u) ev(at(u))$value,
                      function(u) as.numeric(ev(at(u))$gradient)[-k])$objective
      }, numeric(1)))
      expect_equal(best + as.numeric(logLik(f)), stats::qchisq(0.95, 1) / 2,
                   tolerance = 2e-3)
    }
  }
})

test_that("standard errors at a correlation of one match the rank-one model", {
  skip_if_not_installed("numDeriv")
  # Exact log-likelihood with Sigma = l l', by the trapezoid rule in one dimension.
  rank_one <- function(th, d) {
    u <- seq(-9, 9, length.out = 601)
    eta <- th[1] + th[2] * d$x1 + outer(th[5] + th[6] * d$x1, u)
    mu <- plogis(eta)
    phi <- exp(th[3] + th[4] * d$z1)
    dev <- (d$y - mu)^2 / (d$y * (1 - d$y) * mu^2 * (1 - mu)^2)
    ld <- -0.5 * log(2 * pi * phi) - 1.5 * log(d$y * (1 - d$y)) - dev / (2 * phi)
    h <- sweep(rowsum(ld, d$g), 2, dnorm(u, log = TRUE), "+")
    top <- apply(h, 1, max)
    sum(top + log(rowSums(exp(h - top)) * (u[2] - u[1])))
  }
  set.seed(5575)
  J <- sample(c(20, 30, 50, 100), 1)
  rho <- sample(c(-1, 1), 1)
  sets <- list(
    bu_logit(5575, J, c(3, 10), 0.7, c(0.3, -0.6), c(-0.5, 0.3), 0.5, rho),
    bu_logit(8, 20, c(4, 9), 0.7, c(0.3, -0.6), c(-0.5, 0.3), 0.5, 1)
  )
  for (d in sets) {
    f <- quiet(fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x1 | g, data = d))
    expect_identical(f$convergence, 0L)
    expect_true(is.na(f$standard_errors[[7]]))
    e <- svd(f$D)
    th <- c(f$par[1:4], e$u[, 1] * e$d[1])
    o <- stats::nlminb(th, function(t) -rank_one(t, d))
    V <- solve(numDeriv::hessian(function(t) -rank_one(t, d), o$par))
    expect_equal(unname(f$standard_errors[1:4]), sqrt(diag(V))[1:4],
                 tolerance = 0.01)
    # The Hessian does not depend on how close to zero the second variance is.
    se <- vapply(c(-6.5, -10, -11, -12, -13), function(l) {
      om <- f$par
      om[7] <- l
      H <- ns$simplex_mixed_hessian_fd_cpp(
        om, d$y, cbind(1, d$x1), cbind(1, d$x1), cbind(1, d$z1),
        c(0L, cumsum(tabulate(d$g))), 2L, 1L, 11L)
      sqrt(diag(solve(H[1:6, 1:6])))
    }, numeric(6))
    expect_equal(se[, -1], se[, c(1, 1, 1, 1)], tolerance = 1e-3)
    # Another step of the differences gives the same standard errors.
    f2 <- quiet(update(f, hessian_rel_step = 1e-4))
    expect_equal(f2$standard_errors[1:6], f$standard_errors[1:6],
                 tolerance = 1e-3)
  }
})

test_that("a small variance identified by the data has a standard error", {
  set.seed(31)
  g <- factor(rep(1:40, each = 6))
  x <- rnorm(240)
  mu <- plogis(0.3 - 0.5 * x + rnorm(40, sd = 0.003)[g])
  d <- data.frame(y = rsimplex(240, mu, 4.5e-6), x, g)
  f <- quiet(fastsimplexregmixed(y ~ x, random = ~ 1 | g, data = d))
  expect_identical(f$convergence, 0L)
  expect_gt(exp(f$par[[4]]), 0.002)
  # With n_j large relative to phi the SE of log sd is close to 1 / sqrt(2 J).
  expect_equal(f$standard_errors[[4]], 1 / sqrt(80), tolerance = 0.3)
})

test_that("profile bounds and posterior means exist at a singular covariance matrix", {
  for (seed in c(8603, 8609)) {
    d <- bu_logit(seed, 30, c(3, 7), 0.6, c(0.3, -0.6), c(0, 0.3), 0.4, 0.95)
    f <- quiet(fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x1 | g, data = d,
                                   nAGQ = 9))
    expect_identical(f$convergence, 0L)
    expect_lt(f$par[[7]], -9)
    expect_no_warning(m <- ranef(f, method = "mean", postVar = TRUE))
    expect_true(all(is.finite(m)))
    expect_true(all(is.finite(attr(m, "postVar"))))
    expect_lt(max(abs(m - ranef(f))), 0.1)
    # Every bound is on the profile cutoff of the constrained maximum.
    expect_no_warning(ci <- confint(f, parm = 1:2, method = "profile"))
    st <- c(0L, cumsum(tabulate(d$g)))
    ev <- function(th) {
      ns$simplex_mixed_eval_cpp(th, d$y, cbind(1, d$x1), cbind(1, d$x1),
                                cbind(1, d$z1), st, 2L, 1L, 9L)
    }
    for (side in 1:2) {
      at <- function(u) c(ci[1, side], u, -6)
      o <- stats::nlminb(unname(f$par[2:6]), function(u) ev(at(u))$value,
                         function(u) as.numeric(ev(at(u))$gradient)[2:6])
      expect_equal(o$objective + as.numeric(logLik(f)),
                   stats::qchisq(0.95, 1) / 2, tolerance = 5e-3)
    }
  }
})

test_that("REML standard errors at a singular covariance matrix are accurate", {
  skip_on_cran()
  d <- bu_logit(3, 20, c(4, 8), 0.7, c(0.3, -0.6), c(-0.5, 0.3), 0.5, -1)
  f <- quiet(fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x1 | g, data = d,
                                 nAGQ = 9, type = "REML"))
  expect_identical(f$convergence, 0L)
  # Reference: numDeriv on the REML criterion with the second log SD fixed at -5.
  expect_equal(unname(f$standard_errors[1:6]),
               c(0.1611, 0.1157, 0.13908, 0.13915, 0.16706, 0.085493),
               tolerance = 3e-3)
})
