# Working correlation parameter of fastsimplexgee(): estimating equation (5) of
# Song, Qiu and Tan (2004) with an identity working covariance, global search,
# time-unit equivariance, admissible ranges and boundary warnings.

# Clusters of unequal size with Gaussian-copula dependence exp(-rate * lag) (or
# exchangeable correlation `rho`), covariate x, and prior weights w.
gee_alpha_sim <- function(M = 40L, rate = 0.5, seed = 1L, gap = NULL,
                          rho = NULL, sizes = 2:6) {
  set.seed(seed)
  if (is.null(gap)) gap <- function(n) stats::runif(n, 0.3, 2)
  do.call(rbind, lapply(seq_len(M), function(m) {
    n <- sample(sizes, 1L)
    t <- cumsum(gap(n))
    x <- stats::rnorm(n)
    R <- if (is.null(rho)) exp(-rate * abs(outer(t, t, "-"))) else
      (1 - rho) * diag(n) + rho
    u <- stats::pnorm(drop(t(chol(R)) %*% stats::rnorm(n)))
    u <- pmin(pmax(u, 1e-7), 1 - 1e-7)
    data.frame(id = m, t = t, x = x, w = stats::runif(n, 0.3, 2.5),
               y = qsimplex(u, mu = stats::plogis(0.2 + 0.6 * x), phi = 0.8))
  }))
}

# Products r_j r_k, lags and weights sqrt(w_j w_k) of all within-cluster pairs,
# from the fitted means and dispersions; rows are ordered by (id, t).
gee_alpha_pairs <- function(fit, d, w = rep(1, nrow(d))) {
  mu <- unname(fitted(fit))
  phi <- unname(fitted(fit, model = "dispersion"))
  u <- mu * (1 - mu)
  s <- (d$y - mu) * (mu^2 - 2 * mu * d$y + d$y) / (d$y * (1 - d$y)) / phi / u^3
  r <- s / sqrt(1 / (phi * u^3) + 3 / u)
  do.call(rbind, lapply(split(seq_along(r), d$id), function(ix) {
    if (length(ix) < 2L) return(NULL)
    jk <- utils::combn(ix, 2L)
    data.frame(q = r[jk[1L, ]] * r[jk[2L, ]], lag = abs(d$t[jk[2L, ]] - d$t[jk[1L, ]]),
               w = sqrt(w[jk[1L, ]] * w[jk[2L, ]]))
  }))
}

# Smallest value of sum w (q - rho^lag)^2 over a fine grid of decay rates.
gee_alpha_grid_min <- function(P, negative = FALSE) {
  rate <- exp(seq(log(1e-4 / max(P$lag)), log(40 / min(P$lag)), length.out = 4000L))
  W <- tapply(P$w, P$lag, sum)
  lag <- as.numeric(names(W))
  C <- as.numeric(tapply(P$w * P$q, P$lag, sum))
  f <- function(sgn) {
    E <- exp(-outer(rate, lag)) * rep(sgn, each = length(rate))
    min(E^2 %*% W - 2 * E %*% C)
  }
  f0 <- min(0, f(rep(1, length(lag))))
  if (negative) f0 <- min(f0, f(ifelse(lag %% 2 == 1, -1, 1)))
  f0 + sum(P$w * P$q^2)
}
gee_alpha_obj <- function(P, a) sum(P$w * (P$q - a^P$lag)^2)

test_that("Exc alpha is the weighted mean of the residual products over all pairs", {
  d <- gee_alpha_sim(rho = 0.5, seed = 2L)
  fit <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "Exc")
  expect_equal(fit$alpha, mean(gee_alpha_pairs(fit, d)$q), tolerance = 1e-10)
  fit_w <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "Exc",
                          weights = w)
  P <- gee_alpha_pairs(fit_w, d, d$w)
  expect_equal(fit_w$alpha, sum(P$w * P$q) / sum(P$w), tolerance = 1e-10)
})

test_that("AR1 alpha is the least-squares minimizer over all pairs, with either sign", {
  visits <- function(n) sample(c(1, 1, 1, 2, 3), n, TRUE)
  for (seed in 1:6) {
    d <- gee_alpha_sim(seed = seed, gap = visits, rate = 0.5)
    # Odd visits flipped around 1/2 give negative lag-1 dependence.
    if (seed > 3L) {
      odd <- d$t %% 2 == 1
      d$y[odd] <- 1 - d$y[odd]
    }
    fit <- fastsimplexgee(if (seed > 3L) y ~ 1 else y ~ x, id = id, time = t,
                          data = d, corr = "AR1", weights = w, tol = 1e-10)
    P <- gee_alpha_pairs(fit, d, d$w)
    expect_equal(fit$convergence, 0L)
    expect_lt(gee_alpha_obj(P, fit$alpha), gee_alpha_grid_min(P, negative = TRUE) + 1e-9)
    expect_equal(fit$alpha < 0, seed > 3L)
  }
})

test_that("AR1 and CAR1 agree on integer times when alpha is positive", {
  d <- gee_alpha_sim(seed = 3L, gap = function(n) sample(1:3, n, TRUE))
  f1 <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "AR1", tol = 1e-10)
  f2 <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "CAR1", tol = 1e-10)
  expect_equal(f1$alpha, f2$alpha, tolerance = 1e-8)
  expect_equal(f1$par, f2$par, tolerance = 1e-8)
  expect_equal(vcov(f1), vcov(f2), tolerance = 1e-8)
})

test_that("CAR1 alpha is the global minimizer when the objective has several minima", {
  # Random-intercept data with gaps from 0.05 to 30 give multimodal objectives.
  n_fit <- 0L
  for (s in 1:60) {
    set.seed(s)
    M <- sample(6:20, 1L)
    d <- do.call(rbind, lapply(seq_len(M), function(m) {
      n <- sample(2:4, 1L)
      t <- sort(round(cumsum(stats::rexp(n, 1 / sample(c(0.05, 1, 30), n, TRUE)) + 0.01), 3))
      data.frame(id = m, t = t, y = rsimplex(n, stats::plogis(stats::rnorm(1, 0, 0.8)), 0.5))
    }))
    fit <- tryCatch(suppressWarnings(
      fastsimplexgee(y ~ 1, id = id, time = t, data = d, corr = "CAR1")
    ), error = function(e) NULL)
    if (is.null(fit) || fit$alpha == 0) next
    n_fit <- n_fit + 1L
    P <- gee_alpha_pairs(fit, d)
    f_hat <- gee_alpha_obj(P, fit$alpha)
    expect_lt(f_hat, gee_alpha_grid_min(P) + 1e-8)
  }
  expect_gt(n_fit, 30L)
})

test_that("CAR1 and AR1 fits do not depend on the unit of time", {
  set.seed(5)
  d <- gee_alpha_sim(M = 60L, seed = 5L, rate = log(2) / 7,
                     gap = function(n) round(stats::runif(n, 4, 12)))
  ref <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "CAR1")
  units <- c(week = 7, year = 365.25, hour = 1 / 24, second = 1 / 86400)
  for (u in units) {
    d$tt <- d$t / u
    fit <- fastsimplexgee(y ~ x, id = id, time = tt, data = d, corr = "CAR1")
    expect_equal(fit$convergence, 0L)
    expect_equal(fit$log_alpha / u, ref$log_alpha, tolerance = 1e-9)
    expect_equal(fit$alpha^(7 / u), ref$alpha^7, tolerance = 1e-7)
    expect_equal(fit$par, ref$par, tolerance = 1e-9)
    expect_equal(fit$standard_errors, ref$standard_errors, tolerance = 1e-9)
    expect_equal(fit$standard_errors_naive, ref$standard_errors_naive, tolerance = 1e-9)
    expect_equal(fit$QIC, ref$QIC, tolerance = 1e-9)
  }
  # AR1 with visits coded in multiples of a common unit.
  a1 <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "AR1")
  d$t10 <- d$t * 10
  a10 <- fastsimplexgee(y ~ x, id = id, time = t10, data = d, corr = "AR1")
  expect_equal(a10$alpha^10, a1$alpha, tolerance = 1e-9)
  expect_equal(a10$standard_errors, a1$standard_errors, tolerance = 1e-9)
})

test_that("a CAR1 alpha below the smallest number in the time unit is reported", {
  d <- gee_alpha_sim(M = 40L, seed = 6L)
  d$tt <- d$t / 5000
  expect_warning(
    fit <- fastsimplexgee(y ~ x, id = id, time = tt, data = d, corr = "CAR1"),
    "finer time unit"
  )
  ref <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "CAR1")
  expect_equal(fit$alpha, 0)
  expect_equal(fit$log_alpha / 5000, ref$log_alpha, tolerance = 1e-9)
  expect_equal(fit$standard_errors, ref$standard_errors, tolerance = 1e-9)
})

test_that("boundary estimates of alpha are reported by a warning", {
  # Negative dependence in 30 pairs and one cluster of size 4: the mean product
  # is below the Exc lower limit -1/3.
  set.seed(8)
  d <- data.frame(id = c(rep(1:30, each = 2L), rep(31L, 4L)), t = c(rep(1:2, 30L), 1:4))
  d$y <- stats::plogis(ifelse(d$t %% 2 == 1, -0.9, 0.9) +
                         stats::rnorm(nrow(d), 0, 0.05))
  expect_warning(
    f <- fastsimplexgee(y ~ 1, id = id, time = t, data = d, corr = "Exc"),
    "positive definite"
  )
  expect_true(f$alpha_boundary)
  expect_gt(f$alpha, -1 / 3)
  expect_equal(f$alpha, -1 / 3, tolerance = 1e-3)

  # Negative dependence at lag 1 only (pairs): CAR1 limit alpha = 0.
  d2 <- d[d$t <= 2, ]
  expect_warning(
    f0 <- fastsimplexgee(y ~ 1, id = id, time = t, data = d2, corr = "CAR1"),
    "boundary alpha = 0"
  )
  expect_identical(f0$alpha, 0)
  fi <- fastsimplexgee(y ~ 1, id = id, time = t, data = d2, corr = "Ind")
  expect_equal(f0$par, fi$par, tolerance = 1e-8)
  expect_equal(vcov(f0), vcov(fi), tolerance = 1e-7)
  # With even lags only, the sign of the AR1 alpha is not identified.
  d2$t2 <- 2 * d2$t
  expect_warning(
    fe <- fastsimplexgee(y ~ 1, id = id, time = t2, data = d2, corr = "AR1"),
    "boundary alpha = 0"
  )
  expect_identical(fe$alpha, 0)

  # Nearly constant clusters: correlation 1 at every lag.
  set.seed(1)
  M <- 30L
  d <- data.frame(id = rep(seq_len(M), each = 4L), t = rep(1:4, M))
  d$y1 <- stats::plogis(stats::rnorm(M)[d$id] + stats::rnorm(4 * M, 0, 0.001))
  for (cc in c("AR1", "CAR1", "Exc")) {
    expect_warning(
      f1 <- fastsimplexgee(y1 ~ 1, id = id, time = t, data = d, corr = cc),
      "upper limit"
    )
    expect_true(f1$alpha_boundary)
    expect_lt(f1$alpha, 1)
    expect_true(all(is.finite(f1$standard_errors)))
  }
})

test_that("a correlation structure without any within-cluster pair is reported", {
  d <- gee_alpha_sim(M = 40L, seed = 9L, sizes = c(1L, 1L))
  expect_warning(
    f <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "Exc"),
    "not estimable"
  )
  expect_identical(f$alpha, 0)
})

test_that("interior fits give no alpha warning", {
  d <- gee_alpha_sim(seed = 10L)
  d$v <- ave(d$t, d$id, FUN = seq_along)
  for (cc in c("Ind", "Exc", "AR1", "CAR1")) {
    d$tt <- if (cc == "CAR1") d$t else d$v
    expect_no_warning(
      f <- fastsimplexgee(y ~ x, id = id, time = tt, data = d, corr = cc)
    )
    expect_false(f$alpha_boundary)
  }
})

test_that("CAR1 matches dense inversion when gaps differ by many orders of magnitude", {
  set.seed(11)
  t <- c(0, 1e-6, 1, 1.5, 40)
  M <- 12L
  d <- data.frame(id = rep(seq_len(M), each = 5L), t = rep(t, M))
  d$x <- stats::rnorm(nrow(d))
  d$y <- rsimplex(nrow(d), stats::plogis(0.2 * d$x + stats::rnorm(M)[d$id]), 0.8)
  out <- simplex_gee_fit_cpp(
    start = c(0, 0.2, 0), y = d$y, X = cbind(1, d$x), Z = matrix(1, nrow(d), 1L),
    starts = as.integer(seq(0L, nrow(d), by = 5L)), time = d$t, corr_id = 4L,
    tol = 1e-10
  )
  expect_gt(out$alpha, 0)
  R <- exp(out$log_alpha * abs(outer(t, t, "-")))
  u <- drop(out$fitted_mu * (1 - out$fitted_mu))
  B <- cbind(1, d$x) * (u * sqrt(1 / (drop(out$fitted_phi) * u^3) + 3 / u))
  S <- Reduce(`+`, lapply(split(seq_len(nrow(d)), d$id), function(ix) {
    crossprod(B[ix, ], solve(R, B[ix, ], tol = 0))
  }))
  expect_equal(out$bread[1:2, 1:2], S, tolerance = 1e-5)
})

test_that("residuals and pseudo R-squared of weighted GEE fits include the weights", {
  d <- gee_alpha_sim(seed = 12L)
  fit <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "CAR1",
                        weights = w)
  raw <- fit
  raw$prior.weights <- NULL
  for (tp in c("pearson", "deviance", "stdPerr", "stdscor")) {
    expect_equal(residuals(fit, type = tp), residuals(raw, type = tp) * sqrt(d$w),
                 tolerance = 1e-12)
  }
  for (tp in c("response", "quantile", "adjvar")) {
    expect_equal(residuals(fit, type = tp), residuals(raw, type = tp))
  }
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_equal(plot(fit, which = 1, type = "pearson")$data$resid,
                 unname(residuals(fit, type = "pearson")))
  }
  expect_equal(sum(residuals(fit, type = "deviance")^2), deviance(fit, type = "scaled"),
               tolerance = 1e-10)
  cw <- stats::cov.wt(cbind(stats::qlogis(d$y), fit$linear.predictors$mean),
                      wt = d$w / sum(d$w), cor = TRUE)$cor[1L, 2L]
  expect_equal(fit$pseudo.r.squared, cw^2, tolerance = 1e-10)
})

test_that("the lag diagnostic averages the residual products with the pair weights", {
  d <- gee_alpha_sim(seed = 13L, gap = function(n) rep(1, n))
  fit <- fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = "AR1",
                        weights = w)
  P <- gee_alpha_pairs(fit, d, d$w)
  for (l in 1:3) {
    k <- P$lag == l
    expect_equal(fit$acf[[l]], sum((P$w * P$q)[k]) / sum(P$w[k]), tolerance = 1e-10)
    expect_equal(attr(fit$acf, "n_eff")[l], sum(P$w[k])^2 / sum(P$w[k]^2),
                 tolerance = 1e-10)
  }
})

test_that("code 0 is reported only when the mean estimating equation is solved", {
  # Strong subject effects make R_i nearly singular, so scoring steps are damped.
  n_ok <- 0L
  for (s in 1:30) {
    set.seed(s)
    M <- 30L
    n <- 15L
    d <- data.frame(id = rep(seq_len(M), each = n), t = rep(seq_len(n), M))
    d$x <- stats::rnorm(M * n)
    d$y <- rsimplex(M * n, stats::plogis(0.4 * d$x + stats::rnorm(M, 0, 1.5)[d$id]), 0.1)
    for (cc in c("Exc", "AR1")) {
      fit <- suppressWarnings(
        fastsimplexgee(y ~ x, id = id, time = t, data = d, corr = cc)
      )
      if (fit$convergence != 0L) next
      n_ok <- n_ok + 1L
      mu <- unname(fitted(fit))
      phi <- unname(fitted(fit, model = "dispersion"))
      u <- mu * (1 - mu)
      I <- 1 / (phi * u^3) + 3 / u
      r <- unname(residuals(fit, type = "stdscor"))
      R <- if (cc == "Exc") fit$alpha^(outer(1:n, 1:n, "!=")) else
        fit$alpha^abs(outer(1:n, 1:n, "-"))
      psi <- crossprod(cbind(1, d$x) * (u * sqrt(I)),
                       c(solve(R, matrix(r, n), tol = 0)))
      expect_lt(max(abs(solve(fit$bread[1:2, 1:2], psi))), 1e-5)
    }
  }
  expect_gt(n_ok, 25L)
})

test_that("columns estimable only from zero-weight rows are aliased", {
  d <- gee_alpha_sim(seed = 14L)
  d$g <- as.numeric(d$id <= 3)
  d$w[d$g == 1] <- 0
  expect_warning(
    fit <- fastsimplexgee(y ~ x + g | g, id = id, time = t, data = d,
                          corr = "Exc", weights = w),
    "rows with positive weight"
  )
  expect_true(is.na(coef(fit, model = "mean")[["g"]]))
  expect_true(is.na(coef(fit, model = "dispersion")[["g"]]))
  ref <- fastsimplexgee(y ~ x, id = id, time = t, data = d[d$w > 0, ],
                        corr = "Exc", weights = w)
  expect_equal(fit$coefficients$mean[1:2], ref$coefficients$mean, tolerance = 1e-9)
  expect_equal(fit$alpha, ref$alpha, tolerance = 1e-9)
  expect_equal(unname(vcov(fit)), unname(vcov(ref)), tolerance = 1e-8)
  expect_equal(fit$df.residual, ref$df.residual)
  expect_true(all(is.finite(fitted(fit))))
})
