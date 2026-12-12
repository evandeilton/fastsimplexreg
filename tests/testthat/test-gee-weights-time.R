# fastsimplexgee(): zero and rescaled weights, time-based AR(1) lags, tied
# times, dispersion moment estimator, CAR1 precision, numerical fallbacks and
# the lag autocorrelation diagnostic.

# Clustered simplex data with Gaussian-copula AR(1) dependence in time units.
gee_wt_sim <- function(M = 40L, ni = 5L, rho = 0.6, seed = 21L,
                       irregular = FALSE) {
  set.seed(seed)
  subject <- rep(seq_len(M), each = ni)
  visit <- if (irregular) {
    as.numeric(t(cbind(0, t(apply(
      matrix(stats::rexp(M * (ni - 1L), 1.2) + 0.3, M), 1L, cumsum
    )))))
  } else {
    rep(seq_len(ni), M)
  }
  N <- M * ni
  x1 <- stats::rnorm(N)
  z1 <- stats::rnorm(N)
  mu <- stats::plogis(0.2 + 0.6 * x1)
  phi <- exp(-0.3 + 0.3 * z1)
  y <- numeric(N)
  for (m in seq_len(M)) {
    ix <- which(subject == m)
    R <- rho^abs(outer(visit[ix], visit[ix], "-"))
    u <- stats::pnorm(as.numeric(t(chol(R)) %*% stats::rnorm(ni)))
    y[ix] <- qsimplex(pmin(pmax(u, 1e-7), 1 - 1e-7), mu = mu[ix], phi = phi[ix])
  }
  data.frame(subject = factor(subject), visit = visit, x1 = x1, z1 = z1,
             y = y, w = stats::runif(N, 0.5, 2))
}

test_that("zero weights are equivalent to deleting the observations", {
  dat <- gee_wt_sim(seed = 22L)
  set.seed(5)
  zero <- sample(nrow(dat), 40L)
  dat$w0 <- dat$w
  dat$w0[zero] <- 0
  # Make one whole cluster zero-weighted as well.
  dat$w0[dat$subject == "3"] <- 0
  dat_del <- dat[dat$w0 > 0, ]
  for (cc in c("Exc", "AR1")) {
    f0 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit, data = dat,
                         corr = cc, weights = w0)
    fd <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit, data = dat_del,
                         corr = cc, weights = w0)
    expect_equal(unname(f0$par), unname(fd$par), tolerance = 1e-9)
    expect_equal(f0$alpha, fd$alpha, tolerance = 1e-9)
    expect_equal(unname(vcov(f0)), unname(vcov(fd)), tolerance = 1e-8)
    expect_equal(f0$QIC, fd$QIC, tolerance = 1e-9)
    expect_equal(nobs(f0), nrow(dat_del))
    expect_equal(f0$df.residual, fd$df.residual)
    expect_equal(f0$ngrps, fd$ngrps)
    # Zero-weight rows still receive fitted values.
    expect_length(fitted(f0), nrow(dat))
    expect_true(all(is.finite(fitted(f0))))
  }
})

test_that("alpha, estimates and robust covariance are invariant to rescaling the weights", {
  dat <- gee_wt_sim(seed = 23L)
  dat_irr <- gee_wt_sim(seed = 24L, irregular = TRUE)
  for (cc in c("Exc", "AR1", "CAR1")) {
    d <- if (cc == "CAR1") dat_irr else dat
    N <- nrow(d)
    fits <- lapply(c(1, 0.1, 1 / N, 10), function(cst) {
      d$wc <- d$w * cst
      fastsimplexgee(y ~ x1 | z1, id = subject, time = visit, data = d,
                     corr = cc, weights = wc, tol = 1e-10)
    })
    for (k in 2:4) {
      expect_equal(fits[[k]]$alpha, fits[[1]]$alpha, tolerance = 1e-8)
      expect_equal(unname(fits[[k]]$par), unname(fits[[1]]$par), tolerance = 1e-8)
      expect_equal(unname(vcov(fits[[k]])), unname(vcov(fits[[1]])),
                   tolerance = 1e-7)
    }
  }
})

test_that("AR1 uses time lags: missing visits are not treated as lag 1", {
  dat <- gee_wt_sim(M = 60L, ni = 6L, rho = 0.6, seed = 25L)
  set.seed(9)
  dat_miss <- dat[stats::runif(nrow(dat)) > 0.25, ]
  fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat_miss,
                        corr = "AR1")
  # alpha minimizes sum (r_j r_k - alpha^lag)^2 over all pairs, with lags in
  # time units.
  dat_miss <- dat_miss[order(dat_miss$subject, dat_miss$visit), ]
  mu <- fitted(fit)[rownames(dat_miss)]
  phi <- fitted(fit, model = "dispersion")[rownames(dat_miss)]
  y <- dat_miss$y
  u <- mu * (1 - mu)
  s <- (y - mu) * (mu^2 - 2 * mu * y + y) / (y * (1 - y)) / phi / u^3
  r <- s / sqrt(1 / (phi * u^3) + 3 / u)
  pr <- do.call(rbind, lapply(split(seq_along(r), dat_miss$subject), function(ix) {
    if (length(ix) < 2L) return(NULL)
    jk <- utils::combn(ix, 2L)
    cbind(r[jk[1L, ]] * r[jk[2L, ]], dat_miss$visit[jk[2L, ]] - dat_miss$visit[jk[1L, ]])
  }))
  alpha_ls <- stats::optimize(function(a) sum((pr[, 1L] - a^pr[, 2L])^2),
                              c(-1, 1), tol = 1e-12)$minimum
  expect_equal(fit$alpha, alpha_ls, tolerance = 1e-6)

  # Without `time`, AR1 uses consecutive positions.
  fit_pos <- fastsimplexgee(y ~ x1, id = subject, data = dat_miss, corr = "AR1")
  expect_false(isTRUE(all.equal(fit_pos$alpha, fit$alpha)))
})

test_that("AR1 rejects non-integer and tied times; CAR1 rejects ties", {
  dat <- gee_wt_sim(M = 20L, ni = 4L, seed = 26L)
  dat$t_half <- dat$visit + 0.5 * (dat$visit %% 2)
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, time = t_half, data = dat, corr = "AR1"),
    "integer"
  )
  dat$t_tie <- dat$visit
  dat$t_tie[dat$subject == "2" & dat$visit == 2] <- 1
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, time = t_tie, data = dat, corr = "AR1"),
    "Tied"
  )
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, time = t_tie, data = dat, corr = "CAR1"),
    "Tied"
  )
  # Exchangeable and independence do not use time and accept ties.
  expect_s3_class(
    fastsimplexgee(y ~ x1, id = subject, time = t_tie, data = dat, corr = "Exc"),
    "simplex_gee"
  )
})

test_that("constant dispersion uses the moment estimator sum(d) / (N - p)", {
  dat <- gee_wt_sim(seed = 27L)
  for (cc in c("Ind", "AR1")) {
    fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                          corr = cc)
    mu <- fitted(fit)
    d <- (dat$y - mu)^2 / (dat$y * (1 - dat$y) * mu^2 * (1 - mu)^2)
    expect_equal(unname(exp(coef(fit, model = "dispersion"))),
                 sum(d) / (nrow(dat) - 2), tolerance = 1e-9)
    # Weighted version: weighted mean deviance times N / (N - p).
    fit_w <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                            corr = cc, weights = w)
    mu <- fitted(fit_w)
    d <- (dat$y - mu)^2 / (dat$y * (1 - dat$y) * mu^2 * (1 - mu)^2)
    expect_equal(unname(exp(coef(fit_w, model = "dispersion"))),
                 sum(dat$w * d) / sum(dat$w) * nrow(dat) / (nrow(dat) - 2),
                 tolerance = 1e-9)
  }
  # With a dispersion submodel the Song, Qiu and Tan (2004) equation
  # sum z (d - sigma^2) / sigma^2 = 0 holds at the estimate (log link).
  fit <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit, data = dat,
                        corr = "AR1", tol = 1e-10)
  mu <- fitted(fit)
  s2 <- fitted(fit, model = "dispersion")
  d <- (dat$y - mu)^2 / (dat$y * (1 - dat$y) * mu^2 * (1 - mu)^2)
  expect_lt(max(abs(crossprod(cbind(1, dat$z1), (d - s2) / s2))), 1e-7)
})

test_that("CAR1 converges with a tolerance below the golden-section resolution", {
  dat <- gee_wt_sim(M = 50L, ni = 5L, seed = 28L, irregular = TRUE)
  fit <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit, data = dat,
                        corr = "CAR1", tol = 1e-10)
  expect_equal(fit$convergence, 0L)
})

test_that("coincident CAR1 times and a singular covariance are reported", {
  dat <- gee_wt_sim(M = 20L, ni = 4L, seed = 29L, irregular = TRUE)
  # Two distinct but numerically coincident times in one cluster.
  ix <- which(dat$subject == "1")
  dat$visit[ix[2L]] <- dat$visit[ix[1L]] + 1e-14
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                   corr = "CAR1"),
    "Tied"
  )
  # A singular sensitivity matrix yields a flagged pseudo-inverse covariance.
  dat2 <- gee_wt_sim(M = 20L, ni = 3L, seed = 30L)
  X <- cbind(1, dat2$x1, dat2$x1)
  Z <- matrix(1, nrow(dat2), 1L)
  out <- suppressWarnings(fastsimplexreg:::simplex_gee_fit_cpp(
    start = c(0, 0.3, 0.3, 0), y = dat2$y, X = X, Z = Z,
    starts = as.integer(seq(0L, nrow(dat2), by = 3L)),
    time = dat2$visit, corr_id = 2L, maxit = 5L
  ))
  expect_true(isTRUE(out$vcov_pseudo))
})

test_that("lag autocorrelation diagnostic uses time lags and lag-specific pair counts", {
  dat <- gee_wt_sim(M = 40L, ni = 6L, seed = 31L)
  set.seed(3)
  dat <- dat[stats::runif(nrow(dat)) > 0.2, ]
  fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                        corr = "AR1")
  dat <- dat[order(dat$subject, dat$visit), ]
  r <- residuals(fit, type = "stdscor")[rownames(dat)]
  n_pairs <- attr(fit$acf, "n_pairs")
  expect_false(is.null(n_pairs))
  for (lag in 1:3) {
    pr <- NULL
    for (g in unique(dat$subject)) {
      ix <- which(dat$subject == g)
      dt <- outer(dat$visit[ix], dat$visit[ix], "-")
      jk <- which(dt == lag, arr.ind = TRUE)
      pr <- c(pr, r[ix][jk[, 1L]] * r[ix][jk[, 2L]])
    }
    expect_equal(n_pairs[[lag]], length(pr))
    expect_equal(unname(fit$acf[[lag]]), mean(pr), tolerance = 1e-10)
  }
  # CAR1: lags are time gaps and the working curve is alpha^gap.
  dat_irr <- gee_wt_sim(M = 40L, ni = 5L, seed = 32L, irregular = TRUE)
  fit_c <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat_irr,
                          corr = "CAR1")
  gaps <- attr(fit_c$acf, "lag")
  expect_true(all(gaps > 0) && !is.unsorted(gaps))
  expect_equal(sum(attr(fit_c$acf, "n_pairs")), 40L * choose(5L, 2L))
  pd <- fastsimplexreg:::.simplex_gee_corr_data(fit_c)
  expect_equal(pd$working, fit_c$alpha^gaps)
  expect_equal(pd$band, stats::qnorm(0.975) / sqrt(attr(fit_c$acf, "n_pairs")))

  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (cc in c("Ind", "Exc", "AR1", "CAR1")) {
    for (nv in c(2L, 5L)) {
      d <- dat_irr[ave(dat_irr$visit, dat_irr$subject, FUN = rank) <= nv, ]
      if (cc == "AR1") d$visit <- ave(d$visit, d$subject, FUN = rank)
      f <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = d, corr = cc)
      expect_no_warning(expect_no_message(p <- plot(f, which = 5L)))
      expect_s3_class(p, "ggplot")
    }
  }
})

test_that("methods agree on rows when some weights are zero", {
  dat <- gee_wt_sim(M = 20L, ni = 4L, seed = 33L)
  dat$w[c(2L, 9L)] <- 0
  fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                        corr = "Exc", weights = w)
  expect_equal(nobs(fit), 78L)
  expect_equal(dim(model.matrix(fit, model = "dispersion")), c(80L, 1L))
  expect_length(residuals(fit), 80L)
  expect_length(weights(fit), 80L)
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, data = dat,
                   weights = as.numeric(dat$subject == "1")),
    "positive weight"
  )
})
