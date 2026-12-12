# Correctness of fastsimplexgee() against an independent R implementation of
# the simplex GEE of Song, Qiu and Tan (2004, eqs. 4-6, H_i = I): explicit
# R_i(alpha) matrices, solve(), and alpha by a fine grid over all pairs.

# Simulate clustered simplex data with a Gaussian copula; rows of each cluster
# are kept in time order. `drop` removes a fraction of visits at random.
gee_ref_sim <- function(M = 30L, ni = 5L, rho = 0.5, seed = 1L,
                        irregular = FALSE, drop = 0) {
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
  dat <- data.frame(subject = factor(subject), visit = visit, x1 = x1,
                    z1 = z1, y = y)
  if (drop > 0) {
    keep <- stats::runif(N) > drop
    dat <- dat[keep, , drop = FALSE]
  }
  dat$w <- stats::runif(nrow(dat), 0.3, 2.5)
  dat
}

# Unit deviance and simplex log-density.
gee_ref_dev <- function(y, mu) (y - mu)^2 / (y * (1 - y) * mu^2 * (1 - mu)^2)
gee_ref_ldens <- function(y, mu, phi) {
  -0.5 * log(2 * pi * phi) - 1.5 * log(y * (1 - y)) - gee_ref_dev(y, mu) / (2 * phi)
}

# Working correlation matrix of one cluster.
gee_ref_R <- function(corr, a, t) {
  n <- length(t)
  switch(corr,
    Ind = diag(n),
    Exc = { R <- matrix(a, n, n); diag(R) <- 1; R },
    AR1 = a^abs(outer(t, t, "-")),
    CAR1 = a^abs(outer(t, t, "-"))
  )
}

# Marginal pieces for logit mean and log dispersion links; `cfac` multiplies
# the unit deviance in the dispersion estimating equation.
gee_ref_pieces <- function(th, y, X, Z, cfac) {
  p <- ncol(X)
  mu <- stats::plogis(drop(X %*% th[seq_len(p)]))
  u <- mu * (1 - mu)
  phi <- exp(drop(Z %*% th[-seq_len(p)]))
  s <- (y - mu) * (mu^2 - 2 * mu * y + y) / (y * (1 - y)) / phi / u^3
  I <- 1 / (phi * u^3) + 3 / u
  d <- gee_ref_dev(y, mu)
  list(mu = mu, phi = phi, r = s / sqrt(I), B = X * (u * sqrt(I)),
       I = I, dmu = u, sphi = -0.5 + 0.5 * cfac * d / phi)
}

# All within-cluster pairs (j < k) with products, time gaps and pair weights.
gee_ref_pairs <- function(r, id, t, w) {
  out <- NULL
  for (g in unique(id)) {
    ix <- which(id == g)
    if (length(ix) < 2L) next
    cmb <- utils::combn(length(ix), 2L)
    j <- ix[cmb[1L, ]]
    k <- ix[cmb[2L, ]]
    out <- rbind(out, cbind(rr = r[j] * r[k], dt = abs(t[j] - t[k]),
                            wp = sqrt(w[j] * w[k])))
  }
  out
}

# alpha from eq. (5) with H_i = I: least squares over all pairs. Exc gives the
# mean product; AR1 and CAR1 use a grid in alpha, then the root of the derivative.
gee_ref_alpha <- function(corr, r, id, t, w) {
  if (corr == "Ind") return(0)
  P <- gee_ref_pairs(r, id, t, w)
  q <- P[, "rr"]
  dt <- P[, "dt"]
  wp <- P[, "wp"]
  if (corr == "Exc") return(sum(wp * q) / sum(wp))
  grid <- seq(if (corr == "AR1") -0.999 else 0.001, 0.999, by = 0.002)
  val <- vapply(grid, function(a) sum(wp * (q - a^dt)^2), numeric(1L))
  a0 <- grid[which.min(val)]
  gfun <- function(a) -2 * sum(wp * (q - a^dt) * dt * a^(dt - 1))
  stats::uniroot(gfun, c(a0 - 0.002, a0 + 0.002), tol = 1e-15)$root
}

# Cluster estimating functions U_i (rows) at fixed alpha.
gee_ref_U <- function(th, a, corr, y, X, Z, id, t, w, cfac) {
  pc <- gee_ref_pieces(th, y, X, Z, cfac)
  do.call(rbind, lapply(unique(id), function(g) {
    ix <- which(id == g)
    Ri <- solve(gee_ref_R(corr, a, t[ix]))
    sw <- sqrt(w[ix])
    c(crossprod(pc$B[ix, , drop = FALSE] * sw, Ri %*% (pc$r[ix] * sw)),
      crossprod(Z[ix, , drop = FALSE], w[ix] * pc$sphi[ix]))
  }))
}

# Full reference fit: alternating Fisher scoring with expected bread.
gee_ref_fit <- function(y, X, Z, id, t, w, corr, th0) {
  p <- ncol(X)
  q <- ncol(Z)
  N <- length(y)
  const_disp <- q == 1L && all(Z[, 1L] == Z[1L, 1L])
  cfac <- if (const_disp) N / (N - p) else 1
  bread_bb <- function(pc, a) {
    Reduce(`+`, lapply(unique(id), function(g) {
      ix <- which(id == g)
      Bi <- pc$B[ix, , drop = FALSE] * sqrt(w[ix])
      crossprod(Bi, solve(gee_ref_R(corr, a, t[ix]), Bi))
    }))
  }
  th <- th0
  for (it in seq_len(300L)) {
    pc <- gee_ref_pieces(th, y, X, Z, cfac)
    a <- gee_ref_alpha(corr, pc$r, id, t, w)
    ps <- colSums(gee_ref_U(th, a, corr, y, X, Z, id, t, w, cfac))
    Sgg <- crossprod(Z * (0.5 * w), Z)
    step <- c(solve(bread_bb(pc, a), ps[seq_len(p)]), solve(Sgg, ps[-seq_len(p)]))
    th <- th + step
    if (max(abs(step)) < 1e-13) break
  }
  pc <- gee_ref_pieces(th, y, X, Z, cfac)
  a <- gee_ref_alpha(corr, pc$r, id, t, w)
  S <- matrix(0, p + q, p + q)
  S[seq_len(p), seq_len(p)] <- bread_bb(pc, a)
  S[-seq_len(p), -seq_len(p)] <- crossprod(Z * (0.5 * w), Z)
  U <- gee_ref_U(th, a, corr, y, X, Z, id, t, w, cfac)
  Si <- solve(S)
  V <- Si %*% crossprod(U) %*% Si
  Iind <- S
  Iind[seq_len(p), seq_len(p)] <- crossprod(X * (w * pc$dmu^2 * pc$I), X)
  ll <- sum(w * gee_ref_ldens(y, pc$mu, pc$phi))
  list(th = th, alpha = a, V = V, Vnaive = Si,
       QIC = -2 * ll + 2 * sum(diag(Iind %*% V)), QICu = -2 * ll + 2 * (p + q))
}

# Compare one fastsimplexgee() fit with the reference on ordered data.
gee_ref_compare <- function(dat, formula, corr, disp_formula, tol = 1e-8) {
  dat <- dat[order(dat$subject, dat$visit), ]
  fit <- fastsimplexgee(formula, id = subject, time = visit, data = dat,
                        corr = corr, weights = w, tol = 1e-11, maxit = 400L)
  X <- stats::model.matrix(~ x1, dat)
  Z <- stats::model.matrix(disp_formula, dat)
  ref <- gee_ref_fit(dat$y, X, Z, as.integer(dat$subject), dat$visit, dat$w,
                     corr, th0 = unname(fit$par) + 0.05)
  expect_equal(fit$convergence, 0L)
  expect_equal(unname(fit$par), unname(ref$th), tolerance = 1e-8)
  expect_equal(fit$alpha, ref$alpha, tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(vcov(fit)))), sqrt(diag(ref$V)), tolerance = tol)
  expect_equal(unname(sqrt(diag(vcov(fit, type = "naive")))),
               sqrt(diag(ref$Vnaive)), tolerance = tol)
  expect_equal(fit$QIC, ref$QIC, tolerance = 1e-8)
  expect_equal(fit$QICu, ref$QICu, tolerance = 1e-8)
  invisible(list(fit = fit, ref = ref))
}

test_that("weighted Exc GEE matches the independent reference (submodel and constant dispersion)", {
  dat <- gee_ref_sim(M = 25L, ni = 5L, rho = 0.5, seed = 11L, drop = 0.2)
  gee_ref_compare(dat, y ~ x1 | z1, "Exc", ~ z1)
  gee_ref_compare(dat, y ~ x1, "Exc", ~ 1)
})

test_that("weighted AR1 GEE with missing visits matches the reference using time lags", {
  dat <- gee_ref_sim(M = 30L, ni = 6L, rho = 0.6, seed = 12L, drop = 0.2)
  gee_ref_compare(dat, y ~ x1 | z1, "AR1", ~ z1)
  gee_ref_compare(dat, y ~ x1, "AR1", ~ 1)
})

test_that("weighted CAR1 GEE matches the reference, and alpha is a stationary point", {
  dat <- gee_ref_sim(M = 25L, ni = 5L, rho = 0.6, seed = 13L, irregular = TRUE,
                     drop = 0.2)
  res <- gee_ref_compare(dat, y ~ x1 | z1, "CAR1", ~ z1)
  gee_ref_compare(dat, y ~ x1, "CAR1", ~ 1)

  # The CAR1 alpha solves d/da sum w (r_j r_k - a^dt)^2 = 0; the
  # analytic derivative used by the reference is checked with numDeriv.
  skip_if_not_installed("numDeriv")
  dat <- dat[order(dat$subject, dat$visit), ]
  fit <- res$fit
  r <- gee_ref_pieces(unname(fit$par), dat$y, stats::model.matrix(~ x1, dat),
                      stats::model.matrix(~ z1, dat), 1)$r
  P <- gee_ref_pairs(r, as.integer(dat$subject), dat$visit, dat$w)
  obj <- function(a) sum(P[, "wp"] * (P[, "rr"] - a^P[, "dt"])^2)
  gfun <- function(a) {
    -2 * sum(P[, "wp"] * (P[, "rr"] - a^P[, "dt"]) * P[, "dt"] *
               a^(P[, "dt"] - 1))
  }
  expect_equal(numDeriv::grad(obj, 0.4), gfun(0.4), tolerance = 1e-8)
  expect_lt(abs(numDeriv::grad(obj, fit$alpha)), 1e-7 * (1 + obj(fit$alpha)))
})

test_that("GEE solves the independence equations with the cloglog and neglog links", {
  make_set <- function(seed) {
    set.seed(seed)
    M <- sample(c(20, 40, 100), 1)
    n <- sample(c(3, 5, 8, 12), 1)
    N <- M * n
    structure <- sample(c("Exc", "AR1"), 1)
    rho <- sample(c(0, 0.3, 0.6, 0.85), 1)
    phi0 <- sample(c(0.5, 2, 6), 1)
    link <- sample(c("logit", "logit", "probit", "cloglog", "neglog"), 1)
    d <- data.frame(id = rep(1:M, each = n), t = rep(1:n, M), x = rnorm(N),
                    g = rep(rbinom(M, 1, 0.5), each = n), z = rnorm(N))
    varying <- sample(0:1, 1)
    mu <- simplex_linkinv(0.2 + 0.5 * d$x - 0.4 * d$g, link)
    phi <- phi0 * exp(varying * 0.4 * d$z)
    R <- if (structure == "Exc") matrix(rho, n, n) + diag(1 - rho, n)
         else rho^abs(outer(1:n, 1:n, "-"))
    U <- pnorm(as.vector(t(matrix(rnorm(N), M) %*% chol(R))))
    d$y <- pmin(pmax(qsimplex(U, mu, phi), 1e-8), 1 - 1e-8)
    list(d = d, link = link,
         formula = if (varying) y ~ x + g | z else y ~ x + g)
  }
  for (seed in c(1502, 1508)) {
    s <- make_set(seed)
    expect_true(s$link %in% c("cloglog", "neglog"))
    ml <- fastsimplexreg(s$formula, data = s$d, link = s$link)
    gee <- fastsimplexgee(s$formula, id = id, time = t, data = s$d,
                          link = s$link, corr = "Ind")
    expect_identical(gee$convergence, 0L)
    # A constant dispersion uses N - p, so only the mean blocks must agree.
    expect_equal(gee$coefficients$mean, ml$coefficients$mean, tolerance = 1e-5)
  }
})

test_that("GEE fits do not depend on the units of the covariates", {
  set.seed(77)
  d <- data.frame(id = rep(1:40, each = 5), t = rep(1:5, 40),
                  x = rnorm(200), z = rnorm(200))
  b <- rep(rnorm(40, sd = 0.4), each = 5)
  d$y <- rsimplex(200, plogis(0.2 + 0.5 * d$x + b), exp(0.3 * d$z))
  for (corr in c("Ind", "Exc", "AR1", "CAR1")) {
    f0 <- fastsimplexgee(y ~ x | z, id = id, time = t, data = d, corr = corr)
    for (s in c(1e-8, 1e8)) {
      ds <- transform(d, x = x * s, z = z / s)
      f1 <- fastsimplexgee(y ~ x | z, id = id, time = t, data = ds, corr = corr)
      u <- c(1, s, 1, 1 / s)
      expect_identical(f1$convergence, 0L)
      expect_equal(f1$par * u, f0$par, tolerance = 1e-7)
      expect_equal(f1$standard_errors * u, f0$standard_errors, tolerance = 1e-7)
      expect_equal(f1$vcov_naive * outer(u, u), f0$vcov_naive, tolerance = 1e-7)
      expect_equal(f1$bread / outer(u, u), f0$bread, tolerance = 1e-7)
      expect_equal(f1$meat / outer(u, u), f0$meat, tolerance = 1e-5)
      expect_equal(f1$alpha, f0$alpha, tolerance = 1e-7)
      expect_equal(c(f1$QIC, f1$QICu), c(f0$QIC, f0$QICu), tolerance = 1e-7)
      # A start in the user's units gives the same solution.
      f2 <- fastsimplexgee(y ~ x | z, id = id, time = t, data = ds, corr = corr,
                           start = f0$par / u * 0.9)
      expect_equal(f2$par, f1$par, tolerance = 1e-6)
    }
  }
})
