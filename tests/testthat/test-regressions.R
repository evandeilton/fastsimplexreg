# Tests covering distribution stability, fast-path recycling, residual tail
# symmetry, aliased matrix names, formula scoping and predvars, subset/NA/offset
# handling, prediction contracts, confint/simulate/print/plot edge cases.

# ---------------------------------------------------------------------------
# 1. Distribution stability, validation, fast-paths & named vectors
# ---------------------------------------------------------------------------

test_that("rsimplex() is numerically stable under extreme dispersion", {
  for (phi_val in c(1e8, 1e10, 1e16)) {
    set.seed(801)
    x <- rsimplex(4000L, 0.5, phi_val)
    expect_length(x, 4000L)
    expect_true(all(is.finite(x)))
    expect_true(all(x > 0 & x < 1))
    expect_identical(sum(x <= 1e-300), 0L)

    # Symmetry around mu = 0.5 and PIT uniformity via psimplex()
    expect_equal(mean(x > 0.5), 0.5, tolerance = 0.03)
    u <- psimplex(x, 0.5, phi_val)
    expect_equal(unname(stats::quantile(u, c(0.1, 0.25, 0.5, 0.75))),
                 c(0.1, 0.25, 0.5, 0.75), tolerance = 0.03)
    expect_equal(unname(stats::quantile(x, c(0.25, 0.75))),
                 qsimplex(c(0.25, 0.75), 0.5, phi_val), tolerance = 1e-3)
    if (phi_val <= 1e10) {
      ks <- stats::ks.test(x, function(q) psimplex(q, 0.5, phi_val))
      expect_gt(ks$p.value, 1e-3)
    }
  }

  expect_error(rsimplex(Inf, 0.5, 1), "non-negative|finite|integer")
})

test_that("dsimplex, psimplex and qsimplex fast-paths handle scalar, equal, recycled, named and parallel inputs", {
  set.seed(802)
  n <- 10000L
  x <- runif(n, 0.02, 0.98)
  mu_v <- runif(n, 0.1, 0.9)
  phi_v <- exp(runif(n, -1.5, 1.5))

  # Scalar (n, 1, 1)
  expect_identical(dsimplex(x, 0.4, 1.2, n_threads = 2L),
                   dsimplex(x, 0.4, 1.2, n_threads = 1L))
  expect_identical(psimplex(x, 0.4, 1.2, n_threads = 2L),
                   psimplex(x, 0.4, 1.2, n_threads = 1L))
  expect_identical(qsimplex(x, 0.4, 1.2, n_threads = 2L),
                   qsimplex(x, 0.4, 1.2, n_threads = 1L))

  # Equal-length (n, n, n)
  expect_identical(dsimplex(x, mu_v, phi_v, n_threads = 2L),
                   dsimplex(x, mu_v, phi_v, n_threads = 1L))
  expect_identical(psimplex(x, mu_v, phi_v, n_threads = 2L),
                   psimplex(x, mu_v, phi_v, n_threads = 1L))
  expect_identical(qsimplex(x, mu_v, phi_v, n_threads = 2L),
                   qsimplex(x, mu_v, phi_v, n_threads = 1L))

  # Recycled lengths (e.g., length 6, 3, 2)
  xr <- c(0.1, 0.25, 0.4, 0.6, 0.75, 0.9)
  mr <- c(0.3, 0.5, 0.7)
  pr <- c(0.8, 1.5)
  expect_equal(dsimplex(xr, mr, pr, n_threads = 1L),
               dsimplex(xr, rep(mr, 2L), rep(pr, 3L), n_threads = 1L),
               tolerance = 1e-15)
  expect_equal(psimplex(xr, mr, pr, n_threads = 1L),
               psimplex(xr, rep(mr, 2L), rep(pr, 3L), n_threads = 1L),
               tolerance = 1e-15)
  expect_equal(qsimplex(xr, mr, pr, n_threads = 1L),
               qsimplex(xr, rep(mr, 2L), rep(pr, 3L), n_threads = 1L),
               tolerance = 1e-15)

  # Named double vectors match unnamed values
  xn <- stats::setNames(xr, letters[1:6])
  mn <- stats::setNames(rep(mr, 2L), LETTERS[1:6])
  pn <- stats::setNames(rep(pr, 3L), paste0("p", 1:6))
  expect_equal(unname(dsimplex(xn, mn, pn)), dsimplex(xr, rep(mr, 2L), rep(pr, 3L)))
  expect_equal(unname(psimplex(xn, mn, pn)), psimplex(xr, rep(mr, 2L), rep(pr, 3L)))
  expect_equal(unname(qsimplex(xn, mn, pn)), qsimplex(xr, rep(mr, 2L), rep(pr, 3L)))
})


# ---------------------------------------------------------------------------
# 2. Upper-tail quantile residual symmetry & extreme outlier finiteness
# ---------------------------------------------------------------------------

test_that("quantile residuals are symmetric in upper/lower tails and stay finite on extreme outliers", {
  ns <- getNamespace("fastsimplexreg")
  r_hi <- ns$simplex_residuals_cpp(0.85, 0.5, 0.01, type_id = 1L, n_threads = 1L)
  r_lo <- ns$simplex_residuals_cpp(0.15, 0.5, 0.01, type_id = 1L, n_threads = 1L)
  expect_true(is.finite(r_hi) && is.finite(r_lo))
  expect_equal(r_hi, -r_lo, tolerance = 1e-10)
  expect_equal(r_hi, 39.20784, tolerance = 1e-4)

  # Extreme fitted outlier stays finite across residuals(), summary() and plot()
  set.seed(803)
  n <- 120L
  dat <- data.frame(x1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 0.05)
  dat$y[1L] <- 0.9999
  fit <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
  rq <- residuals(fit, type = "quantile")
  expect_true(all(is.finite(rq)))
  expect_true(all(is.finite(summary(fit)$residuals)))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_silent(plot(fit, which = 1:2, type = "quantile"))
  }
})


# ---------------------------------------------------------------------------
# 3. Aliased fit dimnames and lmtest::coeftest() compatibility
# ---------------------------------------------------------------------------

test_that("aliased fits have clean dimnames without NA and work with lmtest::coeftest", {
  set.seed(804)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), x3 = rnorm(n), z1 = rnorm(n))
  dat$x2 <- 3 * dat$x1
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1 - 0.3 * dat$x3, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))

  expect_warning(
    fit <- fastsimplexreg(y ~ x1 + x2 + x3 | z1, data = dat, n_threads = 1L),
    "rank deficient"
  )
  expected_names <- c("(Intercept)", "x1", "x3", "(phi)_(Intercept)", "(phi)_z1")
  expect_false(anyNA(unlist(dimnames(vcov(fit)))))
  expect_false(anyNA(unlist(dimnames(fit$hessian))))
  expect_identical(rownames(vcov(fit)), expected_names)
  expect_identical(colnames(vcov(fit)), expected_names)
  expect_identical(rownames(fit$hessian), expected_names)
  expect_identical(colnames(fit$hessian), expected_names)

  if (requireNamespace("lmtest", quietly = TRUE)) {
    ct <- lmtest::coeftest(fit)
    s <- summary(fit)
    s_tab <- rbind(s$coefficients$mean, s$coefficients$dispersion)
    s_est <- s_tab[!is.na(s_tab[, "Estimate"]), , drop = FALSE]
    expect_equal(unname(ct[, "Estimate"]), unname(s_est[, "Estimate"]), tolerance = 1e-10)
    expect_equal(unname(ct[, "Std. Error"]), unname(s_est[, "Std. Error"]), tolerance = 1e-10)
    stat_col <- intersect(c("z value", "t value"), colnames(ct))[1L]
    expect_equal(unname(ct[, stat_col]), unname(s_est[, "z value"]), tolerance = 1e-10)
  }
})


# ---------------------------------------------------------------------------
# 4. Formula scoping, predvars (poly, scale, splines::ns), constants & offsets
# ---------------------------------------------------------------------------

test_that("data-dependent bases (poly, scale, splines::ns) preserve predvars in fixed and mixed prediction", {
  skip_if_not_installed("splines")
  set.seed(805)
  n <- 200L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.4 * dat$x1 - 0.15 * dat$x1^2, "logit"),
                    exp(-0.4 + 0.25 * dat$z1))

  formulas <- list(
    y ~ poly(x1, 2) | z1,
    y ~ scale(x1) | z1,
    y ~ splines::ns(x1, df = 3) | z1
  )
  for (fml in formulas) {
    fit <- fastsimplexreg(fml, data = dat, n_threads = 1L, inference = FALSE)
    expect_equal(predict(fit, newdata = dat[1:5, ]), predict(fit)[1:5], tolerance = 1e-10)
    expect_equal(predict(fit, newdata = dat[1L, , drop = FALSE]), predict(fit)[1L], tolerance = 1e-10)
  }

  # Same bases in mixed models
  set.seed(806)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(nm), z1 = rnorm(nm))
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.4 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"),
                   exp(-0.3 + 0.2 * dm$z1))
  for (fml in formulas) {
    mfit <- fastsimplexregmixed(fml, random = ~ 1 | g, data = dm,
                                nAGQ = 5L, n_threads = 1L, inference = FALSE)
    expect_equal(predict(mfit, newdata = dm[1:5, ]), predict(mfit)[1:5], tolerance = 1e-10)
    expect_equal(predict(mfit, newdata = dm[1L, , drop = FALSE]), predict(mfit)[1L], tolerance = 1e-10)
  }
})

test_that("constants and external offsets work in predict() on newdata", {
  set.seed(807)
  n <- 180L
  dat <- data.frame(x1 = runif(n, -1, 1), z1 = rnorm(n))
  ext_off <- rep(0.2, n)
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * sin(pi * dat$x1) + ext_off, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))

  fit_const <- fastsimplexreg(y ~ sin(pi * x1) | z1, data = dat, n_threads = 1L, inference = FALSE)
  expect_equal(predict(fit_const, newdata = dat[1:6, ]), predict(fit_const)[1:6], tolerance = 1e-10)

  # External offset expression evaluated via formula environment in fit and predict()
  ext_scale <- 0.25
  fit_off <- fastsimplexreg(y ~ x1 + offset(ext_scale * x1) | z1, data = dat,
                            n_threads = 1L, inference = FALSE)
  expect_equal(predict(fit_off, newdata = dat[1:6, ]), predict(fit_off)[1:6], tolerance = 1e-10)

  # External offset vector of matching length in formula environment
  ext_vec <- rep(0.2, n)
  fit_off_vec <- fastsimplexreg(y ~ x1 + offset(ext_vec) | z1, data = dat,
                                n_threads = 1L, inference = FALSE)
  expect_equal(predict(fit_off_vec, newdata = dat), predict(fit_off_vec), tolerance = 1e-10)
})


# ---------------------------------------------------------------------------
# 5. subset, na.pass, zero-intercept, list data and large-offset start
# ---------------------------------------------------------------------------

test_that("subset edge cases, external covariates/offsets, y ~ 0 | z1 and list data work cleanly", {
  set.seed(808)
  n <- 200L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  ext_x <- rnorm(n)
  ext_o <- rnorm(n, 0, 0.2)
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1 + 0.3 * ext_x + ext_o, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))

  keep <- seq_len(120L)
  f_sub <- fastsimplexreg(y ~ x1 + ext_x + offset(ext_o) | z1, data = dat,
                          subset = keep, n_threads = 1L, inference = FALSE)
  dat_sub <- dat[keep, ]
  dat_sub$ext_x <- ext_x[keep]
  dat_sub$ext_o <- ext_o[keep]
  f_ref <- fastsimplexreg(y ~ x1 + ext_x + offset(ext_o) | z1, data = dat_sub,
                          n_threads = 1L, inference = FALSE)
  expect_equal(f_sub$par, f_ref$par, tolerance = 1e-10)

  # NA in integer subset is dropped
  idx_na <- c(1:80, NA_integer_, 81:100)
  f_idxna <- fastsimplexreg(y ~ x1 | z1, data = dat, subset = idx_na,
                            n_threads = 1L, inference = FALSE)
  expect_identical(nobs(f_idxna), 100L)

  # Empty subset errors cleanly
  expect_error(
    fastsimplexreg(y ~ x1 | z1, data = dat, subset = rep(FALSE, n), n_threads = 1L),
    "0 \\(non-NA\\) cases"
  )

  # y ~ 0 | z1 (no mean design columns) errors cleanly
  expect_error(
    fastsimplexreg(y ~ 0 | z1, data = dat, n_threads = 1L),
    "at least one column|mean design"
  )

  # Plain list data is coerced to data.frame
  lst <- as.list(dat)
  f_lst <- fastsimplexreg(y ~ x1 | z1, data = lst, n_threads = 1L, inference = FALSE)
  expect_s3_class(f_lst, "simplex_fast")
  expect_identical(nobs(f_lst), n)
})

test_that("na.action = na.pass raises a clean error on both fixed and mixed fits", {
  set.seed(809)
  n <- 80L
  dat <- data.frame(g = factor(rep(1:10, each = 8L)), x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"), 1)
  dat$x1[3L] <- NA_real_

  expect_error(
    fastsimplexreg(y ~ x1 | z1, data = dat, na.action = stats::na.pass, n_threads = 1L),
    "Missing values"
  )
  expect_error(
    fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
                        na.action = stats::na.pass, nAGQ = 5L, n_threads = 1L),
    "Missing values"
  )
})

test_that("starting values handle large offsets and converge cleanly", {
  set.seed(810)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), off = rep(25, n))
  # True linear predictor is (-25 + 0.5 * x1) + 25 = 0.5 * x1
  dat$y <- rsimplex(n, simplex_linkinv(-25 + 0.5 * dat$x1 + dat$off, "logit"), 1)
  fit <- fastsimplexreg(y ~ x1 + offset(off), data = dat, n_threads = 1L)
  expect_identical(fit$convergence, 0L)
  # A constant offset only shifts the intercept, by exactly its value.
  ref <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
  expect_lt(abs(coef(fit, "mean")[["(Intercept)"]] - (coef(ref, "mean")[["(Intercept)"]] - 25)), 1e-8)
  expect_lt(abs(coef(fit, "mean")[["x1"]] - coef(ref, "mean")[["x1"]]), 1e-8)
  expect_equal(fit$standard_errors, ref$standard_errors, tolerance = 1e-6)
})


# ---------------------------------------------------------------------------
# 6. predict() submodel independence, na.exclude padding and re.form validation
# ---------------------------------------------------------------------------

test_that("predict.simplex_fast evaluates only the requested submodel and preserves rownames", {
  set.seed(811)
  n <- 200L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L, inference = FALSE)

  nd_x <- data.frame(x1 = c(-1, 0, 1), row.names = c("u1", "u2", "u3"))
  p_mu <- predict(fit, newdata = nd_x, type = "response")
  expect_length(p_mu, 3L)
  expect_identical(names(p_mu), rownames(nd_x))
  expect_true(all(is.finite(p_mu)))

  nd_z <- data.frame(z1 = c(-0.5, 0.5), row.names = c("d1", "d2"))
  p_phi <- predict(fit, newdata = nd_z, type = "dispersion")
  expect_length(p_phi, 2L)
  expect_identical(names(p_phi), rownames(nd_z))
  expect_true(all(is.finite(p_phi) & p_phi > 0))
})

test_that("predict.simplex_fast_mixed handles na.exclude padding, submodel independence and re.form", {
  set.seed(812)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)),
                   x1 = rnorm(nm), x_re = rnorm(nm), z1 = rnorm(nm))
  rownames(dm) <- paste0("row", seq_len(nm))
  b <- rnorm(J, 0, 0.5)[dm$g]
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + b, "logit"),
                   exp(-0.3 + 0.3 * dm$z1))
  dm$x1[c(2L, 17L)] <- NA_real_

  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x_re | g, data = dm,
                              na.action = stats::na.exclude, nAGQ = 5L,
                              n_threads = 1L, inference = FALSE)

  # In-sample conditional and population predictions are padded to nrow(dm)
  p_cond <- predict(mfit, type = "response")
  p_pop <- predict(mfit, type = "response", re.form = NA)
  expect_length(p_cond, nm)
  expect_length(p_pop, nm)
  expect_identical(names(p_cond), rownames(dm))
  expect_identical(names(p_pop), rownames(dm))
  expect_equal(p_cond, fitted(mfit))
  expect_identical(unname(which(is.na(p_cond))), c(2L, 17L))
  expect_identical(unname(which(is.na(p_pop))), c(2L, 17L))

  # Population-level re.form = NA, ~ 0, ~ -1 do not require random covariates or group
  nd_pop <- data.frame(x1 = c(-0.5, 0.5), row.names = c("p1", "p2"))
  p_na <- predict(mfit, newdata = nd_pop, re.form = NA)
  p_0 <- predict(mfit, newdata = nd_pop, re.form = ~ 0)
  p_m1 <- predict(mfit, newdata = nd_pop, re.form = ~ -1)
  expect_identical(names(p_na), rownames(nd_pop))
  expect_equal(p_na, p_0)
  expect_equal(p_na, p_m1)

  # Dispersion prediction does not require mean, random or group covariates
  nd_disp <- data.frame(z1 = c(-0.4, 0.4), row.names = c("z_a", "z_b"))
  p_d <- predict(mfit, newdata = nd_disp, type = "dispersion")
  expect_identical(names(p_d), rownames(nd_disp))
  expect_true(all(is.finite(p_d) & p_d > 0))

  # Invalid re.form raises an error
  expect_error(predict(mfit, newdata = nd_pop, re.form = ~ 1), "re.form")
  expect_error(predict(mfit, newdata = nd_pop, re.form = "bogus"), "re.form")
})


# ---------------------------------------------------------------------------
# 7. confint(), simulate(), non-converged inference, print() and plot()
# ---------------------------------------------------------------------------

test_that("confint() preserves parm order, supports negative indices and warns on unknown names", {
  set.seed(813)
  n <- 250L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)

  ord <- c("(phi)_z1", "x1", "(Intercept)")
  ci_ord <- confint(fit, parm = ord)
  expect_identical(rownames(ci_ord), ord)

  ci_neg <- confint(fit, parm = -1L)
  expect_identical(rownames(ci_neg), names(fit$par)[-1L])

  expect_warning(
    ci_unk <- confint(fit, parm = c("x1", "not_a_param")),
    "Unknown parameter"
  )
  expect_identical(rownames(ci_unk), c("x1", "not_a_param"))
  expect_true(all(is.na(ci_unk["not_a_param", ])))
  expect_false(anyNA(ci_unk["x1", ]))
})

test_that("simulate() works for a single observation (n = 1, nsim = 3)", {
  set.seed(814)
  n <- 100L
  dat <- data.frame(x1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.4 * dat$x1, "logit"), 1)
  fit <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L, inference = FALSE)

  # Construct a minimal 1-observation fitted object to exercise drop = FALSE
  fit1 <- fit
  fit1$nobs <- 1L
  fit1$fitted.values <- fit$fitted.values[1L]
  fit1$dispersion.values <- fit$dispersion.values[1L]
  fit1$model <- fit$model[1L, , drop = FALSE]
  s1 <- simulate(fit1, nsim = 3L, seed = 7L)
  expect_s3_class(s1, "data.frame")
  expect_identical(dim(s1), c(1L, 3L))
  expect_true(all(as.matrix(s1) > 0 & as.matrix(s1) < 1))
})

test_that("non-converged fits report non-convergence and aliased fits with inference = FALSE show aliased line", {
  set.seed(815)
  n <- 250L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$x2 <- 2 * dat$x1
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))

  # Force non-convergence with maxit = 1 and a far starting point
  expect_warning(
    f_nc <- fastsimplexreg(y ~ x1 | z1, data = dat, start = c(3, -3, 3, -3),
                           maxit = 1L, inference = TRUE, n_threads = 1L),
    "did not converge"
  )
  expect_false(identical(f_nc$convergence, 0L))
  expect_error(vcov(f_nc), "did not converge")
  expect_false(grepl("inference = FALSE",
                     tryCatch(vcov(f_nc), error = conditionMessage)))
  expect_error(confint(f_nc), "did not converge")
  s_nc <- capture.output(print(summary(f_nc)))
  expect_match(paste(s_nc, collapse = "\n"), "did not converge")

  # Aliased fit with inference = FALSE still displays aliased parameters in summary()
  f_al <- suppressWarnings(
    fastsimplexreg(y ~ x1 + x2 | z1, data = dat, inference = FALSE, n_threads = 1L)
  )
  s_al <- capture.output(print(summary(f_al)))
  expect_match(paste(s_al, collapse = "\n"), "Aliased \\(not estimable\\): x2")
})

test_that("print() avoids environment leaks and prints Convergence on mixed fits", {
  fit_inside <- function() {
    set.seed(816)
    d <- data.frame(x1 = rnorm(120L))
    d$y <- rsimplex(120L, simplex_linkinv(0.2 + 0.5 * d$x1, "logit"), 1)
    fastsimplexreg(y ~ x1, data = d, n_threads = 1L, inference = FALSE)
  }
  f <- fit_inside()
  out <- capture.output(print(f))
  expect_false(any(grepl("<environment:", out, fixed = TRUE)))

  fit_mixed_inside <- function() {
    set.seed(817)
    J <- 16L; nj <- 6L; nm <- J * nj
    d <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(nm))
    d$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * d$x1 + rnorm(J, 0, 0.5)[d$g], "logit"), 1)
    fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = d,
                        nAGQ = 5L, n_threads = 1L, inference = FALSE)
  }
  mf <- fit_mixed_inside()
  mout <- capture.output(print(mf))
  expect_false(any(grepl("<environment:", mout, fixed = TRUE)))
  expect_true(any(grepl("^Convergence:", mout)))
})

test_that("plot() handles discrete predictors cleanly, single/empty which, non-finite residuals and stdscor", {
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  set.seed(818)
  n <- 120L
  dat <- data.frame(bin = rbinom(n, 1L, 0.5))
  dat$y <- rsimplex(n, simplex_linkinv(0.1 + 0.8 * dat$bin, "logit"), 1)
  fit_bin <- fastsimplexreg(y ~ bin, data = dat, n_threads = 1L, inference = FALSE)

  # Binary predictor has only 2 unique fitted values -> LOESS skipped -> 0 warnings
  expect_no_warning(p_bin <- plot(fit_bin, which = 1:4))

  # which = 1 returns a single ggplot object
  p1 <- plot(fit_bin, which = 1L)
  expect_s3_class(p1, "ggplot")

  # which = integer(0) errors cleanly
  expect_error(plot(fit_bin, which = integer(0)), "non-empty subset of 1:4")

  # type = "stdscor" works cleanly
  expect_no_warning(p_sc <- plot(fit_bin, which = 1:2, type = "stdscor"))

  # Non-finite residual is handled safely without error in Q-Q and scatter panels
  fit_bad <- fit_bin
  fit_bad$residuals[1L] <- Inf
  expect_no_error(plot(fit_bad, which = 1:3, type = "response"))
})
