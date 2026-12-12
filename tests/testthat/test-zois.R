# Tests for Zero-, One-, and Zero-One-Inflated Simplex regression
# (fastsimplexzois) and all S3 methods for class "simplex_zois".

# Helper: simulate ZOIS data under specified regime (ZIS, OIS, ZOIS, interior)
sim_zois_data <- function(n = 350L, has_zero = TRUE, has_one = TRUE, seed = 701L) {
  set.seed(seed)
  x1 <- stats::rnorm(n)
  z1 <- stats::rnorm(n)
  w0 <- stats::rnorm(n)
  w1 <- stats::rnorm(n)
  mu <- simplex_linkinv(0.2 + 0.6 * x1, "logit")
  phi <- exp(-0.3 + 0.3 * z1)

  eta0 <- if (has_zero) -1.5 - 0.6 * w0 else rep(-Inf, n)
  eta1 <- if (has_one) -1.6 + 0.5 * w1 else rep(-Inf, n)
  e0 <- ifelse(is.finite(eta0), exp(eta0), 0)
  e1 <- ifelse(is.finite(eta1), exp(eta1), 0)
  denom <- 1 + e0 + e1
  pi0 <- e0 / denom
  pi1 <- e1 / denom

  u <- stats::runif(n)
  y <- ifelse(u < pi0, 0, ifelse(u > 1 - pi1, 1, rsimplex(n, mu, phi)))
  data.frame(y = y, x1 = x1, z1 = z1, w0 = w0, w1 = w1)
}

# ---------------------------------------------------------------------------
# 1. All 4 regimes & exact likelihood factorization
# ---------------------------------------------------------------------------

test_that("fastsimplexzois() matches exact likelihood factorization across ZIS, OIS, ZOIS, and no-boundary regimes", {
  # --- Regime 1: Zero-Inflated Simplex (ZIS) ---
  dat_z <- sim_zois_data(n = 300L, has_zero = TRUE, has_one = FALSE, seed = 701L)
  fit_z <- fastsimplexzois(y ~ x1 | z1 | w0, data = dat_z, n_threads = 1L)
  expect_s3_class(fit_z, "simplex_zois")
  expect_equal(fit_z$convergence, 0L)
  expect_true(fit_z$has_zero)
  expect_false(fit_z$has_one)
  expect_null(coef(fit_z, model = "one"))
  expect_null(vcov(fit_z, model = "one"))

  # Exact interior match vs fastsimplexreg.fit()
  idx_int <- dat_z$y > 0 & dat_z$y < 1
  int_z <- fastsimplexreg.fit(
    dat_z$y[idx_int],
    model.matrix(~ x1, dat_z[idx_int, ]),
    model.matrix(~ z1, dat_z[idx_int, ]),
    n_threads = 1L
  )
  expect_equal(unname(coef(fit_z, model = "mean")),
               unname(int_z$coefficients$mean), tolerance = 1e-8)
  expect_equal(unname(coef(fit_z, model = "dispersion")),
               unname(int_z$coefficients$dispersion), tolerance = 1e-8)
  expect_equal(fit_z$logLik_components[["interior"]],
               as.numeric(int_z$logLik), tolerance = 1e-8)

  # Exact boundary match vs stats::glm(..., binomial)
  glm_z <- stats::glm(
    I(y == 0) ~ w0, data = dat_z, family = stats::binomial(),
    control = stats::glm.control(epsilon = 1e-12, maxit = 100L)
  )
  expect_equal(unname(coef(fit_z, model = "zero")),
               unname(coef(glm_z)), tolerance = 1e-8)
  expect_equal(fit_z$logLik_components[["boundary"]],
               as.numeric(stats::logLik(glm_z)), tolerance = 1e-8)
  expect_equal(as.numeric(logLik(fit_z)),
               as.numeric(int_z$logLik) + as.numeric(stats::logLik(glm_z)),
               tolerance = 1e-8)
  expect_equal(unname(vcov(fit_z, model = "zero")),
               unname(stats::vcov(glm_z)), tolerance = 1e-6)

  # --- Regime 2: One-Inflated Simplex (OIS): `1` holds the part of the absent zeros ---
  dat_o <- sim_zois_data(n = 300L, has_zero = FALSE, has_one = TRUE, seed = 702L)
  fit_o <- fastsimplexzois(y ~ x1 | z1 | 1 | w1, data = dat_o, n_threads = 1L)
  expect_equal(fit_o$convergence, 0L)
  expect_false(fit_o$has_zero)
  expect_true(fit_o$has_one)
  expect_null(coef(fit_o, model = "zero"))
  expect_null(vcov(fit_o, model = "zero"))

  glm_o <- stats::glm(I(y == 1) ~ w1, data = dat_o, family = stats::binomial())
  expect_equal(unname(coef(fit_o, model = "one")),
               unname(coef(glm_o)), tolerance = 1e-8)
  expect_equal(fit_o$logLik_components[["boundary"]],
               as.numeric(stats::logLik(glm_o)), tolerance = 1e-8)

  # --- Regime 3: Zero-One-Inflated Simplex (ZOIS, 4-part) ---
  dat_zo <- sim_zois_data(n = 350L, has_zero = TRUE, has_one = TRUE, seed = 703L)
  fit_zo <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat_zo, n_threads = 1L)
  expect_equal(fit_zo$convergence, 0L)
  expect_true(fit_zo$has_zero && fit_zo$has_one)
  expect_true(all(fit_zo$pi0 + fit_zo$pi1 < 1))
  expect_equal(
    unname(fitted(fit_zo, type = "response")),
    unname(fit_zo$pi1 + (1 - fit_zo$pi0 - fit_zo$pi1) * fit_zo$mu),
    tolerance = 1e-12
  )

  # Exact interior match
  idx_int_zo <- dat_zo$y > 0 & dat_zo$y < 1
  int_zo <- fastsimplexreg.fit(
    dat_zo$y[idx_int_zo],
    model.matrix(~ x1, dat_zo[idx_int_zo, ]),
    model.matrix(~ z1, dat_zo[idx_int_zo, ]),
    n_threads = 1L
  )
  expect_equal(unname(coef(fit_zo, model = "mean")),
               unname(int_zo$coefficients$mean), tolerance = 1e-8)
  expect_equal(unname(coef(fit_zo, model = "dispersion")),
               unname(int_zo$coefficients$dispersion), tolerance = 1e-8)

  # Exact 3-class multinomial logit check via independent stats::nlminb()
  X0 <- model.matrix(~ w0, dat_zo)
  X1 <- model.matrix(~ w1, dat_zo)
  is0 <- dat_zo$y == 0
  is1 <- dat_zo$y == 1
  multinom_nll <- function(a) {
    e0 <- as.numeric(X0 %*% a[1:2])
    e1 <- as.numeric(X1 %*% a[3:4])
    m <- pmax(0, e0, e1)
    lse <- m + log(exp(-m) + exp(e0 - m) + exp(e1 - m))
    -sum(ifelse(is0, e0, ifelse(is1, e1, 0)) - lse)
  }
  multinom_grad <- function(a) {
    e0 <- as.numeric(X0 %*% a[1:2])
    e1 <- as.numeric(X1 %*% a[3:4])
    m <- pmax(0, e0, e1)
    ex_int <- exp(-m)
    ex0 <- exp(e0 - m)
    ex1 <- exp(e1 - m)
    denom <- ex_int + ex0 + ex1
    p0 <- ex0 / denom
    p1 <- ex1 / denom
    c(as.numeric(crossprod(X0, p0 - as.numeric(is0))),
      as.numeric(crossprod(X1, p1 - as.numeric(is1))))
  }
  opt_m <- stats::optim(
    rep(0, 4L), multinom_nll, gr = multinom_grad, method = "BFGS",
    control = list(reltol = 1e-15, maxit = 500L)
  )
  a_zo <- c(unname(coef(fit_zo, model = "zero")), unname(coef(fit_zo, model = "one")))
  expect_lt(max(abs(multinom_grad(a_zo))), 1e-10)
  expect_equal(a_zo, opt_m$par, tolerance = 1e-8)
  expect_equal(fit_zo$logLik_components[["boundary"]], -opt_m$value, tolerance = 1e-8)

  # Block-diagonal covariance: zero cross-covariance between interior and boundary
  vc_all <- vcov(fit_zo, model = "all")
  expect_equal(unname(vc_all[1:4, 5:8]), matrix(0, 4L, 4L), tolerance = 1e-14)
  expect_equal(unname(vc_all[5:8, 1:4]), matrix(0, 4L, 4L), tolerance = 1e-14)

  # --- Regime 4: No-boundary warning fallback ---
  dat_nb <- sim_zois_data(n = 150L, has_zero = FALSE, has_one = FALSE, seed = 704L)
  expect_warning(
    fit_nb <- fastsimplexzois(y ~ x1 | z1, data = dat_nb, n_threads = 1L),
    "no exact 0 or 1"
  )
  expect_false(fit_nb$has_zero)
  expect_false(fit_nb$has_one)
  expect_equal(fit_nb$logLik_components[["boundary"]], 0)
  expect_true(all(fit_nb$pi0 == 0) && all(fit_nb$pi1 == 0))
})

# ---------------------------------------------------------------------------
# 2. Complete S3 method coverage for "simplex_zois"
# ---------------------------------------------------------------------------

test_that("all S3 methods work cleanly on simplex_zois objects", {
  dat <- sim_zois_data(n = 320L, has_zero = TRUE, has_one = TRUE, seed = 705L)
  rownames(dat) <- paste0("id_", seq_len(nrow(dat)))

  fit0 <- fastsimplexzois(y ~ 1 | 1 | 1 | 1, data = dat, n_threads = 1L)
  fit1 <- fastsimplexzois(y ~ poly(x1, 2) | z1 | w0 | w1, data = dat, n_threads = 1L)
  expect_equal(fit1$convergence, 0L)

  # coef, vcov, confint
  expect_length(coef(fit1, model = "all"), 9L)
  expect_length(coef(fit1, model = "mean"), 3L)
  expect_length(coef(fit1, model = "dispersion"), 2L)
  expect_length(coef(fit1, model = "zero"), 2L)
  expect_length(coef(fit1, model = "one"), 2L)
  expect_equal(dim(vcov(fit1, model = "all")), c(9L, 9L))
  expect_equal(dim(vcov(fit1, model = "mean")), c(3L, 3L))
  expect_equal(dim(vcov(fit1, model = "dispersion")), c(2L, 2L))
  expect_equal(dim(vcov(fit1, model = "zero")), c(2L, 2L))
  expect_equal(dim(vcov(fit1, model = "one")), c(2L, 2L))

  ci <- confint(fit1, level = 0.90)
  expect_equal(dim(ci), c(9L, 2L))
  expect_true(all(ci[, 1L] < coef(fit1) & ci[, 2L] > coef(fit1)))

  # logLik, AIC, BIC, extractAIC, anova, nobs
  ll <- logLik(fit1)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), 9L)
  expect_equal(attr(ll, "nobs"), nrow(dat))
  expect_equal(nobs(fit1), nrow(dat))
  expect_equal(AIC(fit1), -2 * as.numeric(ll) + 2 * 9, tolerance = 1e-10)
  expect_equal(BIC(fit1), -2 * as.numeric(ll) + log(nrow(dat)) * 9, tolerance = 1e-10)
  ea <- extractAIC(fit1)
  expect_equal(ea, c(9, AIC(fit1)), tolerance = 1e-10)

  an <- anova(fit0, fit1)
  expect_s3_class(an, "anova")
  expect_equal(nrow(an), 2L)
  expect_lt(an[["Pr(>Chi)"]][2L], 0.05)

  # fitted() across all types
  for (tp in c("response", "mean", "dispersion", "zero", "one")) {
    fv <- fitted(fit1, type = tp)
    expect_length(fv, nrow(dat))
    expect_true(all(is.finite(fv)))
  }

  # predict(): predvars poly(), rownames, submodel-only, all
  p_ins <- predict(fit1, newdata = dat[1:6, ], type = "all")
  expect_equal(rownames(p_ins), rownames(dat)[1:6])
  expect_equal(p_ins$response, unname(fitted(fit1, type = "response")[1:6]), tolerance = 1e-12)
  expect_equal(p_ins$mu, unname(fitted(fit1, type = "mean")[1:6]), tolerance = 1e-12)
  expect_equal(p_ins$phi, unname(fitted(fit1, type = "dispersion")[1:6]), tolerance = 1e-12)
  expect_equal(p_ins$pi0, unname(fitted(fit1, type = "zero")[1:6]), tolerance = 1e-12)
  expect_equal(p_ins$pi1, unname(fitted(fit1, type = "one")[1:6]), tolerance = 1e-12)

  nd_only_mean <- data.frame(x1 = c(-0.5, 0.5), row.names = c("m1", "m2"))
  p_m <- predict(fit1, newdata = nd_only_mean, type = "mean")
  expect_equal(names(p_m), c("m1", "m2"))
  expect_true(all(p_m > 0 & p_m < 1))

  # na.exclude padding on fitted, predict, residuals, weights
  dat_na <- dat
  dat_na$x1[c(5L, 40L)] <- NA
  dat_na$wt <- sample(1:3, nrow(dat_na), replace = TRUE)
  fit_na <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat_na,
                            weights = wt, na.action = na.exclude, n_threads = 1L)
  expect_length(fitted(fit_na), nrow(dat_na))
  expect_length(predict(fit_na), nrow(dat_na))
  expect_length(residuals(fit_na, type = "response"), nrow(dat_na))
  expect_length(residuals(fit_na, type = "quantile"), nrow(dat_na))
  expect_length(weights(fit_na), nrow(dat_na))
  expect_true(all(is.na(fitted(fit_na)[c(5L, 40L)])))
  expect_true(all(is.na(weights(fit_na)[c(5L, 40L)])))
  expect_null(weights(fit1))

  # residuals: response and randomized quantile
  r_resp <- residuals(fit1, type = "response")
  r_q <- residuals(fit1, type = "quantile")
  expect_equal(unname(r_resp), dat$y - unname(fitted(fit1)), tolerance = 1e-12)
  expect_true(all(is.finite(r_q)))
  expect_lt(abs(mean(r_q)), 0.25)

  # simulate(): boundary proportions and interior mean match fitted values
  set.seed(1111)
  seed_before <- .Random.seed
  sim_df <- simulate(fit1, nsim = 30L, seed = 99L)
  expect_identical(.Random.seed, seed_before)
  expect_equal(dim(sim_df), c(nrow(dat), 30L))
  sim_mat <- as.matrix(sim_df)
  expect_true(all(sim_mat >= 0 & sim_mat <= 1))
  expect_equal(mean(sim_mat == 0), mean(fit1$pi0), tolerance = 0.03)
  expect_equal(mean(sim_mat == 1), mean(fit1$pi1), tolerance = 0.03)
  expect_equal(mean(sim_mat), mean(fitted(fit1)), tolerance = 0.03)

  # formula, terms, model.frame, update
  expect_true(inherits(formula(fit1), "formula"))
  for (comp in c("mean", "dispersion", "zero", "one")) {
    expect_true(inherits(terms(fit1, model = comp), "terms"))
  }
  expect_equal(nrow(model.frame(fit1)), nrow(dat))
  fit_upd <- update(fit0, . ~ x1 | z1 | w0 | w1)
  expect_s3_class(fit_upd, "simplex_zois")
  expect_length(coef(fit_upd), 8L)

  # print and summary
  out_p <- capture.output(print(fit1))
  out_s <- capture.output(print(summary(fit1)))
  expect_true(any(grepl("Zero-one-inflated", out_p, fixed = TRUE)))
  expect_true(any(grepl("zero-inflation", out_s, ignore.case = TRUE)))
  expect_true(any(grepl("one-inflation", out_s, ignore.case = TRUE)))

  # generics and broom tidiers
  if (requireNamespace("generics", quietly = TRUE)) {
    td <- generics::tidy(fit1, conf.int = TRUE)
    td_exp <- generics::tidy(fit1, conf.int = TRUE, exponentiate = TRUE)
    gl <- generics::glance(fit1)
    ag <- generics::augment(fit1)
    ag_new <- generics::augment(fit1, newdata = dat[1:4, ])

    expect_equal(nrow(td), 9L)
    expect_setequal(unique(td$component), c("mean", "dispersion", "zero", "one"))
    expect_equal(td_exp$estimate, exp(td$estimate), tolerance = 1e-12)
    expect_equal(nrow(gl), 1L)
    expect_equal(gl$n.zero + gl$n.interior + gl$n.one, nrow(dat))
    expect_equal(nrow(ag), nrow(dat))
    expect_true(all(c(".fitted", ".fitted.mean", ".fitted.dispersion",
                      ".fitted.zero", ".fitted.one", ".resid") %in% names(ag)))
    expect_equal(nrow(ag_new), 4L)
  }
  if (requireNamespace("broom", quietly = TRUE)) {
    expect_equal(nrow(broom::tidy(fit1)), 9L)
    expect_equal(nrow(broom::glance(fit1)), 1L)
    expect_equal(nrow(broom::augment(fit1)), nrow(dat))
  }
})

# ---------------------------------------------------------------------------
# 3. Extensions: cauchit, link.phi = "sqrt", REML, weights, offset, aliased, inference = FALSE
# ---------------------------------------------------------------------------

test_that("fastsimplexzois() supports cauchit, sqrt dispersion, REML, weights, offsets, aliased columns, and inference = FALSE", {
  dat <- sim_zois_data(n = 280L, has_zero = TRUE, has_one = TRUE, seed = 706L)
  dat$zpos <- stats::runif(nrow(dat), 0.2, 1.0)
  dat$wt <- sample(1:3, nrow(dat), replace = TRUE)
  dat$off_m <- stats::rnorm(nrow(dat), 0, 0.15)
  dat$off_0 <- stats::rnorm(nrow(dat), 0, 0.15)
  dat$off_1 <- stats::rnorm(nrow(dat), 0, 0.15)
  dat$x_dup <- dat$x1
  dat$w0_dup <- dat$w0

  # cauchit + sqrt dispersion + REML
  fit_ext <- fastsimplexzois(
    y ~ x1 | zpos | w0 | w1, data = dat,
    link = "cauchit", link.phi = "sqrt", type = "REML",
    n_threads = 1L
  )
  expect_equal(fit_ext$convergence, 0L)
  expect_equal(fit_ext$link$mean, "cauchit")
  expect_equal(fit_ext$link$dispersion, "sqrt")
  expect_equal(fit_ext$type, "REML")

  # Weighted ZOIS matches integer-replicated rows
  dat_rep <- dat[rep(seq_len(nrow(dat)), dat$wt), , drop = FALSE]
  fit_w <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat,
                           weights = wt, n_threads = 1L)
  fit_rep <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat_rep,
                             n_threads = 1L)
  expect_equal(unname(coef(fit_w)), unname(coef(fit_rep)), tolerance = 1e-7)
  expect_equal(as.numeric(logLik(fit_w)), as.numeric(logLik(fit_rep)), tolerance = 1e-7)
  expect_equal(unname(vcov(fit_w)), unname(vcov(fit_rep)), tolerance = 1e-6)

  # Offsets in mean and boundary submodels
  fit_off <- fastsimplexzois(
    y ~ x1 + offset(off_m) | z1 | w0 + offset(off_0) | w1 + offset(off_1),
    data = dat, n_threads = 1L
  )
  expect_equal(fit_off$convergence, 0L)
  p_off <- predict(fit_off, newdata = dat[1:5, ], type = "all")
  expect_equal(p_off$response, unname(fitted(fit_off)[1:5]), tolerance = 1e-12)

  # Aliased columns in interior and boundary
  fit_al <- suppressWarnings(fastsimplexzois(
    y ~ x1 + x_dup | z1 | w0 + w0_dup | w1, data = dat, n_threads = 1L
  ))
  expect_true(is.na(coef(fit_al)[["x_dup"]]))
  expect_true(is.na(coef(fit_al)[["(zero)_w0_dup"]]))
  expect_equal(nrow(vcov(fit_al)), 8L)

  # inference = FALSE skips vcov cleanly
  fit_noinf <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat,
                               inference = FALSE, n_threads = 1L)
  expect_null(fit_noinf$vcov)
  expect_true(all(is.na(fit_noinf$standard_errors)))
  expect_error(vcov(fit_noinf))
  expect_error(confint(fit_noinf))
  if (requireNamespace("generics", quietly = TRUE)) {
    td_no <- generics::tidy(fit_noinf, conf.int = TRUE)
    expect_true(all(is.na(td_no$conf.low)))
  }
})


test_that("plot.simplex_zois produces diagnostic panels across all regimes", {
  skip_if_not_installed("ggplot2")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  # Full ZOIS (zeros + interior + ones)
  dat <- sim_zois_data(n = 250L, has_zero = TRUE, has_one = TRUE, seed = 460L)
  fit <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat, n_threads = 1L)

  p1 <- plot(fit, which = 1L, seed = 10L)
  expect_s3_class(p1, "ggplot")

  p5 <- plot(fit, which = 5L)
  expect_s3_class(p5, "ggplot")
  expect_setequal(as.character(p5$data$class), c("Zero", "One"))
  for (cl in c("Zero", "One")) {
    b <- p5$data[p5$data$class == cl, ]
    target <- if (cl == "Zero") 0 else 1
    expect_equal(sum(b$n), nobs(fit))
    expect_equal(sum(b$n * b$observed), sum(dat$y == target), tolerance = 1e-10)
    expect_true(all(b$lower <= b$observed & b$observed <= b$upper))
  }

  # Reproducibility with seed and caller RNG state preservation
  set.seed(99L)
  rng_before <- .Random.seed
  pa <- plot(fit, which = 2L, type = "quantile", seed = 77L)
  expect_identical(.Random.seed, rng_before)
  pb <- plot(fit, which = 2L, type = "quantile", seed = 77L)
  expect_equal(pa$data$sample, pb$data$sample)

  # Response residuals and full 5-panel combined plot
  p_resp <- plot(fit, which = c(1L, 3L, 4L), type = "response", smooth = FALSE)
  expect_true(inherits(p_resp, "ggplot") || is.list(p_resp))
  p_all <- plot(fit, which = 1:5, seed = 12L)
  expect_true(inherits(p_all, "ggplot") || is.list(p_all))

  # Zero-only inflated (ZIS) and One-only inflated (OIS)
  dat_z <- sim_zois_data(n = 220L, has_zero = TRUE, has_one = FALSE, seed = 461L)
  fit_z <- fastsimplexzois(y ~ x1 | z1 | w0, data = dat_z, n_threads = 1L)
  pz5 <- plot(fit_z, which = 5L)
  expect_identical(unique(as.character(pz5$data$class)), "Zero")
  expect_no_warning(plot(fit_z, which = 1:5, seed = 1L))

  dat_o <- sim_zois_data(n = 220L, has_zero = FALSE, has_one = TRUE, seed = 462L)
  fit_o <- fastsimplexzois(y ~ x1 | z1 | 1 | w1, data = dat_o, n_threads = 1L)
  po5 <- plot(fit_o, which = 5L)
  expect_identical(unique(as.character(po5$data$class)), "One")
  expect_no_warning(plot(fit_o, which = 1:5, seed = 1L))

  # No-boundary fallback (interior only)
  dat_nb <- sim_zois_data(n = 150L, has_zero = FALSE, has_one = FALSE, seed = 463L)
  fit_nb <- suppressWarnings(
    fastsimplexzois(y ~ x1 | z1, data = dat_nb, n_threads = 1L)
  )
  pnb5 <- plot(fit_nb, which = 5L)
  expect_identical(pnb5$labels$title, "Boundary calibration")
  expect_no_warning(plot(fit_nb, which = 1:5, seed = 1L))

  # Weighted fit boundary calibration uses prior weights
  set.seed(464L)
  dat$wt <- ifelse(dat$y == 0, 3, 1)
  fit_w <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat,
                           weights = wt, n_threads = 1L)
  expect_s3_class(plot(fit_w, which = 5L), "ggplot")
  # An intercept-only part has one bin, whose observed share is weighted.
  fit_w1 <- fastsimplexzois(y ~ x1 | z1 | 1 | 1, data = dat,
                            weights = wt, n_threads = 1L)
  b1 <- plot(fit_w1, which = 5L)$data
  expect_equal(b1$observed[b1$class == "Zero"],
               sum(dat$wt[dat$y == 0]) / sum(dat$wt), tolerance = 1e-12)

  # na.action = na.exclude does not break panel lengths
  dat_na <- dat
  dat_na$x1[c(1L, 10L)] <- NA
  fit_na <- fastsimplexzois(y ~ x1 | z1 | w0 | w1, data = dat_na,
                            na.action = stats::na.exclude, n_threads = 1L)
  expect_no_warning(plot(fit_na, which = 1:5, seed = 2L))

  # Discrete binary predictor emits no LOESS singularity warnings
  dat_bin <- dat
  dat_bin$g2 <- factor(rep(c("a", "b"), length.out = nrow(dat_bin)))
  fit_bin <- fastsimplexzois(y ~ g2 | 1 | 1 | 1, data = dat_bin, n_threads = 1L)
  expect_no_warning(plot(fit_bin, which = 1:4, seed = 3L))

  # Invalid 'which' errors cleanly
  expect_error(plot(fit, which = integer(0)), "subset of 1:5")
  expect_error(plot(fit, which = 0L), "subset of 1:5")
  expect_error(plot(fit, which = 6L), "subset of 1:5")
  expect_error(plot(fit, which = NA), "subset of 1:5")
})
