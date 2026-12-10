# Tests for pseudo-R^2, fastsimplexreg.control(), fixef(), boundary-adjusted
# likelihood-ratio tests in anova(), and generics/broom tidying methods.

# ---------------------------------------------------------------------------
# 1. Pseudo-R^2 across all links, intercept-only models, fixed and mixed fits
# ---------------------------------------------------------------------------

test_that("pseudo.r.squared matches Ferrari & Cribari-Neto (2004) across all links on fixed and mixed fits", {
  set.seed(801)
  n <- 300L
  dat <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1L, 0.5), z1 = rnorm(n))

  for (lk in c("logit", "probit", "cloglog", "neglog")) {
    mu <- simplex_linkinv(0.15 + 0.65 * dat$x1 - 0.35 * dat$x2, link = lk)
    phi <- exp(-0.4 + 0.3 * dat$z1)
    dat$y <- rsimplex(n, mu, phi)

    fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, link = lk,
                          n_threads = 1L, x = TRUE)
    g_y <- simplex_linkfun(dat$y, link = lk, n_threads = 1L)
    r2_ref <- as.numeric(stats::cor(g_y, fit$linear.predictors$mean)^2)
    expect_equal(fit$pseudo.r.squared, r2_ref, tolerance = 1e-12, info = lk)
    expect_gt(fit$pseudo.r.squared, 0)
    expect_lte(fit$pseudo.r.squared, 1)

    # Low-level fastsimplexreg.fit() stores the identical value
    raw_fit <- fastsimplexreg.fit(dat$y, fit$x$mean, fit$x$dispersion,
                                  link = lk, n_threads = 1L)
    expect_equal(raw_fit$pseudo.r.squared, fit$pseudo.r.squared,
                 tolerance = 1e-12, info = lk)

    # Summary includes and prints pseudo.r.squared
    s <- summary(fit)
    expect_equal(s$pseudo.r.squared, fit$pseudo.r.squared, tolerance = 1e-12)
    txt <- paste(utils::capture.output(print(s)), collapse = "\n")
    expect_match(txt, "Pseudo R-squared:")
  }

  # Intercept-only model returns 0 cleanly without warning
  expect_no_warning({
    fit0 <- fastsimplexreg(y ~ 1, data = dat, link = "logit", n_threads = 1L)
  })
  expect_identical(fit0$pseudo.r.squared, 0)
  expect_identical(summary(fit0)$pseudo.r.squared, 0)

  # Mixed models across all four links (conditional linear predictor)
  set.seed(802)
  J <- 24L; nj <- 6L; nm <- J * nj
  dm <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(nm),
    z1 = rnorm(nm)
  )
  bm <- rnorm(J, 0, 0.5)[dm$g]
  for (lk in c("logit", "probit", "cloglog", "neglog")) {
    dm$y <- rsimplex(nm, simplex_linkinv(0.1 + 0.55 * dm$x1 + bm, link = lk),
                     exp(-0.3 + 0.25 * dm$z1))
    mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                                link = lk, nAGQ = 5L, n_threads = 1L,
                                inference = FALSE)
    g_ym <- simplex_linkfun(dm$y, link = lk, n_threads = 1L)
    r2_mref <- as.numeric(stats::cor(g_ym, mfit$linear.predictors$mean)^2)
    expect_equal(mfit$pseudo.r.squared, r2_mref, tolerance = 1e-12, info = lk)
    sm <- summary(mfit)
    expect_equal(sm$pseudo.r.squared, mfit$pseudo.r.squared, tolerance = 1e-12)
    txt_m <- paste(utils::capture.output(print(sm)), collapse = "\n")
    expect_match(txt_m, "Pseudo R-squared:")
  }
})


# ---------------------------------------------------------------------------
# 2. fastsimplexreg.control() validation, forwarding and explicit overrides
# ---------------------------------------------------------------------------

test_that("fastsimplexreg.control() validates arguments, forwards to fitters and honors explicit overrides", {
  ctrl_def <- fastsimplexreg.control()
  expect_s3_class(ctrl_def, "fastsimplexreg_control")
  expect_identical(ctrl_def$maxit, 300L)
  expect_identical(ctrl_def$rel_tol, 1e-9)
  expect_identical(ctrl_def$grad_tol, 1e-6)
  expect_identical(ctrl_def$n_threads, 1L)
  expect_identical(ctrl_def$inference, TRUE)
  expect_identical(ctrl_def$information, "observed")
  expect_identical(ctrl_def$hessian_rel_step, 1e-5)
  expect_identical(ctrl_def$inner_maxit, 50L)
  expect_identical(ctrl_def$inner_tol, 1e-8)
  expect_identical(ctrl_def$trace, FALSE)

  # Validation errors
  expect_error(fastsimplexreg.control(maxit = 0L), "maxit")
  expect_error(fastsimplexreg.control(rel_tol = -1), "rel_tol")
  expect_error(fastsimplexreg.control(grad_tol = 0), "grad_tol")
  expect_error(fastsimplexreg.control(n_threads = -1L), "n_threads")
  expect_error(fastsimplexreg.control(inference = NA), "inference")
  expect_error(fastsimplexreg.control(information = "invalid"))
  expect_error(fastsimplexreg.control(hessian_rel_step = 0), "hessian_rel_step")
  expect_error(fastsimplexreg.control(inner_maxit = 5L), "inner_maxit")
  expect_error(fastsimplexreg.control(inner_maxit = NA_integer_), "inner_maxit")
  expect_error(fastsimplexreg.control(inner_tol = -1e-4), "inner_tol")
  expect_error(fastsimplexreg.control(trace = NA), "trace")

  set.seed(803)
  n <- 240L
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"),
                    exp(-0.4 + 0.3 * dat$z1))

  # Reject non-control object cleanly
  expect_error(fastsimplexreg(y ~ x1 | z1, data = dat, control = list(maxit = 50L)),
               "fastsimplexreg.control")
  X <- stats::model.matrix(~ x1, data = dat)
  Z <- stats::model.matrix(~ z1, data = dat)
  expect_error(fastsimplexreg.fit(dat$y, X, Z, control = list(maxit = 50L)),
               "fastsimplexreg.control")

  # Forwarding into fastsimplexreg()
  ctrl_exp <- fastsimplexreg.control(
    maxit = 250L, rel_tol = 1e-10, grad_tol = 1e-7,
    n_threads = 1L, inference = TRUE, information = "expected"
  )
  f_ctrl <- fastsimplexreg(y ~ x1 | z1, data = dat, control = ctrl_exp)
  f_dir <- fastsimplexreg(y ~ x1 | z1, data = dat, maxit = 250L, rel_tol = 1e-10,
                          grad_tol = 1e-7, n_threads = 1L, inference = TRUE,
                          information = "expected")
  expect_identical(f_ctrl$information, "expected")
  expect_equal(f_ctrl$par, f_dir$par, tolerance = 1e-12)
  expect_equal(f_ctrl$vcov, f_dir$vcov, tolerance = 1e-12)

  # Forwarding into fastsimplexreg.fit()
  ctrl_noinf <- fastsimplexreg.control(inference = FALSE, information = "expected")
  rf_ctrl <- fastsimplexreg.fit(dat$y, X, Z, control = ctrl_noinf)
  expect_false(rf_ctrl$inference)
  expect_null(rf_ctrl$vcov)

  # Explicit argument overrides control in fastsimplexreg() and fastsimplexreg.fit()
  f_ov <- fastsimplexreg(y ~ x1 | z1, data = dat, control = ctrl_noinf,
                         inference = TRUE, information = "observed")
  expect_true(f_ov$inference)
  expect_identical(f_ov$information, "observed")
  expect_true(is.matrix(f_ov$vcov))

  rf_ov <- fastsimplexreg.fit(dat$y, X, Z, control = ctrl_noinf,
                              inference = TRUE, information = "observed")
  expect_true(rf_ov$inference)
  expect_identical(rf_ov$information, "observed")
  expect_true(is.matrix(rf_ov$vcov))

  # Forwarding and override in fastsimplexregmixed()
  set.seed(804)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(nm))
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"), 1)
  expect_error(
    fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm, control = list(maxit = 50L)),
    "fastsimplexreg.control"
  )

  ctrl_mix <- fastsimplexreg.control(inference = FALSE, inner_maxit = 40L,
                                     inner_tol = 1e-7, n_threads = 1L)
  m_ctrl <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm,
                                nAGQ = 5L, control = ctrl_mix)
  expect_false(m_ctrl$inference)
  expect_null(m_ctrl$vcov)

  m_ov <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm,
                              nAGQ = 5L, control = ctrl_mix, inference = TRUE)
  expect_true(m_ov$inference)
  expect_true(is.matrix(m_ov$vcov))
})


# ---------------------------------------------------------------------------
# 3. nlme::fixef() re-export and S3 method
# ---------------------------------------------------------------------------

test_that("fixef() matches coef() on simplex_fast_mixed and coexists with nlme", {
  set.seed(805)
  J <- 20L; nj <- 6L; nm <- J * nj
  dm <- data.frame(
    g = factor(rep(seq_len(J), each = nj)),
    x1 = rnorm(nm),
    z1 = rnorm(nm)
  )
  dm$y <- rsimplex(nm, simplex_linkinv(0.2 + 0.5 * dm$x1 + rnorm(J, 0, 0.5)[dm$g], "logit"),
                   exp(-0.3 + 0.25 * dm$z1))

  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                              nAGQ = 5L, n_threads = 1L, inference = FALSE)

  expect_identical(fixef(mfit), coef(mfit))
  expect_identical(fixef(mfit, "all"), coef(mfit, "all"))
  expect_identical(fixef(mfit, "mean"), coef(mfit, "mean"))
  expect_identical(fixef(mfit, "dispersion"), coef(mfit, "dispersion"))
  expect_identical(nlme::fixef(mfit), coef(mfit))

  # Coexistence with nlme::lme objects
  lme_fit <- nlme::lme(y ~ x1, random = ~ 1 | g, data = dm)
  expect_identical(fixef(lme_fit), nlme::fixef(lme_fit))
})


# ---------------------------------------------------------------------------
# 4. Boundary-adjusted LRT in anova() (Self & Liang 1987; Stram & Lee 1994)
# ---------------------------------------------------------------------------

test_that("anova() applies Self-Liang / Stram-Lee chi-bar-squared mixture for variance-component tests", {
  set.seed(806)
  J <- 30L; nj <- 8L; nm <- J * nj
  g <- factor(rep(seq_len(J), each = nj))
  x1 <- rnorm(nm)
  x2 <- rnorm(nm)
  B <- cbind(rnorm(J, 0, 0.65), rnorm(J, 0, 0.45))
  dm <- data.frame(
    g = g,
    x1 = x1,
    x2 = x2,
    y = rsimplex(
      nm,
      simplex_linkinv(0.2 + 0.5 * x1 + B[g, 1] + B[g, 2] * x1, "logit"),
      1
    )
  )

  ffit <- fastsimplexreg(y ~ x1, data = dm, n_threads = 1L, inference = FALSE)
  ffit_x2 <- fastsimplexreg(y ~ x1 + x2, data = dm, n_threads = 1L, inference = FALSE)
  mfit1 <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dm,
                               nAGQ = 7L, n_threads = 1L, inference = FALSE)
  mfit2 <- fastsimplexregmixed(y ~ x1, random = ~ 1 + x1 | g, data = dm,
                               nAGQ = 5L, n_threads = 1L, inference = FALSE)
  mfit1_x2 <- fastsimplexregmixed(y ~ x1 + x2, random = ~ 1 | g, data = dm,
                                  nAGQ = 7L, n_threads = 1L, inference = FALSE)

  # Fixed (q=0) vs mixed (q=1), both argument orders
  an_fm <- anova(ffit, mfit1)
  an_mf <- anova(mfit1, ffit)
  expect_s3_class(an_fm, "anova")
  expect_equal(as.data.frame(an_fm), as.data.frame(an_mf), tolerance = 1e-12)
  expect_identical(attr(an_fm, "boundary_adjusted"), c(FALSE, TRUE))
  expect_identical(attr(an_mf, "boundary_adjusted"), c(FALSE, TRUE))
  expect_true(any(grepl("Boundary-adjusted chi-bar-squared", attr(an_fm, "heading"))))

  stat01 <- 2 * (mfit1$logLik - ffit$logLik)
  expect_gt(stat01, 0)
  p_mix01 <- 0.5 * stats::pchisq(stat01, df = 1L, lower.tail = FALSE)
  expect_equal(an_fm[["Pr(>Chi)"]][2L], p_mix01, tolerance = 1e-15)

  # boundary = FALSE uses standard chi^2_1 -> exact factor-of-2 ratio when stat > 0
  an_fm_std <- anova(ffit, mfit1, boundary = FALSE)
  expect_identical(attr(an_fm_std, "boundary_adjusted"), c(FALSE, FALSE))
  expect_false(any(grepl("Boundary-adjusted", attr(an_fm_std, "heading"))))
  expect_equal(an_fm_std[["Pr(>Chi)"]][2L], 2 * an_fm[["Pr(>Chi)"]][2L],
               tolerance = 1e-15)

  # Mixed q=1 vs mixed q=2: exact 0.5*chi^2_1 + 0.5*chi^2_2
  an_12 <- anova(mfit1, mfit2)
  stat12 <- 2 * (mfit2$logLik - mfit1$logLik)
  expect_gt(stat12, 0)
  p_mix12 <- 0.5 * stats::pchisq(stat12, df = 1L, lower.tail = FALSE) +
    0.5 * stats::pchisq(stat12, df = 2L, lower.tail = FALSE)
  expect_identical(attr(an_12, "boundary_adjusted"), c(FALSE, TRUE))
  expect_equal(an_12[["Pr(>Chi)"]][2L], p_mix12, tolerance = 1e-15)

  an_12_std <- anova(mfit1, mfit2, boundary = FALSE)
  expect_equal(an_12_std[["Pr(>Chi)"]][2L],
               stats::pchisq(stat12, df = 2L, lower.tail = FALSE),
               tolerance = 1e-15)

  # 3-model chain: fixed (q=0) -> mixed (q=1) -> mixed (q=2)
  an_012 <- anova(mfit2, ffit, mfit1)
  expect_identical(attr(an_012, "boundary_adjusted"), c(FALSE, TRUE, TRUE))
  expect_equal(an_012[["Pr(>Chi)"]][2L], p_mix01, tolerance = 1e-15)
  expect_equal(an_012[["Pr(>Chi)"]][3L], p_mix12, tolerance = 1e-15)

  # When fixed-effect df also changes, standard chi^2 is used (no boundary adjustment)
  an_both <- anova(ffit, mfit1_x2)
  expect_identical(attr(an_both, "boundary_adjusted"), c(FALSE, FALSE))
  expect_false(any(grepl("Boundary-adjusted", attr(an_both, "heading"))))
  stat_both <- 2 * (mfit1_x2$logLik - ffit$logLik)
  ddf_both <- attr(logLik(mfit1_x2), "df") - attr(logLik(ffit), "df")
  expect_equal(an_both[["Pr(>Chi)"]][2L],
               stats::pchisq(max(0, stat_both), df = ddf_both, lower.tail = FALSE),
               tolerance = 1e-15)

  # Fixed-only comparison uses standard chi^2
  an_ff <- anova(ffit, ffit_x2)
  expect_identical(attr(an_ff, "boundary_adjusted"), c(FALSE, FALSE))

  # test = "none"
  an_none <- anova(ffit, mfit1, test = "none")
  expect_false("Pr(>Chi)" %in% names(an_none))
  expect_identical(attr(an_none, "boundary_adjusted"), c(FALSE, FALSE))

  # Non-positive stat on boundary test returns p = 1.0
  mfit_fake <- mfit1
  mfit_fake$logLik <- ffit$logLik - 0.5
  an_neg <- anova(ffit, mfit_fake)
  expect_identical(attr(an_neg, "boundary_adjusted"), c(FALSE, TRUE))
  expect_identical(an_neg[["Pr(>Chi)"]][2L], 1.0)

  # Validation errors
  expect_error(anova(ffit, list()), "simplex_fast")
  expect_error(anova(ffit, mfit1, boundary = NA), "boundary")
})


# ---------------------------------------------------------------------------
# 5. generics / broom methods: tidy(), glance(), augment()
# ---------------------------------------------------------------------------

test_that("generics and broom tidy(), glance() and augment() work on simplex_fast fits", {
  skip_if_not_installed("generics")

  set.seed(807)
  n <- 250L
  dat <- data.frame(
    x1 = rnorm(n),
    x2 = rbinom(n, 1L, 0.5),
    z1 = rnorm(n)
  )
  dat$y <- rsimplex(
    n,
    simplex_linkinv(0.15 + 0.65 * dat$x1 - 0.35 * dat$x2, "logit"),
    exp(-0.4 + 0.35 * dat$z1)
  )
  fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, n_threads = 1L)

  # tidy() via generics
  td <- generics::tidy(fit)
  expect_s3_class(td, "data.frame")
  expect_identical(names(td), c("component", "term", "estimate", "std.error",
                                "statistic", "p.value"))
  expect_identical(td$component, c("mean", "mean", "mean", "dispersion", "dispersion"))
  expect_identical(td$term, c("(Intercept)", "x1", "x2", "(Intercept)", "z1"))
  expect_equal(td$estimate, unname(fit$par), tolerance = 1e-12)
  expect_equal(td$std.error, unname(fit$standard_errors), tolerance = 1e-12)
  expect_equal(td$statistic, td$estimate / td$std.error, tolerance = 1e-12)
  expect_equal(td$p.value, 2 * stats::pnorm(abs(td$statistic), lower.tail = FALSE),
               tolerance = 1e-12)

  # conf.int + conf.level
  td_ci <- generics::tidy(fit, conf.int = TRUE, conf.level = 0.90)
  ci90 <- confint(fit, level = 0.90)
  expect_true(all(c("conf.low", "conf.high") %in% names(td_ci)))
  expect_equal(td_ci$conf.low, unname(ci90[, 1L]), tolerance = 1e-12)
  expect_equal(td_ci$conf.high, unname(ci90[, 2L]), tolerance = 1e-12)

  # exponentiate = TRUE
  td_exp <- generics::tidy(fit, conf.int = TRUE, exponentiate = TRUE)
  expect_equal(td_exp$estimate, exp(unname(fit$par)), tolerance = 1e-12)
  ci95 <- confint(fit, level = 0.95)
  expect_equal(td_exp$conf.low, exp(unname(ci95[, 1L])), tolerance = 1e-12)
  expect_equal(td_exp$conf.high, exp(unname(ci95[, 2L])), tolerance = 1e-12)

  # inference = FALSE -> NA SE/CI without error
  fit_noinf <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat,
                              inference = FALSE, n_threads = 1L)
  td_noinf <- generics::tidy(fit_noinf, conf.int = TRUE)
  expect_true(all(is.na(td_noinf$std.error)))
  expect_true(all(is.na(td_noinf$statistic)))
  expect_true(all(is.na(td_noinf$p.value)))
  expect_true(all(is.na(td_noinf$conf.low)))
  expect_true(all(is.na(td_noinf$conf.high)))

  # Aliased model
  dat_al <- dat
  dat_al$x_dup <- 2 * dat_al$x1
  expect_warning(
    fit_al <- fastsimplexreg(y ~ x1 + x_dup | z1, data = dat_al, n_threads = 1L),
    "rank deficient"
  )
  td_al <- generics::tidy(fit_al, conf.int = TRUE)
  row_dup <- td_al[td_al$term == "x_dup", ]
  expect_true(is.na(row_dup$estimate))
  expect_true(is.na(row_dup$std.error))
  expect_true(is.na(row_dup$conf.low))

  # glance()
  gl <- generics::glance(fit)
  expect_s3_class(gl, "data.frame")
  expect_identical(nrow(gl), 1L)
  expect_identical(names(gl), c("pseudo.r.squared", "logLik", "AIC", "BIC",
                                "deviance", "df.residual", "nobs"))
  expect_equal(gl$pseudo.r.squared, fit$pseudo.r.squared, tolerance = 1e-12)
  expect_equal(gl$logLik, as.numeric(logLik(fit)), tolerance = 1e-12)
  expect_equal(gl$AIC, AIC(fit), tolerance = 1e-12)
  expect_equal(gl$BIC, BIC(fit), tolerance = 1e-12)
  expect_equal(gl$deviance, deviance(fit), tolerance = 1e-12)
  expect_identical(gl$df.residual, as.integer(fit$df.residual))
  expect_identical(gl$nobs, as.integer(nobs(fit)))

  # augment() default (model.frame), explicit data, and residual/predict types
  aug <- generics::augment(fit)
  expect_s3_class(aug, "data.frame")
  expect_identical(nrow(aug), n)
  expect_true(all(c(".fitted", ".fitted.dispersion", ".resid", ".hat", ".cooksd") %in% names(aug)))
  expect_equal(aug$.fitted, unname(fitted(fit)), tolerance = 1e-12)
  expect_equal(aug$.fitted.dispersion, unname(fitted(fit, "dispersion")), tolerance = 1e-12)
  expect_equal(aug$.resid, unname(residuals(fit, "quantile")), tolerance = 1e-12)
  expect_equal(aug$.hat, unname(hatvalues(fit)), tolerance = 1e-12)
  expect_equal(aug$.cooksd, unname(cooks.distance(fit)), tolerance = 1e-12)

  aug_p <- generics::augment(fit, data = dat, type.predict = "link",
                             type.residuals = "pearson")
  expect_equal(aug_p$.fitted, unname(predict(fit, type = "link")$mean), tolerance = 1e-12)
  expect_equal(aug_p$.resid, unname(residuals(fit, "pearson")), tolerance = 1e-12)

  # augment() with newdata
  nd <- dat[1:6, c("x1", "x2", "z1")]
  aug_nd <- generics::augment(fit, newdata = nd)
  expect_identical(nrow(aug_nd), 6L)
  expect_equal(aug_nd$.fitted, unname(predict(fit, newdata = nd, type = "response")),
               tolerance = 1e-12)
  expect_equal(aug_nd$.fitted.dispersion,
               unname(predict(fit, newdata = nd, type = "dispersion")),
               tolerance = 1e-12)
  expect_false(any(c(".resid", ".hat", ".cooksd") %in% names(aug_nd)))

  aug_nd_link <- generics::augment(fit, newdata = nd, type.predict = "link")
  expect_equal(aug_nd_link$.fitted,
               unname(predict(fit, newdata = nd, type = "link")$mean),
               tolerance = 1e-12)

  aug_nd_disp <- generics::augment(fit, newdata = nd, type.predict = "dispersion")
  expect_equal(aug_nd_disp$.fitted,
               unname(predict(fit, newdata = nd, type = "dispersion")),
               tolerance = 1e-12)

  # augment() with na.exclude: both full data (padded) and model.frame (complete)
  dat_na <- dat
  dat_na$x1[c(3L, 17L)] <- NA_real_
  fit_ex <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat_na,
                           na.action = stats::na.exclude, n_threads = 1L)
  aug_ex_full <- generics::augment(fit_ex, data = dat_na)
  expect_identical(nrow(aug_ex_full), n)
  expect_identical(which(is.na(aug_ex_full$.fitted)), c(3L, 17L))
  expect_identical(which(is.na(aug_ex_full$.resid)), c(3L, 17L))
  expect_identical(which(is.na(aug_ex_full$.hat)), c(3L, 17L))

  aug_ex_mf <- generics::augment(fit_ex)
  expect_identical(nrow(aug_ex_mf), n - 2L)
  expect_false(anyNA(aug_ex_mf$.fitted))
  expect_false(anyNA(aug_ex_mf$.resid))

  # Error handling in augment()
  expect_error(generics::augment(fit, data = dat[1:10, ]), "rows")
  fit_nomod <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat,
                              model = FALSE, n_threads = 1L)
  expect_error(generics::augment(fit_nomod), "model = TRUE")

  # broom dispatch matches generics identically
  if (requireNamespace("broom", quietly = TRUE)) {
    expect_identical(broom::tidy(fit, conf.int = TRUE),
                     generics::tidy(fit, conf.int = TRUE))
    expect_identical(broom::glance(fit), generics::glance(fit))
    expect_identical(broom::augment(fit), generics::augment(fit))
  }
})

test_that("generics and broom tidy(), glance() and augment() work on simplex_fast_mixed fits", {
  skip_if_not_installed("generics")

  set.seed(808)
  J <- 26L; nj <- 8L; nm <- J * nj
  g <- factor(rep(seq_len(J), each = nj))
  x1 <- rnorm(nm)
  z1 <- rnorm(nm)
  B2 <- cbind(rnorm(J, 0, 0.55), rnorm(J, 0, 0.35))
  dm <- data.frame(
    g = g,
    x1 = x1,
    z1 = z1,
    y = rsimplex(
      nm,
      simplex_linkinv(0.15 + 0.55 * x1 + B2[g, 1] + B2[g, 2] * x1, "logit"),
      exp(-0.35 + 0.3 * z1)
    )
  )

  mfit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 + x1 | g, data = dm,
                              nAGQ = 5L, n_threads = 1L)

  # tidy(): both fixed and ran_pars
  td <- generics::tidy(mfit, conf.int = TRUE)
  expect_s3_class(td, "data.frame")
  expect_identical(names(td), c("effect", "component", "group", "term",
                                "estimate", "std.error", "statistic",
                                "p.value", "conf.low", "conf.high"))

  td_fix <- td[td$effect == "fixed", ]
  expect_identical(td_fix$component, c("mean", "mean", "dispersion", "dispersion"))
  expect_identical(td_fix$term, c("(Intercept)", "x1", "(Intercept)", "z1"))
  expect_true(all(is.na(td_fix$group)))
  expect_equal(td_fix$estimate, unname(coef(mfit)), tolerance = 1e-12)
  ci_fix <- confint(mfit, parm = 1:4)
  expect_equal(td_fix$conf.low, unname(ci_fix[, 1L]), tolerance = 1e-12)
  expect_equal(td_fix$conf.high, unname(ci_fix[, 2L]), tolerance = 1e-12)

  td_re <- td[td$effect == "ran_pars", ]
  expect_identical(td_re$component, rep("random", 3L))
  expect_identical(td_re$group, rep("g", 3L))
  expect_identical(td_re$term, c("sd__(Intercept)", "sd__x1", "cor__(Intercept).x1"))
  vc_m <- VarCorr(mfit)
  expect_equal(td_re$estimate[1:2], unname(attr(vc_m, "stddev")), tolerance = 1e-12)
  expect_equal(td_re$estimate[3L], unname(attr(vc_m, "correlation")[2L, 1L]),
               tolerance = 1e-12)
  expect_true(all(is.na(td_re$std.error)))
  expect_true(all(is.na(td_re$statistic)))
  expect_true(all(is.na(td_re$p.value)))
  expect_true(all(is.na(td_re$conf.low)))
  expect_true(all(is.na(td_re$conf.high)))

  # Single-effect filtering
  expect_identical(unique(generics::tidy(mfit, effects = "fixed")$effect), "fixed")
  expect_identical(unique(generics::tidy(mfit, effects = "ran_pars")$effect), "ran_pars")

  # exponentiate = TRUE exponentiates fixed effects ONLY, not ran_pars
  td_exp <- generics::tidy(mfit, conf.int = TRUE, exponentiate = TRUE)
  expect_equal(td_exp$estimate[td_exp$effect == "fixed"],
               exp(unname(coef(mfit))), tolerance = 1e-12)
  expect_equal(td_exp$estimate[td_exp$effect == "ran_pars"],
               td_re$estimate, tolerance = 1e-12)

  # inference = FALSE on mixed fit
  mfit_noinf <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm,
                                    nAGQ = 5L, n_threads = 1L, inference = FALSE)
  td_m_noinf <- generics::tidy(mfit_noinf, conf.int = TRUE)
  expect_true(all(is.na(td_m_noinf$std.error)))
  expect_true(all(is.na(td_m_noinf$conf.low)))

  # Aliased mixed fit
  dm_al <- dm
  dm_al$x_dup <- 3 * dm_al$x1
  expect_warning(
    mfit_al <- fastsimplexregmixed(y ~ x1 + x_dup | z1, random = ~ 1 | g,
                                   data = dm_al, nAGQ = 5L, n_threads = 1L),
    "rank deficient"
  )
  td_mal <- generics::tidy(mfit_al, conf.int = TRUE)
  row_mdup <- td_mal[td_mal$effect == "fixed" & td_mal$term == "x_dup", ]
  expect_true(is.na(row_mdup$estimate))
  expect_true(is.na(row_mdup$std.error))
  expect_true(is.na(row_mdup$conf.low))

  # glance()
  gl <- generics::glance(mfit)
  expect_s3_class(gl, "data.frame")
  expect_identical(nrow(gl), 1L)
  expect_identical(names(gl), c("pseudo.r.squared", "logLik", "AIC", "BIC",
                                "deviance", "df.residual", "nobs",
                                "ngrps", "nAGQ"))
  expect_equal(gl$pseudo.r.squared, mfit$pseudo.r.squared, tolerance = 1e-12)
  expect_equal(gl$logLik, as.numeric(logLik(mfit)), tolerance = 1e-12)
  expect_equal(gl$AIC, AIC(mfit), tolerance = 1e-12)
  expect_equal(gl$BIC, BIC(mfit), tolerance = 1e-12)
  expect_equal(gl$deviance, deviance(mfit), tolerance = 1e-12)
  expect_identical(gl$df.residual, as.integer(mfit$df.residual))
  expect_identical(gl$nobs, as.integer(nobs(mfit)))
  expect_identical(gl$ngrps, as.integer(ngrps(mfit)))
  expect_identical(gl$nAGQ, as.integer(mfit$nAGQ))

  # augment() conditional vs population-level (re.form = NA)
  aug_c <- generics::augment(mfit)
  expect_identical(nrow(aug_c), nm)
  expect_true(all(c(".fitted", ".fitted.dispersion", ".resid") %in% names(aug_c)))
  expect_false(any(c(".hat", ".cooksd") %in% names(aug_c)))
  expect_equal(aug_c$.fitted, unname(fitted(mfit)), tolerance = 1e-12)
  expect_equal(aug_c$.resid, unname(residuals(mfit, "quantile")), tolerance = 1e-12)

  aug_pop <- generics::augment(mfit, re.form = NA)
  expect_equal(aug_pop$.fitted, unname(predict(mfit, re.form = NA)), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(aug_c$.fitted, aug_pop$.fitted)))

  # augment() with newdata & re.form
  nd <- dm[1:5, c("g", "x1", "z1")]
  aug_nd_c <- generics::augment(mfit, newdata = nd)
  aug_nd_p <- generics::augment(mfit, newdata = nd, re.form = NA)
  expect_equal(aug_nd_c$.fitted, unname(predict(mfit, newdata = nd)), tolerance = 1e-12)
  expect_equal(aug_nd_p$.fitted, unname(predict(mfit, newdata = nd, re.form = NA)),
               tolerance = 1e-12)
  expect_equal(aug_nd_c$.fitted.dispersion,
               unname(predict(mfit, newdata = nd, type = "dispersion")),
               tolerance = 1e-12)
  expect_false(".resid" %in% names(aug_nd_c))

  # na.exclude alignment on mixed fit
  dm_na <- dm
  dm_na$x1[c(2L, 15L)] <- NA_real_
  mfit_ex <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dm_na,
                                 nAGQ = 5L, n_threads = 1L, inference = FALSE,
                                 na.action = stats::na.exclude)
  aug_mex_full <- generics::augment(mfit_ex, data = dm_na, re.form = NA)
  expect_identical(nrow(aug_mex_full), nm)
  expect_identical(which(is.na(aug_mex_full$.fitted)), c(2L, 15L))
  expect_identical(which(is.na(aug_mex_full$.resid)), c(2L, 15L))

  aug_mex_mf <- generics::augment(mfit_ex, re.form = NA)
  expect_identical(nrow(aug_mex_mf), nm - 2L)
  expect_false(anyNA(aug_mex_mf$.fitted))

  # broom dispatch matches generics identically
  if (requireNamespace("broom", quietly = TRUE)) {
    expect_identical(broom::tidy(mfit, conf.int = TRUE),
                     generics::tidy(mfit, conf.int = TRUE))
    expect_identical(broom::glance(mfit), generics::glance(mfit))
    expect_identical(broom::augment(mfit, re.form = NA),
                     generics::augment(mfit, re.form = NA))
  }
})
