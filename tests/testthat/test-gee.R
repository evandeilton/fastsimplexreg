# Tests for longitudinal score-based simplex GEE regression (fastsimplexgee)
# and all S3 methods for class "simplex_gee".

# Helper: simulate longitudinal simplex data with exact marginal Simplex(mu, phi)
# distribution and Gaussian-copula within-cluster correlation.
sim_longitudinal_simplex <- function(M = 60L, ni = 5L, corr = "Exc", alpha = 0.5,
                                     beta = c(0.2, 0.6), gamma = c(-0.3, 0.3),
                                     irregular = FALSE, seed = 601L) {
  set.seed(seed)
  N <- M * ni
  subject <- factor(rep(seq_len(M), each = ni))
  if (irregular) {
    gaps <- matrix(stats::rexp(M * (ni - 1L), rate = 1.2) + 0.3, M, ni - 1L)
    t_mat <- cbind(0, t(apply(gaps, 1L, cumsum)))
    visit <- as.numeric(t(t_mat))
  } else {
    visit <- rep(seq_len(ni), times = M)
  }
  x1 <- stats::rnorm(N)
  z1 <- stats::rnorm(N)
  mu <- simplex_linkinv(beta[1L] + beta[2L] * x1, "logit")
  phi <- exp(gamma[1L] + gamma[2L] * z1)

  y <- numeric(N)
  for (m in seq_len(M)) {
    idx <- ((m - 1L) * ni + 1L):(m * ni)
    tm <- visit[idx]
    if (corr == "Ind") {
      R <- diag(ni)
    } else if (corr == "Exc") {
      R <- matrix(alpha, ni, ni)
      diag(R) <- 1.0
    } else if (corr == "AR1") {
      R <- alpha^abs(outer(seq_len(ni), seq_len(ni), "-"))
    } else {
      R <- alpha^abs(outer(tm, tm, "-"))
    }
    L <- t(chol(R))
    u <- stats::pnorm(as.numeric(L %*% stats::rnorm(ni)))
    u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
    y[idx] <- qsimplex(u, mu = mu[idx], phi = phi[idx])
  }

  data.frame(subject = subject, visit = visit, x1 = x1, z1 = z1, y = y)
}

# ---------------------------------------------------------------------------
# 1. Core estimation: Ind vs MLE, Exc/AR1/CAR1 recovery, robust vs naive SEs, 1t vs 2t
# ---------------------------------------------------------------------------

test_that("fastsimplexgee(corr = 'Ind') matches fastsimplexreg() MLE and 1t matches 2t", {
  dat <- sim_longitudinal_simplex(M = 45L, ni = 4L, corr = "Ind", alpha = 0, seed = 601L)

  fit_mle <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
  fit_ind <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                            data = dat, corr = "Ind", n_threads = 1L)
  fit_ind2 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                             data = dat, corr = "Ind", n_threads = 2L)

  expect_s3_class(fit_ind, "simplex_gee")
  expect_equal(fit_ind$convergence, 0L)
  expect_equal(fit_ind$alpha, 0)
  expect_equal(unname(coef(fit_ind)), unname(coef(fit_mle)), tolerance = 1e-7)
  expect_equal(unname(coef(fit_ind2)), unname(coef(fit_ind)), tolerance = 1e-10)
  expect_equal(unname(vcov(fit_ind2)), unname(vcov(fit_ind)), tolerance = 1e-10)
  expect_true(is.finite(fit_ind$QIC) && is.finite(fit_ind$QICu))
})

test_that("fastsimplexgee() recovers beta, gamma, alpha for Exc, AR1, and CAR1 and separates robust vs naive SEs", {
  beta_true <- c(0.2, 0.6)
  gamma_true <- c(-0.3, 0.3)

  # Exchangeable
  dat_exc <- sim_longitudinal_simplex(M = 70L, ni = 5L, corr = "Exc", alpha = 0.55,
                                      beta = beta_true, gamma = gamma_true, seed = 602L)
  fit_exc <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                            data = dat_exc, corr = "Exc", n_threads = 1L)
  fit_exc2 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                             data = dat_exc, corr = "Exc", n_threads = 2L)
  expect_equal(fit_exc$convergence, 0L)
  expect_lt(max(abs(unname(coef(fit_exc, model = "mean")) - beta_true)), 0.20)
  expect_lt(max(abs(unname(coef(fit_exc, model = "dispersion")) - gamma_true)), 0.25)
  expect_gt(fit_exc$alpha, 0.25)
  expect_lt(fit_exc$alpha, 0.85)
  expect_equal(unname(coef(fit_exc2)), unname(coef(fit_exc)), tolerance = 1e-8)
  expect_equal(fit_exc2$alpha, fit_exc$alpha, tolerance = 1e-8)

  # Under strong cluster correlation, Ind naive SE understates intercept uncertainty
  # compared to cluster-robust sandwich SE
  fit_ind_corr <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                                 data = dat_exc, corr = "Ind", n_threads = 1L)
  se_rob <- sqrt(diag(vcov(fit_ind_corr, type = "robust")))
  se_nai <- sqrt(diag(vcov(fit_ind_corr, type = "naive")))
  expect_gt(se_rob[["(Intercept)"]], se_nai[["(Intercept)"]] * 1.15)
  expect_false(isTRUE(all.equal(se_rob, se_nai)))

  # AR1
  dat_ar1 <- sim_longitudinal_simplex(M = 70L, ni = 5L, corr = "AR1", alpha = 0.65,
                                      beta = beta_true, gamma = gamma_true, seed = 603L)
  fit_ar1 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                            data = dat_ar1, corr = "AR1", n_threads = 1L)
  expect_equal(fit_ar1$convergence, 0L)
  expect_lt(max(abs(unname(coef(fit_ar1, model = "mean")) - beta_true)), 0.20)
  expect_lt(max(abs(unname(coef(fit_ar1, model = "dispersion")) - gamma_true)), 0.25)
  expect_gt(fit_ar1$alpha, 0.30)
  expect_lt(fit_ar1$alpha, 0.90)

  # CAR1 with irregular spacing
  dat_car1 <- sim_longitudinal_simplex(M = 70L, ni = 5L, corr = "CAR1", alpha = 0.60,
                                       beta = beta_true, gamma = gamma_true,
                                       irregular = TRUE, seed = 604L)
  fit_car1 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                             data = dat_car1, corr = "CAR1", n_threads = 1L)
  fit_car1_2 <- fastsimplexgee(y ~ x1 | z1, id = subject, time = visit,
                               data = dat_car1, corr = "CAR1", n_threads = 2L)
  expect_equal(fit_car1$convergence, 0L)
  expect_lt(max(abs(unname(coef(fit_car1, model = "mean")) - beta_true)), 0.20)
  expect_gt(fit_car1$alpha, 0.20)
  expect_lt(fit_car1$alpha, 0.92)
  expect_equal(unname(coef(fit_car1_2)), unname(coef(fit_car1)), tolerance = 1e-8)
})

# ---------------------------------------------------------------------------
# 2. Links, dispersion links, offsets, weights, subset, na.exclude, aliased, control
# ---------------------------------------------------------------------------

test_that("fastsimplexgee() handles links, link.phi, offsets, weights, subset, na.exclude, aliased, and control", {
  dat <- sim_longitudinal_simplex(M = 35L, ni = 4L, corr = "Exc", alpha = 0.4, seed = 605L)
  dat$zpos <- stats::runif(nrow(dat), 0.2, 1.0)
  dat$off_m <- stats::rnorm(nrow(dat), 0, 0.15)
  dat$off_p <- stats::rnorm(nrow(dat), 0, 0.1)
  dat$w <- sample(1:3, nrow(dat), replace = TRUE)
  dat$x_dup <- dat$x1

  # Cauchit mean link + sqrt dispersion link + control
  ctrl <- fastsimplexreg.control(maxit = 120L, n_threads = 2L)
  fit_cs <- fastsimplexgee(
    y ~ x1 | zpos, id = subject, time = visit, data = dat,
    corr = "Exc", link = "cauchit", link.phi = "sqrt", control = ctrl
  )
  expect_equal(fit_cs$convergence, 0L)
  expect_equal(fit_cs$link$mean, "cauchit")
  expect_equal(fit_cs$link$dispersion, "sqrt")
  expect_equal(fit_cs$n_threads, 2L)

  # Offsets + weights + subset + na.exclude
  dat_na <- dat
  dat_na$x1[c(2L, 17L)] <- NA
  fit_off <- fastsimplexgee(
    y ~ x1 + offset(off_m) | z1 + offset(off_p),
    id = subject, time = visit, data = dat_na,
    corr = "AR1", weights = w, subset = visit <= 3L,
    na.action = na.exclude, n_threads = 1L
  )
  expect_equal(fit_off$convergence, 0L)
  n_sub <- sum(dat_na$visit <= 3L)
  expect_length(fitted(fit_off), n_sub)
  expect_length(weights(fit_off), n_sub)
  expect_true(any(is.na(fitted(fit_off))))
  expect_true(all(is.na(weights(fit_off)[is.na(fitted(fit_off))])))

  # Aliased column reported as NA
  fit_al <- suppressWarnings(fastsimplexgee(
    y ~ x1 + x_dup | z1, id = subject, time = visit, data = dat,
    corr = "Exc", n_threads = 1L
  ))
  expect_true(is.na(coef(fit_al)[["x_dup"]]))
  expect_true(is.na(fit_al$standard_errors[["x_dup"]]))
  expect_equal(nrow(vcov(fit_al)), 4L)
})

# ---------------------------------------------------------------------------
# 3. Complete S3 method coverage for "simplex_gee"
# ---------------------------------------------------------------------------

test_that("all S3 methods work cleanly on simplex_gee objects", {
  dat <- sim_longitudinal_simplex(M = 35L, ni = 5L, corr = "AR1", alpha = 0.45, seed = 606L)
  rownames(dat) <- paste0("row_", seq_len(nrow(dat)))
  fit <- fastsimplexgee(
    y ~ poly(x1, 2) | z1, id = subject, time = visit,
    data = dat, corr = "AR1", n_threads = 1L
  )
  expect_equal(fit$convergence, 0L)

  # coef, vcov, confint
  expect_length(coef(fit), 5L)
  expect_length(coef(fit, model = "mean"), 3L)
  expect_length(coef(fit, model = "dispersion"), 2L)
  expect_equal(dim(vcov(fit, type = "robust", model = "all")), c(5L, 5L))
  expect_equal(dim(vcov(fit, type = "naive", model = "mean")), c(3L, 3L))
  expect_equal(dim(vcov(fit, type = "robust", model = "dispersion")), c(2L, 2L))

  ci_r <- confint(fit, type = "robust")
  ci_n <- confint(fit, type = "naive", parm = 1:3, level = 0.90)
  expect_equal(dim(ci_r), c(5L, 2L))
  expect_equal(dim(ci_n), c(3L, 2L))

  # fitted, residuals (all 7 types), deviance
  expect_length(fitted(fit, model = "mean"), nrow(dat))
  expect_length(fitted(fit, model = "dispersion"), nrow(dat))
  for (rt in c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor", "adjvar")) {
    r <- residuals(fit, type = rt)
    expect_length(r, nrow(dat))
    expect_true(all(is.finite(r)))
  }
  expect_gt(deviance(fit, type = "unscaled"), 0)
  expect_gt(deviance(fit, type = "scaled"), 0)

  # predict: predvars poly(), submodel-only, rownames preserved
  nd_mean <- data.frame(x1 = c(-0.8, 0.2, 1.1), row.names = c("n1", "n2", "n3"))
  p_m <- predict(fit, newdata = nd_mean, type = "response")
  expect_equal(names(p_m), c("n1", "n2", "n3"))
  expect_true(all(p_m > 0 & p_m < 1))
  # Verify poly() predvars match in-sample rows
  p_ins <- predict(fit, newdata = dat[1:5, ], type = "both")
  expect_equal(p_ins$mu, unname(fitted(fit)[1:5]), tolerance = 1e-12)
  expect_equal(p_ins$phi, unname(fitted(fit, model = "dispersion")[1:5]), tolerance = 1e-12)
  expect_equal(rownames(p_ins), rownames(dat)[1:5])

  nd_disp <- data.frame(z1 = c(-0.5, 0.5), row.names = c("d1", "d2"))
  p_d <- predict(fit, newdata = nd_disp, type = "dispersion")
  expect_equal(names(p_d), c("d1", "d2"))
  expect_true(all(p_d > 0))

  p_lk <- predict(fit, newdata = dat[1:3, ], type = "link")
  expect_named(p_lk, c("mean", "dispersion"))

  # nobs, ngrps (+ lme4 coexistence), formula, terms, model.frame, model.matrix, weights, update
  expect_equal(nobs(fit), nrow(dat))
  expect_equal(ngrps(fit), 35L)
  if (requireNamespace("lme4", quietly = TRUE)) {
    expect_equal(lme4::ngrps(fit), 35L)
  }
  expect_true(inherits(formula(fit), "formula"))
  expect_true(inherits(terms(fit, model = "mean"), "terms"))
  expect_true(inherits(terms(fit, model = "dispersion"), "terms"))
  expect_equal(nrow(model.frame(fit)), nrow(dat))
  expect_equal(ncol(model.matrix(fit, model = "mean")), 3L)
  expect_equal(ncol(model.matrix(fit, model = "dispersion")), 2L)
  expect_null(weights(fit))

  fit_upd <- update(fit, corr = "Exc")
  expect_s3_class(fit_upd, "simplex_gee")
  expect_equal(fit_upd$corr, "Exc")

  # print and summary
  expect_true(any(grepl("AR1", capture.output(print(fit)), fixed = TRUE)))
  s_rob <- summary(fit, type = "robust")
  s_nai <- summary(fit, type = "naive")
  expect_s3_class(s_rob, "summary.simplex_gee")
  expect_true(any(grepl("robust", capture.output(print(s_rob)), fixed = TRUE)))
  expect_true(any(grepl("naive", capture.output(print(s_nai)), fixed = TRUE)))

  # plot(which = 1:5) including Panel 5 ACF plot (without creating Rplots.pdf)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    p5 <- plot(fit, which = 5L)
    expect_s3_class(p5, "ggplot")
    p_all <- plot(fit, which = 1:5)
    expect_true(inherits(p_all, "ggplot") || inherits(p_all, "patchwork") || is.list(p_all))
  }

  # generics and broom tidiers
  if (requireNamespace("generics", quietly = TRUE)) {
    td <- generics::tidy(fit, conf.int = TRUE, se.type = "robust")
    td_exp <- generics::tidy(fit, conf.int = TRUE, exponentiate = TRUE, se.type = "naive")
    gl <- generics::glance(fit)
    ag <- generics::augment(fit)
    ag_new <- generics::augment(fit, newdata = dat[1:4, ])

    expect_equal(nrow(td), 5L)
    expect_true(all(c("component", "term", "estimate", "std.error",
                      "statistic", "p.value", "conf.low", "conf.high") %in% names(td)))
    expect_equal(td_exp$estimate, exp(td$estimate), tolerance = 1e-12)
    expect_equal(nrow(gl), 1L)
    expect_equal(gl$corr, "AR1")
    expect_equal(gl$ngrps, 35L)
    expect_equal(nrow(ag), nrow(dat))
    expect_true(all(c(".fitted", ".fitted.dispersion", ".resid") %in% names(ag)))
    expect_equal(nrow(ag_new), 4L)
  }
  if (requireNamespace("broom", quietly = TRUE)) {
    expect_equal(nrow(broom::tidy(fit)), 5L)
    expect_equal(nrow(broom::glance(fit)), 1L)
    expect_equal(nrow(broom::augment(fit)), nrow(dat))
  }
})

# ---------------------------------------------------------------------------
# 4. Input validation
# ---------------------------------------------------------------------------

test_that("fastsimplexgee() validates inputs and rejects invalid configurations", {
  dat <- sim_longitudinal_simplex(M = 10L, ni = 3L, corr = "Ind", alpha = 0, seed = 607L)

  # Single cluster (J < 2)
  dat1 <- dat
  dat1$one_grp <- factor("only")
  expect_error(
    fastsimplexgee(y ~ x1, id = one_grp, data = dat1),
    "at least 2 clusters"
  )

  # CAR1 without time or with non-numeric time
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, data = dat, corr = "CAR1"),
    "time"
  )
  dat$t_chr <- as.character(dat$visit)
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, time = t_chr, data = dat, corr = "CAR1"),
    "numeric"
  )

  # na.pass with NA in predictors
  dat_na <- dat
  dat_na$x1[1L] <- NA
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, data = dat_na, na.action = na.pass),
    "Missing values"
  )

  # Empty subset
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, data = dat, subset = x1 > 1e6),
    "0"
  )

  # Invalid corr
  expect_error(
    fastsimplexgee(y ~ x1, id = subject, data = dat, corr = "Unstructured")
  )
})
