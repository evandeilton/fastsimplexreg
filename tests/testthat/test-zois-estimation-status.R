# Boundary submodels, calibration panel, delta-method standard errors and
# residual conventions of the zero/one-inflated fits.

quiet <- function(expr) suppressWarnings(expr)

zois_data <- function(seed = 71, n = 400L) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = gl(4, n / 4))
  mu <- pnorm(0.2 + 0.4 * d$x)
  e0 <- -1.6 + 0.6 * d$x
  e1 <- -1.9 - 0.5 * d$z
  den <- 1 + exp(e0) + exp(e1)
  u <- runif(n)
  d$y <- ifelse(u < exp(e0) / den, 0,
                ifelse(u > 1 - exp(e1) / den, 1, rsimplex(n, mu, exp(0.2 + 0.3 * d$z))))
  d
}


test_that("the calibration panel shows a misspecified boundary submodel", {
  skip_if_not_installed("ggplot2")
  set.seed(72)
  n <- 3000L
  x <- rnorm(n)
  p0 <- plogis(-2 + 1.2 * x^2)
  y <- ifelse(runif(n) < p0, 0, rsimplex(n, plogis(0.3 * x), 1))
  d <- data.frame(x = x, y = y)
  panel <- function(fit) {
    as.data.frame(asNamespace("fastsimplexreg")$.simplex_zois_boundary_panel(fit)$data)
  }
  bad <- panel(fastsimplexzois(y ~ x | 1 | x, data = d, n_threads = 1L))
  good <- panel(fastsimplexzois(y ~ x | 1 | x + I(x^2), data = d, n_threads = 1L))
  expect_true(all(c("predicted", "observed", "lower", "upper", "class") %in% names(bad)))
  expect_gt(nrow(bad), 5L)
  expect_gt(max(abs(bad$observed - bad$predicted)), 0.15)
  expect_lt(max(abs(good$observed - good$predicted)), 0.1)
  # The bins partition the sample, so the totals still satisfy the score.
  expect_equal(sum(bad$n * bad$observed), sum(bad$n * bad$predicted), tolerance = 1e-8)

  # An intercept-only part has a single fitted probability, hence one bin.
  one <- panel(fastsimplexzois(y ~ x | 1 | 1, data = d, n_threads = 1L))
  expect_identical(nrow(one), 1L)
})


test_that("separated boundary submodels are reported", {
  set.seed(3)
  n <- 300L
  d <- data.frame(x = rnorm(n), g = gl(3, 100))
  yi <- rsimplex(n, plogis(0.2 + 0.5 * d$x), 1)
  d$y1 <- ifelse(d$x < -1, 0, yi)
  expect_warning(f1 <- fastsimplexzois(y1 ~ x | 1 | x, data = d), "separated")
  expect_gt(f1$n_separated[["zero"]], 0L)
  d$y2 <- ifelse(d$g == "3" | runif(n) < 0.1, 0, yi)
  expect_warning(fastsimplexzois(y2 ~ x | 1 | g, data = d), "Firth")
  # A regular fit gives no such warning.
  expect_no_warning(fastsimplexzois(y ~ x | z | x | z, data = zois_data()))
})


test_that("predict(se.fit = TRUE) equals the numerical delta method", {
  skip_if_not_installed("numDeriv")
  d <- zois_data()
  d$off <- 0.1 * d$z
  check <- function(fit, nd, types) {
    V <- vcov(fit)
    est <- !fit$aliased
    k <- vapply(fit$coefficients, length, integer(1))
    at <- function(theta, type) {
      obj <- fit
      obj$par[est] <- theta
      obj$coefficients <- relist(unname(obj$par), fit$coefficients[k > 0L])
      predict(obj, newdata = nd, type = type)
    }
    for (type in types) {
      J <- numDeriv::jacobian(at, unname(fit$par[est]), type = type)
      pr <- predict(fit, newdata = nd, type = type, se.fit = TRUE)
      expect_equal(unname(pr$fit), unname(predict(fit, newdata = nd, type = type)))
      expect_equal(unname(pr$se.fit), sqrt(rowSums((J %*% V) * J)), tolerance = 1e-6)
    }
  }
  nd <- data.frame(x = c(-2, 0, 1.5), z = c(1, -1, 0.3), off = c(0.1, 0, -0.2))
  all_types <- c("response", "mean", "dispersion", "zero", "one")
  for (lk in c("logit", "probit", "cloglog", "neglog", "cauchit")) {
    fit <- fastsimplexzois(y ~ x + offset(off) | z | x | z, data = d, link = lk,
                           link.phi = if (lk == "probit") "sqrt" else "log")
    check(fit, nd, if (lk == "logit") all_types else c("response", "mean", "dispersion"))
  }
  # One boundary class and an aliased covariate.
  d0 <- d[d$y < 1, ]
  d0$x2 <- 2 * d0$x
  f0 <- quiet(fastsimplexzois(y ~ x + x2 | z | x, data = d0))
  check(f0, transform(nd, x2 = 2 * x), c("response", "zero"))
  d1 <- d[d$y > 0, ]
  f1 <- fastsimplexzois(y ~ x | z | 1 | z, data = d1)
  check(f1, nd, c("response", "one"))

  # In-sample and newdata agree, including rows removed by na.exclude.
  d$x[3L] <- NA
  fa <- fastsimplexzois(y ~ x | z | x | z, data = d, na.action = na.exclude)
  p1 <- predict(fa, se.fit = TRUE)$se.fit
  p2 <- predict(fa, newdata = d, se.fit = TRUE)$se.fit
  expect_true(is.na(p1[3L]) && is.na(p2[3L]))
  expect_equal(unname(p1), unname(p2), tolerance = 1e-10)
  expect_error(predict(fa, type = "all", se.fit = TRUE), "se.fit")
  expect_error(predict(fastsimplexzois(y ~ x, data = d, inference = FALSE),
                       se.fit = TRUE))
})


test_that("boundary coefficients are labeled as baseline-category logits", {
  d <- zois_data()
  fit <- fastsimplexzois(y ~ x | z | x | z, data = d)
  expect_identical(fit$link$zero, "baseline-category logit")
  expect_output(print(fit), "log(pi0/pi_int)", fixed = TRUE)
  expect_output(print(summary(fit)), "log(pi1/pi_int)", fixed = TRUE)
  f0 <- fastsimplexzois(y ~ x | z | x, data = d[d$y < 1, ])
  expect_identical(f0$link$zero, "logit")
  # The linear predictor is log(pi0 / pi_int), not logit(pi0).
  pint <- 1 - fit$pi0 - fit$pi1
  expect_equal(fit$linear.predictors$zero, log(fit$pi0 / pint), tolerance = 1e-10)
})


test_that("formula parts keep their meaning whatever classes occur", {
  d <- zois_data()
  d1 <- d[d$y > 0, ]
  expect_error(fastsimplexzois(y ~ x | z | x, data = d1), "Part 3")
  expect_error(fastsimplexzois(y ~ x | z | x | z, data = d1), "Part 3")
  expect_error(fastsimplexzois(y ~ x | z | x | z, data = d[d$y < 1, ]), "Part 4")
  f1 <- fastsimplexzois(y ~ x | z | 1 | z, data = d1)
  expect_named(coef(f1, "one"), c("(Intercept)", "z"))
  expect_null(coef(f1, "zero"))
  f0 <- fastsimplexzois(y ~ x | z | x | 1, data = d[d$y < 1, ])
  expect_named(coef(f0, "zero"), c("(Intercept)", "x"))
})


test_that("boundary classes with zero total weight are absent", {
  d <- zois_data()
  w <- ifelse(d$y == 0, 0, 1)
  fw <- fastsimplexzois(y ~ x | z | 1 | z, data = d, weights = w)
  fs <- fastsimplexzois(y ~ x | z | 1 | z, data = d[w > 0, ])
  expect_false(fw$has_zero)
  expect_equal(unname(coef(fw)), unname(coef(fs)), tolerance = 1e-10)
  expect_identical(fw$n_boundary, fs$n_boundary)
  expect_identical(fw$df, fs$df)
  expect_identical(nobs(fw), nobs(fs))
  expect_identical(fw$df.residual, fs$df.residual)
  expect_equal(BIC(fw), BIC(fs), tolerance = 1e-12)
  expect_length(fitted(fw), nrow(d))
  expect_equal(nrow(simulate(fw, 1)), nrow(d))
})


test_that("residuals default to quantile residuals, standard normal at the true parameters", {
  d <- zois_data()
  fit <- fastsimplexzois(y ~ x | z | x | z, data = d)
  expect_equal(residuals(fit, seed = 9), residuals(fit, type = "quantile", seed = 9))
  expect_false(isTRUE(all.equal(residuals(fit, seed = 9), residuals(fit, "response"))))

  # Fit object carrying the generating parameters.
  set.seed(74)
  n <- 20000L
  x <- runif(n, -1, 1)
  mu <- plogis(0.3 + 0.8 * x)
  phi <- exp(0.4 * x)
  den <- 1 + exp(-1.5 + x) + exp(-1.8 - x)
  pi0 <- exp(-1.5 + x) / den
  pi1 <- exp(-1.8 - x) / den
  u <- runif(n)
  y <- ifelse(u < pi0, 0, ifelse(u > 1 - pi1, 1, rsimplex(n, mu, phi)))
  truth <- structure(
    list(y = y, mu = mu, dispersion.values = phi, pi0 = pi0, pi1 = pi1,
         fitted.values = pi1 + (1 - pi0 - pi1) * mu, n_threads = 1L),
    class = "simplex_zois")
  r <- fastsimplexreg:::.simplex_zois_resid_raw(truth, "quantile", seed = 1)
  expect_gt(stats::ks.test(r, "pnorm")$p.value, 0.01)
})


test_that("ZOIS REML fits warn in AIC and BIC", {
  d <- zois_data()
  fit <- fastsimplexzois(y ~ x | z | x | z, data = d, type = "REML")
  expect_warning(AIC(fit), "type = \"ML\"")
  expect_warning(BIC(fit), "REML")
  expect_no_warning(AIC(fastsimplexzois(y ~ x | z | x | z, data = d)))
})


test_that("profile intervals report the bound whose inner optimization fails", {
  prof <- fastsimplexreg:::.simplex_profile_1d
  # Nuisance gradient with the wrong sign above theta1 = 0: nlminb stops there
  # with a convergence failure and a finite, non-minimized objective.
  eval_bad <- function(th) {
    s <- if (th[1L] > 0) -1 else 1
    list(value = 0.5 * th[1L]^2 + 0.5 * (th[2L] - 2 * th[1L])^2, valid = TRUE,
         gradient = c(th[1L] - 2 * (th[2L] - 2 * th[1L]), s * (th[2L] - 2 * th[1L])))
  }
  expect_warning(
    ci <- prof(1L, c(0, 0), 0, 1, 0.95, eval_bad, par_name = "b1"),
    "upper bound for 'b1'"
  )
  expect_true(is.na(ci[2L]))
  expect_equal(ci[1L], qnorm(0.025), tolerance = 1e-4)

  # Errors raised by the objective are reported, not swallowed.
  eval_err <- function(th) {
    if (th[1L] < -0.5 && th[2L] != 0) stop("evaluation broke")
    list(value = 0.5 * th[1L]^2 + 0.5 * (th[2L] - 2 * th[1L])^2, valid = TRUE,
         gradient = c(th[1L] - 2 * (th[2L] - 2 * th[1L]), th[2L] - 2 * th[1L]))
  }
  expect_warning(
    ci2 <- prof(1L, c(0, 0), 0, 1, 0.95, eval_err, par_name = "b1"),
    "lower bound.*evaluation broke"
  )
  expect_true(is.na(ci2[1L]))
  expect_equal(ci2[2L], qnorm(0.975), tolerance = 1e-4)
})


test_that("fastsimplexreg() has no finite-difference step argument", {
  expect_false("hessian_rel_step" %in% names(formals(fastsimplexreg)))
  ctrl <- fastsimplexreg.control(hessian_rel_step = 1e-4)
  set.seed(75)
  d <- data.frame(x = rnorm(40))
  d$y <- rsimplex(40, plogis(0.3 * d$x), 1)
  expect_s3_class(fastsimplexreg(y ~ x, data = d, control = ctrl), "simplex_fast")
})


test_that("boundary convergence does not depend on the scale of the weights or covariates", {
  d <- zois_data()
  ref <- fastsimplexzois(y ~ x | z | x | z, data = d)
  for (ty in c("ML", "REML")) {
    f <- fastsimplexzois(y ~ x | z | x | z, data = d, weights = rep(1e12, nrow(d)), type = ty)
    expect_identical(f$convergence, 0L)
    expect_equal(unname(f$par), unname(ref$par), tolerance = 1e-7)
  }
  d$xs <- 1e9 * d$x
  f <- fastsimplexzois(y ~ xs | z | xs | z, data = d)
  expect_identical(f$convergence, 0L)
  expect_equal(unname(f$par) * c(1, 1e9, 1, 1, 1, 1e9, 1, 1), unname(ref$par),
               tolerance = 1e-7)
})


test_that("boundary columns estimable only from zero-weight rows are aliased", {
  set.seed(3)
  n <- 240L
  d <- data.frame(x = rnorm(n), g = factor(rep(c("a", "b", "c"), 80)))
  d$y <- rsimplex(n, plogis(0.3 + 0.5 * d$x), 1)
  d$y[sample(n, 50)] <- 0
  d$y[sample(n, 40)] <- 1
  d$w <- as.numeric(d$g != "c")
  expect_warning(f <- fastsimplexzois(y ~ x | 1 | g | g, data = d, weights = w),
                 "(zero)_gc, (one)_gc", fixed = TRUE)
  r <- fastsimplexzois(y ~ x | 1 | g | g, data = droplevels(subset(d, w > 0)))
  expect_true(is.na(coef(f, "zero")[["gc"]]) && is.na(coef(f, "one")[["gc"]]))
  expect_identical(f$df, r$df)
  expect_equal(AIC(f), AIC(r), tolerance = 1e-10)
  expect_equal(unname(f$par[!f$aliased]), unname(r$par), tolerance = 1e-8)
  expect_identical(nrow(simulate(f, 1)), n)
})


test_that("the reliability table keeps distinct fitted probabilities apart", {
  rel <- fastsimplexreg:::.simplex_zois_reliability
  # Unbalanced binary covariate.
  set.seed(2)
  n <- 400L
  g <- rep(0:1, c(212, 188))
  y <- rsimplex(n, 0.5, 1)
  y[runif(n) < ifelse(g == 1, 0.35, 0.15)] <- 0
  f <- fastsimplexzois(y ~ 1 | 1 | g, data = data.frame(y, g))
  tab <- rel(y == 0, f$pi0, rep(1, n), "Zero")
  expect_equal(tab$predicted, sort(unique(signif(unname(f$pi0), 12))), tolerance = 1e-10)
  expect_identical(tab$n, as.integer(table(g))[order(tapply(f$pi0, g, mean))])

  # One bin per level for up to ten levels; probabilities assigned to the wrong
  # group are visible.
  for (k in 2:10) {
    p <- rep(seq(0.1, 0.5, length.out = k), times = seq(20, by = 7, length.out = k))
    expect_identical(nrow(rel(p > 0.2, p, rep(1, length(p)), "Zero")), k)
  }
  swapped <- rel(y == 0, ifelse(g == 1, 0.15, 0.35), rep(1, n), "Zero")
  expect_identical(nrow(swapped), 2L)
  expect_true(all(swapped$predicted < swapped$lower | swapped$predicted > swapped$upper))
  # Quantile bins otherwise.
  p <- seq(0.1, 0.9, length.out = 500)
  expect_identical(nrow(rel(p > 0.5, p, rep(1, 500), "Zero")), 10L)
})


test_that("reliability limits are Wilson intervals with the effective bin size", {
  rel <- fastsimplexreg:::.simplex_zois_reliability
  z <- rep(c(TRUE, FALSE), c(3, 37))
  tab <- rel(z, rep(0.1, 40), rep(1, 40), "Zero")
  ref <- stats::prop.test(3, 40, correct = FALSE)$conf.int
  expect_equal(c(tab$lower, tab$upper), as.numeric(ref), tolerance = 1e-10)
  # No event: the limits still have positive length.
  tab0 <- rel(rep(FALSE, 40), rep(0.05, 40), rep(1, 40), "Zero")
  expect_identical(tab0$lower, 0)
  expect_gt(tab0$upper, 0.05)
  # Weights: effective size (sum w)^2 / sum w^2 and weighted share.
  w <- rep(c(1, 3), 20)
  tabw <- rel(z, rep(0.1, 40), w, "Zero")
  obs <- sum(w * z) / sum(w)
  ne <- sum(w)^2 / sum(w^2)
  refw <- suppressWarnings(stats::prop.test(obs * ne, ne, correct = FALSE)$conf.int)
  expect_equal(c(tabw$lower, tabw$upper), as.numeric(refw), tolerance = 1e-10)

  # Coverage for a rare class under the true probabilities.
  set.seed(1)
  hit <- tot <- 0
  for (b in 1:150) {
    p <- plogis(-3 + 0.6 * rnorm(300))
    t <- rel(runif(300) < p, p, rep(1, 300), "Zero")
    hit <- hit + sum(t$lower <= t$predicted & t$predicted <= t$upper)
    tot <- tot + nrow(t)
  }
  expect_gt(hit / tot, 0.92)
})


test_that("separation is detected whatever the scale of the weights", {
  set.seed(1)
  n <- 200L
  x <- rnorm(n)
  g <- as.numeric(x > 1)
  y <- rsimplex(n, plogis(0.2 + 0.3 * x), 1)
  y[g == 0 & runif(n) < 0.3] <- 0
  for (w in c(1e-6, 1e-4, 1, 1e6)) {
    expect_warning(f <- fastsimplexzois(y ~ 1 | 1 | g, data = data.frame(y, g),
                                        weights = rep(w, n)),
                   "appears to be", info = format(w))
    expect_identical(f$n_separated[["zero"]], sum(g == 1))
  }
})


test_that("ZOIS quantile residuals are exact in both tails", {
  obj <- function(y, pi0, pi1) structure(
    list(y = y, mu = rep(0.5, length(y)), dispersion.values = rep(1, length(y)),
         pi0 = rep(pi0, length(y)), pi1 = rep(pi1, length(y)),
         fitted.values = rep(0.5, length(y)), n_threads = 1L),
    class = "simplex_zois")
  y <- c(1e-4, 0.01, 0.3, 0.5, 0.7, 0.99, 1 - 1e-4)
  fixed <- as.numeric(fastsimplexreg:::simplex_residuals_cpp(
    y, rep(0.5, 7), rep(1, 7), 1L))
  expect_equal(as.numeric(residuals(obj(y, 0, 0))), fixed, tolerance = 1e-8)
  # With point masses the tails are bounded by pi0 and pi1.
  r <- as.numeric(residuals(obj(y, 1e-20, 1e-30)))
  expect_equal(r[1], qnorm(1e-20), tolerance = 1e-8)
  expect_equal(r[7], qnorm(1e-30, lower.tail = FALSE), tolerance = 1e-8)
  r <- as.numeric(residuals(obj(y, 0.2, 0.1)))
  expect_equal(r, qnorm(0.2 + 0.7 * psimplex(y, 0.5, 1)), tolerance = 1e-10)
  # Boundary observations with very small probabilities stay finite.
  r <- as.numeric(residuals(obj(c(0, 1), 1e-40, 1e-40), seed = 1))
  expect_true(all(is.finite(r)))
  expect_lt(r[1], qnorm(1e-40))
  expect_gt(r[2], -qnorm(1e-40))
})
