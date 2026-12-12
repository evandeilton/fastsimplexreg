# Convergence rule, REML starts, prior-weight conventions, information
# criteria and numerical precision of the fixed-effects fits.

quiet <- function(expr) suppressWarnings(expr)

# Small REML data sets whose ML estimates lie where the REML criterion grows
# without bound (singular information of the mean coefficients).
reml_small <- list(
  list(link = "cloglog", y = c(0.294518576183526, 0.999046449649064,
    0.0103163726325214, 0.944092764417321, 0.998913659370359, 0.905145604415286,
    0.281643773981357, 0.183698051352916),
    x1 = c(-0.360137401788238, 0.942747614377319, -2.51060066202451,
    -0.0949165759554581, 0.786787810406793, 0.124548586250548, -1.25634287597089,
    -1.48888261406757),
    x2 = c(-0.84755680520141, 0.468239203369628, 0.233762192257089,
    0.862652343050507, -1.21522621893301, 0.372917049745458, -0.813969862743638,
    0.989695563084972),
    z = c(-1.50174677398623, 1.14906085419422, -0.37529758329343,
    0.046443889612498, 0.36179976195797, -1.64419956477521, 1.16295249280641,
    -1.69403451970224)),
  list(link = "neglog", y = c(0.0712145065962927, 0.00674394769465198,
    0.0416929026972234, 0.906763137346893, 0.712280911834983, 0.107273870330464,
    0.991751095738579, 0.00368472502397849, 0.984117246821703, 0.977015651570247,
    0.011639899628038, 0.984009966211131, 0.965175848596978, 0.0525493848061969,
    0.582756527096676),
    x1 = c(-0.092745214013849, -0.955256657221654, -0.251270583868136,
    -0.111117822460452, -0.36189349288317, -0.151911955768066, 1.69878332198651,
    -0.988702199072685, 1.57084658709351, 1.26098025252072, -0.577398273633402,
    1.07515769257324, 0.99199707504627, -0.335143825372402, 0.239758116016383),
    x2 = c(-1.26413654704593, 0.117802865801915, 0.318912827915238,
    0.56586012025029, -0.382384900212823, -0.900329887843671, -0.362820283190533,
    -0.512376923398443, 0.406579568293888, 1.51177062602143, -1.90231162201746,
    -0.991508680424598, 0.216407726646137, -1.13091529227262, -1.51230388832231),
    z = c(-1.25684516432252, 0.527663485319518, 0.258024844925482,
    -1.28088567420564, -0.67959316239441, 1.36801137868073, 1.23518560233694,
    0.494991113185218, 0.0990372953809722, 0.368924717876954, -2.10058816675419,
    1.15583389734003, -0.027375537425963, -1.71662699104063, 0.616131864272679)),
  list(link = "cloglog", y = c(0.103515435055791, 0.99902651108848,
    0.998774955299371, 0.998976384746487, 0.249167471350749, 0.863680183962057,
    0.0363089379064455, 0.406674613811174, 0.606412006887313, 0.351269725728651,
    0.999030988818928),
    x1 = c(-0.549215335296572, 2.3974778664753, 1.2862519324768,
    1.44063377739416, -0.384851518399301, 0.583776161009898, -1.02019024281797,
    0.0822005240337363, 0.238506380095503, -0.432317314244352, 1.64200633411354),
    x2 = c(1.32939008873808, 0.153393363769983, 0.36119773307984,
    1.31100169628103, 0.349354738538079, 0.220554519376805, 1.07906393513768,
    -0.292892814325131, -1.40597185924608, 0.939832169855172, -1.12633047774367),
    z = c(1.21720373143238, -1.14633799689874, 0.284577337153789,
    1.03771006090631, -1.54559226021288, -0.0690082285547457, 1.34845426576221,
    0.174215017745385, 0.484868359045104, 0.39428639331161, 1.07708547172161)),
  # One observation fitted almost exactly at mu = 0.00095.
  list(link = "probit", y = c(0.638567080440385, 0.596180449477934,
    0.690375662174339, 0.960076695707755, 0.00411214968948713,
    0.239328462026442, 0.000966169450502178, 0.879677397412809,
    0.00109286945021332),
    x1 = c(0.359858647558542, 0.349190931785324, 0.540378731757503,
    1.00968096695532, -1.09818743457614, -0.358190871059862, -2.65755039618703,
    0.547887624234833, -1.63100687436301),
    x2 = c(-0.0097086402054881, 1.25924242897466, -1.55524304916017,
    0.0494547621332235, -0.772101385699865, -0.385330179969414,
    -0.0997353559367889, 0.90799716219597, 0.643862605457679),
    z = c(-0.0820344423825352, 0.382412535184685, 2.0285129026999,
    -0.239420985057762, 0.205055780314641, 0.137706565699984, -1.31183283028082,
    0.732740970189089, 1.6282257609195))
)

udev <- function(y, mu) (y - mu)^2 / (y * (1 - y) * mu^2 * (1 - mu)^2)


test_that("REML reaches an interior stationary point when the ML start does not lead to one", {
  skip_if_not_installed("numDeriv")
  for (cs in reml_small) {
    dat <- as.data.frame(cs[c("y", "x1", "x2", "z")])
    fit <- quiet(fastsimplexreg(y ~ x1 + x2 | z, data = dat, link = cs$link,
                                type = "REML", n_threads = 1L))
    expect_identical(fit$convergence, 0L)
    expect_lt(max(abs(fit$gradient)), 1e-6)

    # Independent evaluation of l_R(gamma): symbolic derivatives of the unit
    # deviance in eta, beta re-solved by Newton iterations at each gamma.
    X <- cbind(1, dat$x1, dat$x2)
    Z <- cbind(1, dat$z)
    bhat <- unname(fit$coefficients$mean)
    ghat <- unname(fit$coefficients$dispersion)
    dfun <- switch(
      cs$link,
      cloglog = stats::deriv3(
        ~ (y - 1 + exp(-exp(eta)))^2 /
          (y * (1 - y) * (1 - exp(-exp(eta)))^2 * exp(-exp(eta))^2),
        "eta", function(eta, y) NULL),
      probit = stats::deriv3(
        ~ (y - pnorm(eta))^2 /
          (y * (1 - y) * pnorm(eta)^2 * (1 - pnorm(eta))^2),
        "eta", function(eta, y) NULL),
      neglog = stats::deriv3(
        ~ (y - exp(-exp(-eta)))^2 /
          (y * (1 - y) * exp(-exp(-eta))^2 * (1 - exp(-exp(-eta)))^2),
        "eta", function(eta, y) NULL)
    )
    lR <- function(gam) {
      phi <- exp(drop(Z %*% gam))
      b <- bhat
      for (it in 1:50) {
        dv <- dfun(drop(X %*% b), dat$y)
        g1 <- attr(dv, "gradient")[, 1L] / (2 * phi)
        g2 <- attr(dv, "hessian")[, 1L, 1L] / (2 * phi)
        J <- crossprod(X, g2 * X)
        step <- solve(J, crossprod(X, g1))
        b <- b - drop(step)
        if (max(abs(step)) < 1e-13) break
      }
      dv <- dfun(drop(X %*% b), dat$y)
      J <- crossprod(X, attr(dv, "hessian")[, 1L, 1L] / (2 * phi) * X)
      sum(-0.5 * log(2 * pi * phi) - 1.5 * log(dat$y * (1 - dat$y)) -
            as.numeric(dv) / (2 * phi)) - 0.5 * log(det(J))
    }
    expect_equal(lR(ghat), fit$reml_logLik, tolerance = 1e-9)
    expect_lt(max(abs(numDeriv::grad(lR, ghat))), 1e-4)
  }
})


test_that("the REML optimizer returns code 2 instead of an error from a bad start", {
  cs <- reml_small[[1L]]
  ns <- asNamespace("fastsimplexreg")
  X <- cbind(1, cs$x1, cs$x2)
  Z <- cbind(1, cs$z)
  id <- unname(ns$.simplex_links[[cs$link]])
  st <- ns$.simplex_start(cs$y, X, Z, link = cs$link)
  ml <- ns$simplex_bfgs_cpp(start = st, y = cs$y, X = X, Z = Z, mean_link = id)
  opt <- ns$simplex_reml_cpp(start = as.numeric(ml$par), y = cs$y, X = X, Z = Z,
                             mean_link = id)
  expect_true(all(is.finite(opt$par)))
  expect_true(opt$convergence %in% c(0L, 2L))
})


test_that("non-convergence messages quote the returned gradient", {
  quoted <- function(msg) {
    m <- regmatches(msg, regexec("max \\|gradient\\| = ([0-9.e+-]+)", msg))[[1L]]
    as.numeric(sub("[.]$", "", m[2L]))
  }
  set.seed(2201)
  n <- 60L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n))
  dat$y <- rsimplex(n, simplex_linkinv(0.4 + dat$x1, "probit"), exp(0.5 + 0.8 * dat$z))
  fit <- quiet(fastsimplexreg(y ~ x1 + x2 | z, data = dat, link = "probit",
                              maxit = 1L, n_threads = 1L))
  expect_identical(fit$convergence, 1L)
  expect_equal(quoted(fit$message), signif(max(abs(fit$gradient)), 3),
               tolerance = 1e-12)
  # REML run started in the region where the criterion is unbounded.
  cs <- reml_small[[2L]]
  ns <- asNamespace("fastsimplexreg")
  X <- cbind(1, cs$x1, cs$x2)
  Z <- cbind(1, cs$z)
  id <- unname(ns$.simplex_links[[cs$link]])
  ml <- ns$simplex_bfgs_cpp(
    start = ns$.simplex_start(cs$y, X, Z, link = cs$link), y = cs$y, X = X, Z = Z,
    mean_link = id)
  opt <- ns$simplex_reml_cpp(start = as.numeric(ml$par), y = cs$y, X = X, Z = Z,
                             mean_link = id)
  expect_identical(opt$convergence, 2L)
  expect_equal(quoted(opt$message), signif(max(abs(opt$gradient)), 3),
               tolerance = 1e-12)
})


test_that("convergence does not depend on the scale of weights or covariates", {
  set.seed(11)
  n <- 400L
  dat <- data.frame(x = rnorm(n), z = rnorm(n))
  dat$y <- rsimplex(n, plogis(0.3 + 0.5 * dat$x), exp(0.2 + 0.4 * dat$z))
  ref <- fastsimplexreg(y ~ x | z, data = dat, n_threads = 1L)
  for (ty in c("ML", "REML")) {
    fw <- fastsimplexreg(y ~ x | z, data = dat, weights = rep(1e12, n), type = ty,
                         n_threads = 1L)
    expect_identical(fw$convergence, 0L)
    expect_equal(unname(fw$par), unname(ref$par), tolerance = 1e-7)
  }
  dat$xs <- dat$x * 1e11
  fx <- fastsimplexreg(y ~ xs | z, data = dat, n_threads = 1L)
  expect_identical(fx$convergence, 0L)
  expect_equal(unname(fx$par) * c(1, 1e11, 1, 1), unname(ref$par), tolerance = 1e-7)

  # The reported decrement is g' H^-1 g at the estimates.
  expect_match(fw$message, "Newton decrement")
})


test_that("code 0 is reported only at stationary points", {
  set.seed(5)
  bad <- 0L
  for (r in 1:40) {
    n <- sample(8:15, 1L)
    dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n))
    mu <- pmin(pmax(plogis(rnorm(1) + 2 * dat$x1), 1e-3), 1 - 1e-3)
    dat$y <- pmin(pmax(rsimplex(n, mu, exp(runif(1, -2, 4))), 1e-8), 1 - 1e-8)
    for (ty in c("ML", "REML")) {
      fit <- tryCatch(quiet(fastsimplexreg(y ~ x1 + x2 | z, data = dat, type = ty)),
                      error = function(e) NULL)
      if (is.null(fit) || fit$convergence != 0L) next
      g <- fit$gradient
      if (max(abs(g)) <= 1e-6) next
      X <- cbind(1, dat$x1, dat$x2)
      Z <- cbind(1, dat$z)
      H <- fastsimplexreg:::simplex_hessian_cpp(unname(fit$par), dat$y, X, Z)
      dec <- tryCatch(sum(backsolve(chol(H), g, transpose = TRUE)^2),
                      error = function(e) Inf)
      if (ty == "ML" && dec > 1e-6) bad <- bad + 1L
    }
  }
  expect_identical(bad, 0L)
})


test_that("a dispersion collapsing to zero under affine links is named", {
  set.seed(1080)
  n <- sample(c(30, 80, 300), 1)
  X <- cbind(1, rnorm(n) * sample(c(1, 3, 10), 1), rbinom(n, 1, 0.3))
  z <- rnorm(n)
  b <- c(rnorm(1, 0, 1.5), rnorm(1, 0, 0.8), rnorm(1, 0, 1))
  mu <- pmin(pmax(plogis(drop(X %*% b)), 1e-6), 1 - 1e-6)
  g <- c(runif(1, 1, 4), 0.2)
  ep <- pmax(g[1L] + g[2L] * z, 0.3)
  Z <- cbind(1, (ep - g[1L]) / g[2L])
  y <- pmin(pmax(rsimplex(n, mu, ep^2), 1e-9), 1 - 1e-9)
  w <- runif(n, 0.2, 3)
  expect_warning(
    fit <- fastsimplexreg.fit(y, X, Z, link.phi = "sqrt", weights = w),
    "collapses toward 0"
  )
  expect_lt(min(fit$dispersion.values), 1e-10)
  expect_identical(fit$convergence, 2L)
  expect_match(fit$message, "unbounded")

  # No report for regular fits.
  ok <- asNamespace("fastsimplexreg")$.simplex_dispersion_collapse
  expect_null(ok(c(0.1, 5, 400), sqrt(c(0.1, 5, 400)), "sqrt"))
  expect_null(ok(c(0.1, 5, 0), sqrt(c(0.1, 5, 0)), "sqrt", weights = c(1, 1, 0)))
})


test_that("zero-weight observations are not counted by nobs, df.residual and BIC", {
  set.seed(31)
  n <- 120L
  dat <- data.frame(x = rnorm(n), z = rnorm(n))
  dat$y <- rsimplex(n, plogis(0.2 + 0.6 * dat$x), exp(0.3 * dat$z))
  dat$w <- rep(c(1, 0, 2), length.out = n)
  fit <- fastsimplexreg(y ~ x | z, data = dat, weights = w, x = TRUE, n_threads = 1L)
  sub <- fastsimplexreg(y ~ x | z, data = dat, weights = w, subset = w > 0,
                        n_threads = 1L)
  expect_equal(unname(coef(fit)), unname(coef(sub)), tolerance = 1e-10)
  expect_identical(nobs(fit), nobs(sub))
  expect_identical(nobs(fit), sum(dat$w > 0))
  expect_identical(df.residual(fit), df.residual(sub))
  expect_equal(BIC(fit), BIC(sub), tolerance = 1e-12)
  expect_equal(attr(logLik(fit), "nobs"), sum(dat$w > 0))
  skip_if_not_installed("broom")
  expect_identical(broom::glance(fit)$nobs, as.integer(sum(dat$w > 0)))
  expect_equal(nrow(simulate(fit, 1)), n)
  if (requireNamespace("sandwich", quietly = TRUE)) {
    expect_equal(sandwich::sandwich(fit), sandwich::sandwich(sub), tolerance = 1e-8)
  }
})


test_that("weighted residuals and Cook's distance follow the glm conventions", {
  set.seed(32)
  n <- 150L
  dat <- data.frame(x = rnorm(n), z = rnorm(n))
  dat$y <- rsimplex(n, pnorm(0.2 + 0.4 * dat$x), (1 + 0.2 * dat$z)^2)
  dat$w <- sample(c(0.5, 1, 2, 3), n, TRUE)
  fit <- fastsimplexreg(y ~ x | z, data = dat, link = "probit", link.phi = "sqrt",
                        weights = w, x = TRUE, n_threads = 1L)
  mu <- fitted(fit)
  phi <- fitted(fit, model = "dispersion")
  expect_equal(sum(residuals(fit, "deviance")^2), deviance(fit, "scaled"),
               tolerance = 1e-10)
  expect_equal(unname(residuals(fit, "pearson")),
               unname((dat$y - mu) * sqrt(dat$w) / sqrt(phi * (mu * (1 - mu))^3)),
               tolerance = 1e-10)
  expect_equal(unname(residuals(fit, "response")), unname(dat$y - mu),
               tolerance = 1e-12)

  # Standardized score residual by hand, with the prior weight.
  u <- mu * (1 - mu)
  d <- udev(dat$y, mu)
  score_mu <- (dat$y - mu) / (u * phi) * (d + 1 / u^2)
  info_mu <- 1 / (phi * u^3) + 3 / u
  r_s <- sqrt(dat$w) * score_mu / sqrt(info_mu)
  expect_equal(unname(residuals(fit, "stdscor")), unname(r_s), tolerance = 1e-8)

  h <- hatvalues(fit)
  expect_equal(sum(h), 2, tolerance = 1e-10)
  expect_equal(unname(cooks.distance(fit)), unname(r_s^2 * h / (2 * (1 - h)^2)),
               tolerance = 1e-8)
})


test_that("AIC, BIC and glance warn for REML fits only", {
  set.seed(33)
  dat <- data.frame(x = rnorm(80), z = rnorm(80))
  dat$y <- rsimplex(80, plogis(0.2 + 0.6 * dat$x), exp(0.3 * dat$z))
  ml <- fastsimplexreg(y ~ x | z, data = dat, n_threads = 1L)
  rl <- fastsimplexreg(y ~ x | z, data = dat, type = "REML", n_threads = 1L)
  expect_no_warning(AIC(ml))
  expect_no_warning(BIC(ml))
  expect_equal(AIC(ml), -2 * as.numeric(logLik(ml)) + 2 * 4, tolerance = 1e-12)
  expect_warning(a <- AIC(rl), "type = \"ML\"")
  expect_equal(a, -2 * as.numeric(logLik(rl)) + 2 * 4, tolerance = 1e-12)
  expect_warning(BIC(rl), "REML")
  expect_warning(extractAIC(rl), "REML")
  skip_if_not_installed("broom")
  expect_warning(g <- broom::glance(rl), "REML")
  expect_equal(g$AIC, a)
})


test_that("logit information weights are accurate as the mean approaches 1", {
  info <- function(eta) {
    fastsimplexreg:::simplex_expected_info_cpp(
      eta_mu = eta, eta_phi = 0, X = matrix(1), Z = matrix(1))[1L, 1L]
  }
  for (eta in c(-26, -5, 0, 5, 20, 24, 26, 27)) {
    u <- plogis(eta) * plogis(-eta)
    expect_equal(info(eta) / (1 / u + 3 * u), 1, tolerance = 1e-13)
  }
})


test_that("expected information and leverage ignore saturated means, as the likelihood does", {
  X <- cbind(1, c(0, 0.5, -0.5, 0.2, -0.3, 30))
  h <- fastsimplexreg:::simplex_hatvalues_cpp(drop(X %*% c(0, 1)), rep(0, 6), X)
  expect_identical(h[6L], 0)
  expect_equal(sum(h), 2, tolerance = 1e-10)
  info <- fastsimplexreg:::simplex_expected_info_cpp(30, 0, matrix(1), matrix(1))
  expect_identical(info[1L, 1L], 0)
  obs <- fastsimplexreg:::simplex_hessian_cpp(c(30, 0), 0.5, matrix(1), matrix(1))
  expect_equal(info[1L, 1L], obs[1L, 1L], tolerance = 1e-12)
})

test_that("simulate() keeps na.exclude rows as NA", {
  set.seed(31)
  d <- data.frame(x = rnorm(40))
  d$y <- rsimplex(40, plogis(0.3 + 0.5 * d$x), 1)
  d$x[c(3, 17)] <- NA
  fit <- fastsimplexreg(y ~ x, data = d, na.action = na.exclude, n_threads = 1L)
  s <- simulate(fit, nsim = 2, seed = 1)
  expect_identical(dim(s), c(40L, 2L))
  expect_identical(which(is.na(s$sim_1)), c(3L, 17L))
  expect_false(is.null(attr(s, "seed")))
  z <- d
  z$y[c(1, 5, 9, 12, 20, 25)] <- 0
  zf <- fastsimplexzois(y ~ x, data = z, na.action = na.exclude, n_threads = 1L)
  sz <- simulate(zf, nsim = 1, seed = 1)
  expect_identical(which(is.na(sz$sim_1)), c(3L, 17L))
})


test_that("AIC and BIC of several models warn when any of them is a REML fit", {
  set.seed(33)
  dat <- data.frame(x = rnorm(80), z = rnorm(80))
  dat$y <- rsimplex(80, plogis(0.2 + 0.6 * dat$x), exp(0.3 * dat$z))
  ml <- fastsimplexreg(y ~ x | z, data = dat)
  ml0 <- fastsimplexreg(y ~ x, data = dat)
  rl <- fastsimplexreg(y ~ x | z, data = dat, type = "REML")
  dat$y0 <- replace(dat$y, 1:10, 0)
  zm <- fastsimplexzois(y0 ~ x, data = dat)
  zr <- fastsimplexzois(y0 ~ x, data = dat, type = "REML")
  dat$id <- rep(1:10, 8)
  mm <- quiet(fastsimplexregmixed(y ~ x | z, random = ~ 1 | id, data = dat))
  for (ic in list(AIC, BIC)) {
    expect_warning(ic(mm, rl), "REML")
    expect_warning(tab <- ic(ml, rl), "REML")
    expect_s3_class(tab, "data.frame")
    expect_identical(nrow(tab), 2L)
    expect_warning(ic(rl, ml), "REML")
    expect_warning(ic(ml, ml0, rl), "REML")
    expect_warning(ic(zm, zr), "REML")
    expect_warning(ic(zr, zm), "REML")
    expect_no_warning(ic(ml, ml0))
    expect_no_warning(ic(zm, ml))
  }
  expect_length(testthat::capture_warnings(AIC(rl, zr)), 1L)
})


test_that("columns estimable only from zero-weight rows are aliased, as in glm()", {
  set.seed(3)
  n <- 200L
  d <- data.frame(x = rnorm(n), g = factor(rep(c("a", "b", "c", "a"), 50)))
  d$y <- rsimplex(n, plogis(0.3 + 0.5 * d$x), 1)
  d$w <- as.numeric(d$g != "c")
  dr <- droplevels(subset(d, g != "c"))
  ref <- quiet(stats::glm(y ~ x + g, data = d, weights = w))
  for (ty in c("ML", "REML")) {
    for (fml in list(y ~ x + g, y ~ x | g)) {
      expect_warning(f <- fastsimplexreg(fml, d, weights = w, type = ty), "gc")
      r <- fastsimplexreg(fml, dr, type = ty)
      expect_identical(f$convergence, 0L)
      expect_identical(sum(is.na(f$par)), 1L)
      expect_equal(unname(f$par[!f$aliased]), unname(r$par), tolerance = 1e-8)
      expect_equal(unname(f$standard_errors[!f$aliased]), unname(r$standard_errors),
                   tolerance = 1e-8)
      expect_equal(as.numeric(logLik(f)), as.numeric(logLik(r)), tolerance = 1e-10)
      expect_identical(attr(logLik(f), "df"), attr(logLik(r), "df"))
      expect_equal(f$AIC, r$AIC, tolerance = 1e-10)
      expect_identical(f$df.residual, r$df.residual)
      expect_equal(f$reml_logLik, r$reml_logLik, tolerance = 1e-10)
      expect_length(fitted(f), n)
    }
  }
  f <- quiet(fastsimplexreg(y ~ x + g, d, weights = w))
  expect_identical(is.na(unname(coef(f, "mean"))), is.na(unname(coef(ref))))

  # A whole dispersion submodel without information is an error.
  Z <- cbind(as.numeric(d$g == "c"))
  expect_error(quiet(fastsimplexreg.fit(d$y, cbind(1, d$x), Z, weights = d$w)),
               "aliased")
})


test_that("REML returns the best stationary point found from its two starts", {
  # Data sets whose ML and default starts lead to different stationary points.
  make <- function(r) {
    set.seed(50000 + r)
    n <- sample(8:40, 1)
    link <- sample(c("logit", "probit", "cloglog", "neglog", "cauchit"), 1)
    lphi <- sample(c("log", "sqrt", "identity"), 1)
    X <- cbind(1, rnorm(n), rnorm(n))
    q <- sample(2:3, 1)
    Z <- cbind(1, matrix(rnorm(n * 2), n))[, 1:q, drop = FALSE]
    if (lphi != "log") Z <- abs(Z)
    y <- rsimplex(n, simplex_linkinv(0.8 * X[, 2], link),
                  exp(rnorm(1, 0, 2) + rnorm(n)))
    list(y = pmin(pmax(y, 1e-9), 1 - 1e-9), X = X, Z = Z, link = link, lphi = lphi)
  }
  for (r in c(548, 961, 1757, 2366, 2985, 3203, 3337)) {
    d <- make(r)
    fit <- function(start = NULL, type = "REML") {
      quiet(fastsimplexreg.fit(d$y, d$X, d$Z, link = d$link, link.phi = d$lphi,
                               type = type, start = start))
    }
    f <- fit()
    vals <- vapply(list(
      fit(fastsimplexreg:::.simplex_start(d$y, d$X, d$Z, d$link, link.phi = d$lphi)),
      fit(fit(type = "ML")$par)
    ), function(a) if (a$convergence == 0L) a$reml_logLik else -Inf, numeric(1))
    expect_identical(f$convergence, 0L)
    expect_gt(f$reml_logLik, max(vals) - 1e-6)
  }
})


test_that("REML falls back to the constant-dispersion fit when no other start converges", {
  set.seed(18429)
  n <- sample(6:20, 1)
  link <- sample(c("logit", "probit", "cloglog", "neglog", "cauchit"), 1)
  lphi <- sample(c("log", "sqrt", "identity"), 1)
  x1 <- rnorm(n)
  q <- sample(1:3, 1)
  Z <- abs(cbind(1, matrix(rnorm(n * 2), n))[, 1:q, drop = FALSE])
  y <- rsimplex(n, simplex_linkinv(0.8 * x1, link), exp(rnorm(1, 0, 2) + rnorm(n)))
  f <- quiet(fastsimplexreg.fit(y, cbind(1, x1), Z, link = link, link.phi = lphi,
                                type = "REML"))
  expect_identical(f$convergence, 0L)
  expect_equal(f$reml_logLik, 37.568151, tolerance = 1e-6)
})
