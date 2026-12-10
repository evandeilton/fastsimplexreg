# Parallelism is a headline feature of this package, so it is tested rather than
# assumed: results must not depend on the thread count beyond floating-point
# reassociation, and long calls must be interruptible.

test_that("the distribution functions are bit-identical across thread counts", {
  set.seed(4)
  n <- 2e5L
  q <- runif(n, 0.01, 0.99)
  mu <- runif(n, 0.05, 0.95)
  phi <- exp(runif(n, -2, 2))

  # Pure element-wise maps: no reduction, so there is nothing to reassociate.
  for (k in c(2L, 4L)) {
    expect_identical(dsimplex(q, mu, phi, n_threads = k),
                     dsimplex(q, mu, phi, n_threads = 1L))
    expect_identical(psimplex(q, mu, phi, n_threads = k),
                     psimplex(q, mu, phi, n_threads = 1L))
    expect_identical(qsimplex(q, mu, phi, n_threads = k),
                     qsimplex(q, mu, phi, n_threads = 1L))
  }
})

test_that("the objective agrees across thread counts to floating-point noise", {
  set.seed(5)
  n <- 5e4L
  p <- 6L
  X <- cbind(1, matrix(rnorm(n * (p - 1L)), n, p - 1L))
  Z <- cbind(1, rnorm(n))
  b <- c(0.2, rep(0.15, p - 1L))
  y <- rsimplex(n, simplex_linkinv(as.numeric(X %*% b), "logit"), 1)
  th <- c(b, -0.3, 0.2)

  ref <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, 1L, 1L)
  for (link in 1:4) {
    r1 <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, link, 1L)
    for (k in c(2L, 4L)) {
      rk <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, link, k)
      # The per-thread accumulators are summed in thread order, so the total is
      # reassociated -- relative differences must stay at the rounding level.
      expect_lt(abs(rk$value - r1$value) / max(abs(r1$value), 1), 1e-12)
      expect_lt(max(abs(rk$gradient - r1$gradient)) /
                  max(max(abs(r1$gradient)), 1), 1e-12)
    }
  }
  expect_true(is.finite(ref$value))
})

test_that("the objective and score are compensated sums: thread counts agree to ~1 ulp", {
  # A plain running sum of 2e5 terms drifts by ~1e-14 relative and differently
  # per thread count; at n = 1e6 that noise stalled the one-thread line search
  # (608 evaluations against 96 on eight threads). Per-observation terms are
  # bit-identical across thread counts, so any difference here is summation.
  set.seed(5)
  n <- 2e5L
  X <- cbind(1, rnorm(n), rbinom(n, 1L, 0.4)); Z <- cbind(1, rnorm(n))
  y <- rsimplex(n, simplex_linkinv(as.numeric(X %*% c(-0.3, 0.8, -0.5)), "logit"),
                exp(as.numeric(Z %*% c(0.5, 0.4))))
  th <- c(-0.2, 0.7, -0.4, 0.4, 0.5)   # off the optimum, so the score entries are O(n)
  r1 <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, 1L, 1L)
  for (k in c(2L, 4L)) {
    rk <- fastsimplexreg:::simplex_eval_cpp(th, y, X, Z, 1L, k)
    expect_lt(abs(rk$value - r1$value) / abs(r1$value), 1e-15)
    expect_lt(max(abs(rk$gradient - r1$gradient)) / max(abs(r1$gradient)), 1e-15)
  }
})

test_that("a fit gives the same answer at any thread count", {
  set.seed(6)
  n <- 3e4L
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1L, 0.4), z1 = rnorm(n))
  d$y <- rsimplex(n, simplex_linkinv(0.2 + 0.7 * d$x1 - 0.4 * d$x2, "logit"),
                  exp(-0.5 + 0.4 * d$z1))
  f1 <- fastsimplexreg(y ~ x1 + x2 | z1, data = d, n_threads = 1L)
  for (k in c(2L, 4L)) {
    fk <- fastsimplexreg(y ~ x1 + x2 | z1, data = d, n_threads = k)
    expect_equal(fk$logLik, f1$logLik, tolerance = 1e-8)
    expect_equal(coef(fk), coef(f1), tolerance = 1e-6)
    expect_equal(fk$standard_errors, f1$standard_errors, tolerance = 1e-5)
  }
})

test_that("a long call can be interrupted", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not(nzchar(Sys.which("bash")), "bash is needed to deliver SIGINT")

  # A single-threaded workload that takes several seconds uninterrupted, while
  # checking for user interrupts periodically inside the C++ loop.
  p <- seq(0.01, 0.99, length.out = 6e6L)

  pid <- Sys.getpid()
  pidfile <- tempfile()
  on.exit({
    if (file.exists(pidfile)) {
      raw <- suppressWarnings(readLines(pidfile, warn = FALSE))
      if (length(raw) >= 1L && nzchar(raw[1L])) {
        pids <- strsplit(trimws(raw[1L]), "\\s+")[[1L]]
        pids <- pids[nzchar(pids)]
        if (length(pids) > 0L) {
          system2("kill", c("-TERM", pids), stdout = FALSE, stderr = FALSE)
        }
      }
      unlink(pidfile)
    }
  }, add = TRUE)

  cmd <- sprintf(
    "sleep 0.5 & spid=$!; echo \"$spid $$\" > %s; wait $spid && kill -INT %d",
    shQuote(pidfile), pid
  )
  system2("bash", c("-c", shQuote(cmd)), wait = FALSE)

  t0 <- Sys.time()
  res <- tryCatch({
    qsimplex(p, 0.5, 1, n_threads = 1L)
    "completed"
  }, interrupt = function(e) "interrupted")
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  expect_identical(res, "interrupted")
  expect_lt(elapsed, 4)
})
