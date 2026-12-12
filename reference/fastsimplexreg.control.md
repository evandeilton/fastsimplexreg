# Control Parameters for Simplex Regression Estimation

Constructs a validated list of optimization, parallelism and inference
control parameters that can be passed via the `control` argument of
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
and
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).
Any individual argument supplied directly to the fitting function takes
precedence over the corresponding entry in `control`.

## Usage

``` r
fastsimplexreg.control(
  maxit = 300L,
  rel_tol = 1e-09,
  grad_tol = 1e-06,
  n_threads = 1L,
  inference = TRUE,
  information = c("observed", "expected"),
  hessian_rel_step = 1e-05,
  inner_maxit = 50L,
  inner_tol = 1e-08,
  trace = FALSE
)
```

## Arguments

- maxit:

  Integer; maximum number of outer optimizer iterations.

- rel_tol:

  Numeric; positive tolerance on the relative change of the objective
  between consecutive iterations.

- grad_tol:

  Numeric; positive convergence tolerance on the Newton decrement or the
  gradient (see the Details of
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
  and
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)).

- n_threads:

  Integer; number of OpenMP threads (`0L` requests all available
  threads; default `1L`).

- inference:

  Logical; if `TRUE`, computes the information matrix,
  variance-covariance matrix and standard errors.

- information:

  Character; information matrix used for fixed-effects inference:
  `"observed"` (default) or `"expected"`.

- hessian_rel_step:

  Numeric; positive relative step size for finite-difference Hessian
  evaluation (used by
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)).

- inner_maxit:

  Integer (\\\ge 10\\); maximum iterations of the per-cluster inner
  solver in
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).

- inner_tol:

  Numeric; positive convergence tolerance of the per-cluster inner
  solver in
  [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).

- trace:

  Logical; if `TRUE`, prints optimizer progress.

## Value

An object of S3 class `"fastsimplexreg_control"`, a named list
containing all validated control parameters.

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)

## Examples

``` r
ctrl <- fastsimplexreg.control(maxit = 200L, rel_tol = 1e-10,
                               information = "expected", n_threads = 1L)
ctrl
#> $maxit
#> [1] 200
#> 
#> $rel_tol
#> [1] 1e-10
#> 
#> $grad_tol
#> [1] 1e-06
#> 
#> $n_threads
#> [1] 1
#> 
#> $inference
#> [1] TRUE
#> 
#> $information
#> [1] "expected"
#> 
#> $hessian_rel_step
#> [1] 1e-05
#> 
#> $inner_maxit
#> [1] 50
#> 
#> $inner_tol
#> [1] 1e-08
#> 
#> $trace
#> [1] FALSE
#> 
#> attr(,"class")
#> [1] "fastsimplexreg_control"

set.seed(1)
dat <- data.frame(x1 = rnorm(200))
dat$y <- rsimplex(200, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 1)
fit <- fastsimplexreg(y ~ x1, data = dat, control = ctrl)
coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept) 
#>         0.1835695         0.5505187         0.2256714 
```
