# Tidying Methods for Simplex GEE Fits

Implements the `tidy()`, `glance()`, and `augment()` generics from
generics (and broom) for objects of class `"simplex_gee"` produced by
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md).
Methods are registered lazily via delayed S3 dispatch so no hard runtime
dependency on generics or broom is required.

## Usage

``` r
# S3 method for class 'simplex_gee'
tidy(
  x,
  conf.int = FALSE,
  conf.level = 0.95,
  exponentiate = FALSE,
  se.type = c("robust", "naive"),
  ...
)

# S3 method for class 'simplex_gee'
glance(x, ...)

# S3 method for class 'simplex_gee'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "mean", "dispersion", "link"),
  type.residuals = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor",
    "adjvar"),
  ...
)
```

## Arguments

- x:

  A fitted `"simplex_gee"` object.

- conf.int:

  Logical; if `TRUE`, include Wald confidence intervals `conf.low` and
  `conf.high`.

- conf.level:

  Numeric confidence level strictly between `0` and `1` (default
  `0.95`).

- exponentiate:

  Logical; if `TRUE`, exponentiate parameter estimates (and confidence
  bounds when `conf.int = TRUE`).

- se.type:

  Character string selecting standard errors for `tidy()`: `"robust"`
  (default) or `"naive"`.

- ...:

  Additional arguments, currently ignored.

- data:

  Optional base `data.frame` for `augment()` when `newdata` is `NULL`.
  Defaults to `model.frame(x)`.

- newdata:

  Optional `data.frame` of new observations for `augment()`.

- type.predict:

  Character string controlling `.fitted` in `augment()`: `"response"`
  (default), `"mean"`, `"dispersion"`, or `"link"`.

- type.residuals:

  Character string controlling `.resid` in `augment()`: `"quantile"`
  (default), `"response"`, `"pearson"`, `"deviance"`, `"stdPerr"`,
  `"stdscor"`, or `"adjvar"`.

## Value

A `data.frame` containing coefficient summaries (`tidy`), a one-row
model summary (`glance`), or observation-level augmented data
(`augment`).

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`summary.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md)

## Examples

``` r
if (requireNamespace("generics", quietly = TRUE)) {
  set.seed(1)
  dat <- data.frame(
    subject = factor(rep(seq_len(20), each = 4)),
    visit = rep(seq_len(4), times = 20),
    x1 = rnorm(80)
  )
  dat$y <- rsimplex(80, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
  fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                        corr = "AR1", n_threads = 1L)
  generics::tidy(fit, conf.int = TRUE)
  generics::glance(fit)
  head(generics::augment(fit))
}
#>           y         x1 (id) (time)   .fitted .fitted.dispersion     .resid
#> 1 0.3640596 -0.6264538    1      1 0.4113062           1.594138 -0.2709271
#> 2 0.4312597  0.1836433    1      2 0.5265407           1.594138 -0.6264707
#> 3 0.4776370 -0.8356286    1      3 0.3825846           1.594138  0.7050571
#> 4 0.7507878  1.5952808    1      4 0.7142785           1.594138  0.2157690
#> 5 0.7105917  0.3295078    2      1 0.5473475           1.594138  1.1251298
#> 6 0.5275579 -0.8204684    2      2 0.3846415           1.594138  1.0231355
```
