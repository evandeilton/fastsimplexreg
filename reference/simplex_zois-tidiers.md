# Tidying Methods for Zero/One-Inflated Simplex Fits

Implements the `tidy()`, `glance()`, and `augment()` generics from
generics (and broom) for objects of class `"simplex_zois"` produced by
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md).
Methods are registered lazily via delayed S3 dispatch so no hard runtime
dependency on generics or broom is required.

## Usage

``` r
# S3 method for class 'simplex_zois'
tidy(x, conf.int = FALSE, conf.level = 0.95, exponentiate = FALSE, ...)

# S3 method for class 'simplex_zois'
glance(x, ...)

# S3 method for class 'simplex_zois'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "mean", "dispersion", "zero", "one"),
  type.residuals = c("response", "quantile"),
  ...
)
```

## Arguments

- x:

  A fitted `"simplex_zois"` object.

- conf.int:

  Logical; if `TRUE`, include Wald confidence intervals `conf.low` and
  `conf.high`.

- conf.level:

  Numeric confidence level strictly between `0` and `1` (default
  `0.95`).

- exponentiate:

  Logical; if `TRUE`, exponentiate parameter estimates (and confidence
  bounds when `conf.int = TRUE`).

- ...:

  Additional arguments, currently ignored.

- data:

  Optional base `data.frame` for `augment()` when `newdata` is `NULL`.
  Defaults to `model.frame(x)`.

- newdata:

  Optional `data.frame` of new observations for `augment()`.

- type.predict:

  Character string controlling `.fitted` in `augment()`: `"response"`
  (default), `"mean"`, `"dispersion"`, `"zero"`, or `"one"`.

- type.residuals:

  Character string controlling `.resid` in `augment()`: `"response"`
  (default) or `"quantile"`.

## Value

A `data.frame` containing coefficient summaries (`tidy`), a one-row
model summary (`glance`), or observation-level augmented data
(`augment`).

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`summary.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md)

## Examples

``` r
if (requireNamespace("generics", quietly = TRUE)) {
  set.seed(42)
  n <- 120
  dat <- data.frame(x1 = rnorm(n))
  y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
  u <- runif(n)
  dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
  fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
  generics::tidy(fit, conf.int = TRUE)
  generics::glance(fit)
  head(generics::augment(fit))
}
#>           y         x1   .fitted .fitted.mean .fitted.dispersion .fitted.zero
#> 1 0.6096508  1.3709584 0.6509930    0.7223158          0.6449288         0.15
#> 2 1.0000000 -0.5646982 0.4513833    0.4437906          0.6449288         0.15
#> 3 1.0000000  0.3631284 0.5521200    0.5843534          0.6449288         0.15
#> 4 0.5387112  0.6328626 0.5803297    0.6237159          0.6449288         0.15
#> 5 0.6197479  0.4042683 0.5564825    0.5904408          0.6449288         0.15
#> 6 0.3785892 -0.1061245 0.5013714    0.5135415          0.6449288         0.15
#>   .fitted.one      .resid
#> 1   0.1333333 -0.04134212
#> 2   0.1333333  0.54861674
#> 3   0.1333333  0.44788003
#> 4   0.1333333 -0.04161855
#> 5   0.1333333  0.06326532
#> 6   0.1333333 -0.12278224
```
