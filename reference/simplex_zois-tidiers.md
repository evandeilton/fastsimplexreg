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
