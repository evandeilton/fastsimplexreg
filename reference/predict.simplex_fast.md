# Predictions from a Simplex Regression Fit

Computes predictions from a fitted `"simplex_fast"` model, either on the
data used for fitting or on new data. When `newdata` is supplied, the
stored `terms` (including `predvars` for data-dependent bases such as
[`poly()`](https://rdrr.io/r/stats/poly.html),
[`scale()`](https://rdrr.io/r/base/scale.html) and
[`splines::ns()`](https://rdrr.io/r/splines/ns.html)), `xlevels` and
`contrasts` are reused so that design matrices are built consistently
with the fit. Only the submodel required by `type` is evaluated on
`newdata`.

## Usage

``` r
# S3 method for class 'simplex_fast'
predict(
  object,
  newdata = NULL,
  type = c("response", "mean", "dispersion", "link", "both"),
  ...
)
```

## Arguments

- object:

  An object of class `"simplex_fast"`.

- newdata:

  Optional `data.frame` of new observations. When `NULL`, the fitted
  values are returned.

- type:

  Type of prediction: `"response"` or `"mean"` (fitted mean \\\mu\\),
  `"dispersion"` (fitted \\\phi\\), `"link"` (a list with the linear
  predictors `mean` and `dispersion`) or `"both"` (a `data.frame` with
  columns `mu` and `phi`).

- ...:

  Additional arguments, currently ignored.

## Value

A numeric vector, a list or a `data.frame`, depending on `type`.

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)

## Examples

``` r
set.seed(2)
n <- 300
dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
mu <- simplex_linkinv(0.1 + 0.6 * dat$x1, link = "logit")
dat$y <- rsimplex(n, mu, exp(-0.5 + 0.3 * dat$z1))
fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
head(predict(fit, type = "response"))
#>         1         2         3         4         5         6 
#> 0.3947987 0.5538314 0.7408816 0.3621535 0.5146213 0.5461143 
head(predict(fit, newdata = dat[1:5, ], type = "both"))
#>          mu       phi
#> 1 0.3947987 0.5309856
#> 2 0.5538314 0.5314250
#> 3 0.7408816 0.7750815
#> 4 0.3621535 0.3243209
#> 5 0.5146213 0.7388618
```
