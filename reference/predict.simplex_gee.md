# Predictions from a Simplex GEE Fit

Computes marginal predictions from a fitted `"simplex_gee"` model on
either the fitting data or `newdata`. Reuses stored `terms` (with
`predvars`), `xlevels`, and `contrasts`, evaluating only the submodel(s)
requested by `type`.

## Usage

``` r
# S3 method for class 'simplex_gee'
predict(
  object,
  newdata = NULL,
  type = c("response", "mean", "dispersion", "link", "both"),
  ...
)
```

## Arguments

- object:

  An object of class `"simplex_gee"`.

- newdata:

  Optional `data.frame` of new observations. When `NULL`, in-sample
  fitted values are returned (respecting
  [`na.exclude()`](https://rdrr.io/r/stats/na.fail.html)).

- type:

  Type of prediction: `"response"` or `"mean"` (marginal mean \\\mu\\),
  `"dispersion"` (\\\phi\\), `"link"` (list of `mean` and `dispersion`
  linear predictors), or `"both"` (`data.frame` with columns `mu` and
  `phi`).

- ...:

  Additional arguments, currently ignored.

## Value

A numeric vector, list, or `data.frame`, depending on `type`.

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`predict.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast.md)

## Examples

``` r
set.seed(1)
M <- 25; ni <- 4; N <- M * ni
dat <- data.frame(
  subject = factor(rep(seq_len(M), each = ni)),
  x1 = rnorm(N)
)
dat$y <- rsimplex(N, simplex_linkinv(0.2 + 0.5 * dat$x1, "logit"), 1.5)
fit <- fastsimplexgee(y ~ x1, id = subject, data = dat, corr = "Ind",
                      n_threads = 1L)
head(predict(fit, newdata = dat[1:5, ], type = "both"))
#>          mu      phi
#> 1 0.4269158 1.701952
#> 2 0.5348933 1.701952
#> 3 0.3997342 1.701952
#> 4 0.7102294 1.701952
#> 5 0.5542827 1.701952
```
