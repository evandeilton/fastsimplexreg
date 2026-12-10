# Predictions from a Zero/One-Inflated Simplex Fit

Computes predictions from a fitted `"simplex_zois"` model on either the
fitting data or `newdata`. Reuses stored `terms` (including `predvars`),
`xlevels`, and `contrasts`, evaluating only the submodel(s) required for
`type`.

## Usage

``` r
# S3 method for class 'simplex_zois'
predict(
  object,
  newdata = NULL,
  type = c("response", "mean", "dispersion", "zero", "one", "all"),
  ...
)
```

## Arguments

- object:

  An object of class `"simplex_zois"`.

- newdata:

  Optional `data.frame` of new observations. When `NULL`, in-sample
  predictions are returned (respecting
  [`na.exclude()`](https://rdrr.io/r/stats/na.fail.html)).

- type:

  Type of prediction: `"response"` (overall expected value \\\hat\pi_1 +
  (1 - \hat\pi_0 - \hat\pi_1)\hat\mu\\, default), `"mean"` (conditional
  interior mean \\\hat\mu\\), `"dispersion"` (conditional dispersion
  \\\hat\phi\\), `"zero"` (\\\hat\pi_0 = P(Y = 0)\\), `"one"`
  (\\\hat\pi_1 = P(Y = 1)\\), or `"all"` (a `data.frame` with columns
  `response`, `mu`, `phi`, `pi0`, and `pi1`).

- ...:

  Additional arguments, currently ignored.

## Value

A numeric vector or a `data.frame` (when `type = "all"`).

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`fitted.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)
