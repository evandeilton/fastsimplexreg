# Predictions from a Simplex Mixed-Model Fit

Computes predictions from a fitted `"simplex_fast_mixed"` model, either
on the data used for fitting or on new data. Predictions are conditional
on the estimated random effects by default; `re.form` requests
population-level predictions (random effects set to zero), and
`type = "marginal"` computes the population marginal expectation
\\E_b\\g^{-1}(x_i^\top \beta + z_i^\top b)\\\\ by Gauss-Hermite
quadrature over \\b \sim N_q(0, \hat\Sigma)\\. When `newdata` is
supplied, the stored `terms` (including `predvars`), `xlevels` and
`contrasts` are reused so that design matrices are built consistently
with the fit.

## Usage

``` r
# S3 method for class 'simplex_fast_mixed'
predict(
  object,
  newdata = NULL,
  type = c("response", "mean", "marginal", "dispersion", "link", "both"),
  re.form = NULL,
  nGH = 21L,
  ...
)
```

## Arguments

- object:

  A fitted `"simplex_fast_mixed"` object.

- newdata:

  Optional new data. When `NULL`, in-sample predictions are returned.

- type:

  Type of prediction: `"response"`/`"mean"`, `"marginal"` (population
  marginal expectation integrating out the random effects),
  `"dispersion"`, `"link"` or `"both"`.

- re.form:

  Controls the random effects. `NULL` (default) includes the estimated
  random effects for groups seen in the fit; `NA`, `~0` or `~-1` gives
  population-level predictions (random effects set to zero). Any other
  value raises an error. Ignored when `type = "marginal"`.

- nGH:

  Integer number of Gauss-Hermite quadrature nodes used when
  `type = "marginal"` (default `21L`).

- ...:

  Additional arguments, currently ignored.

## Value

A numeric vector, list or `data.frame`, depending on `type`.

## See also

[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)

## Examples

``` r
set.seed(1)
J <- 40; nj <- 8; n <- J * nj
dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
b <- rnorm(J, 0, 0.7)[dat$g]
dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                           nAGQ = 7, n_threads = 1)
head(predict(fit))
#>         1         2         3         4         5         6 
#> 0.8292126 0.7532871 0.8455117 0.5763876 0.7374397 0.8443745 
head(predict(fit, re.form = NA))
#>         1         2         3         4         5         6 
#> 0.6681407 0.5587157 0.6941418 0.3607045 0.5380349 0.6922958 
head(predict(fit, type = "marginal"))
#>         1         2         3         4         5         6 
#> 0.6509767 0.5522286 0.6749631 0.3753483 0.5338076 0.6732511 
```
