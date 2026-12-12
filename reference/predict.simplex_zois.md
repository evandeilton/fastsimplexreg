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
  se.fit = FALSE,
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

- se.fit:

  Logical; if `TRUE`, also returns delta-method standard errors.
  Available for every `type` except `"all"`, and needs a fit with
  `inference = TRUE` (and, for `newdata = NULL`, `model = TRUE` or
  `x = TRUE`).

- ...:

  Additional arguments, currently ignored.

## Value

With `se.fit = FALSE`, a numeric vector or a `data.frame` (when
`type = "all"`). With `se.fit = TRUE`, a list with components `fit` and
`se.fit`.

## Details

The standard errors are \\\sqrt{\nabla^\top V \nabla}\\, with \\V\\ the
block-diagonal covariance matrix of the estimates and \\\nabla\\ the
gradient of the prediction. For the expected value \\E = \pi_1 +
\pi\_{int}\mu\\, \\\pi\_{int} = 1 - \pi_0 - \pi_1\\, \$\$\frac{\partial
E}{\partial\beta} = \pi\_{int}\\\mu'(\eta\_\mu)\\x, \quad \frac{\partial
E}{\partial\gamma} = 0, \quad \frac{\partial E}{\partial\alpha_0} =
-\pi_0 E\\ w_0, \quad \frac{\partial E}{\partial\alpha_1} = \pi_1(1 -
E)\\ w_1,\$\$ where \\x\\, \\w_0\\ and \\w_1\\ are the covariate vectors
of the mean, zero and one submodels.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`fitted.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_zois-methods.md)

## Examples

``` r
set.seed(42)
n <- 120
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
head(predict(fit, type = "all"))
#>    response        mu       phi  pi0       pi1
#> 1 0.6509930 0.7223158 0.6449288 0.15 0.1333333
#> 2 0.4513833 0.4437906 0.6449288 0.15 0.1333333
#> 3 0.5521200 0.5843534 0.6449288 0.15 0.1333333
#> 4 0.5803297 0.6237159 0.6449288 0.15 0.1333333
#> 5 0.5564825 0.5904408 0.6449288 0.15 0.1333333
#> 6 0.5013714 0.5135415 0.6449288 0.15 0.1333333
predict(fit, newdata = data.frame(x1 = c(-1, 0, 1)), type = "response",
        se.fit = TRUE)
#> $fit
#>         1         2         3 
#> 0.4053278 0.5129572 0.6168648 
#> 
#> $se.fit
#>          1          2          3 
#> 0.02640719 0.02538201 0.02676030 
#> 
```
