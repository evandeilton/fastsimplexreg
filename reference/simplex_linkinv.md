# Simplex Mean Link Functions and Their Inverses

Computes the inverse mean link \\\mu = g^{-1}(\eta)\\ via
`simplex_linkinv()` and the forward mean link \\\eta = g(\mu)\\ via
`simplex_linkfun()`, using the same C++ backend employed when fitting a
model with
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
or
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).
Five distinct links are supported (with `"loglog"` accepted as an alias
for `"neglog"`):

- `logit`:

  \\g^{-1}(\eta) = 1 / (1 + e^{-\eta})\\, \\g(\mu) = \log\\\mu / (1 -
  \mu)\\\\.

- `probit`:

  \\g^{-1}(\eta) = \Phi(\eta)\\, \\g(\mu) = \Phi^{-1}(\mu)\\.

- `cloglog`:

  \\g^{-1}(\eta) = 1 - \exp(-\exp(\eta))\\, \\g(\mu) = \log\\-\log(1 -
  \mu)\\\\.

- `neglog`, `loglog`:

  \\g^{-1}(\eta) = \exp(-\exp(-\eta))\\, \\g(\mu) =
  -\log\\-\log(\mu)\\\\, following the definition in Zhang et al.
  (2016).

- `cauchit`:

  \\g^{-1}(\eta) = \frac{1}{2} + \frac{1}{\pi}\arctan(\eta)\\, \\g(\mu)
  = \tan\\\pi(\mu - \frac{1}{2})\\\\.

## Usage

``` r
simplex_linkinv(
  eta,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  n_threads = 1L
)

simplex_linkfun(
  mu,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  n_threads = 1L
)
```

## Arguments

- eta:

  Numeric vector; the linear predictor for the mean.

- link:

  Character string selecting the mean link. One of `"logit"`,
  `"probit"`, `"cloglog"`, `"neglog"`, `"loglog"` or `"cauchit"`.

- n_threads:

  Integer number of OpenMP threads. Use `0L` to request all threads
  available to the backend. Defaults to `1L` (serial).

- mu:

  Numeric vector; means strictly inside \\(0, 1)\\.

## Value

For `simplex_linkinv()`, a numeric vector of means in \\(0, 1)\\ of the
same length as `eta`. For `simplex_linkfun()`, a numeric vector of
linear predictors of the same length as `mu`.

## References

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)

## Examples

``` r
eta <- seq(-3, 3, length.out = 7)
mu <- simplex_linkinv(eta, link = "logit")
mu
#> [1] 0.04742587 0.11920292 0.26894142 0.50000000 0.73105858 0.88079708 0.95257413
simplex_linkfun(mu, link = "logit")
#> [1] -3 -2 -1  0  1  2  3

simplex_linkinv(eta, link = "probit")
#> [1] 0.001349898 0.022750132 0.158655254 0.500000000 0.841344746 0.977249868
#> [7] 0.998650102
simplex_linkinv(eta, link = "cloglog")
#> [1] 0.04856801 0.12657698 0.30779937 0.63212056 0.93401196 0.99938202 1.00000000
simplex_linkinv(eta, link = "neglog")
#> [1] 1.892179e-09 6.179790e-04 6.598804e-02 3.678794e-01 6.922006e-01
#> [6] 8.734230e-01 9.514320e-01
simplex_linkinv(eta, link = "cauchit")
#> [1] 0.1024164 0.1475836 0.2500000 0.5000000 0.7500000 0.8524164 0.8975836
```
