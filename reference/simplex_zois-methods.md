# Extractor Methods for Zero/One-Inflated Simplex Fits

Standard extractor, inference, and model-description methods for objects
of class `"simplex_zois"` produced by
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md).

- `coef`:

  Returns estimated coefficients for `model = "all"` (default),
  `"mean"`, `"dispersion"`, `"zero"`, or `"one"`. Returns `NULL` for an
  absent boundary component.

- `vcov`:

  Returns the block-diagonal variance-covariance matrix of the estimable
  parameters for `"all"` (default), `"mean"`, `"dispersion"`, `"zero"`,
  or `"one"`.

- `confint`:

  Returns Wald confidence intervals over the full parameter vector.

- `logLik`:

  Returns the joint log-likelihood (interior plus boundary) at the
  estimates as a `"logLik"` object with `df` and `nobs` attributes. For
  `type = "REML"` it is evaluated at the REML estimates of the interior
  submodel and is not the maximized log-likelihood.

- `nobs`:

  Returns the number of observations with positive prior weight.

- `AIC`, `BIC`, `extractAIC`:

  Information criteria computed from `logLik`; `extractAIC` returns
  `c(edf, AIC)`. For REML fits they use the log-likelihood at the REML
  estimates, which is not maximized, and a warning asks to compare
  models with `type = "ML"` fits.

- `anova`:

  Compares two or more nested `"simplex_zois"` fits via likelihood-ratio
  tests. All fits must use `type = "ML"`.

- `fitted`:

  Returns overall expected values (`type = "response"`, default),
  conditional interior means (`"mean"`), conditional dispersions
  (`"dispersion"`), zero-inflation probabilities (`"zero"`), or
  one-inflation probabilities (`"one"`), padded for
  [`na.exclude()`](https://rdrr.io/r/stats/na.fail.html).

- `formula`, `terms`, `model.frame`, `weights`, `update`:

  Standard model-description, prior-weights, and refitting methods.

## Usage

``` r
# S3 method for class 'simplex_zois'
coef(object, model = c("all", "mean", "dispersion", "zero", "one"), ...)

# S3 method for class 'simplex_zois'
vcov(object, model = c("all", "mean", "dispersion", "zero", "one"), ...)

# S3 method for class 'simplex_zois'
confint(object, parm, level = 0.95, ...)

# S3 method for class 'simplex_zois'
logLik(object, ...)

# S3 method for class 'simplex_zois'
nobs(object, ...)

# S3 method for class 'simplex_zois'
AIC(object, ..., k = 2)

# S3 method for class 'simplex_zois'
BIC(object, ...)

# S3 method for class 'simplex_zois'
extractAIC(fit, scale = 0, k = 2, ...)

# S3 method for class 'simplex_zois'
anova(object, ..., test = c("Chisq", "none"))

# S3 method for class 'simplex_zois'
fitted(object, type = c("response", "mean", "dispersion", "zero", "one"), ...)

# S3 method for class 'simplex_zois'
formula(x, ...)

# S3 method for class 'simplex_zois'
terms(x, model = c("mean", "dispersion", "zero", "one"), ...)

# S3 method for class 'simplex_zois'
model.frame(formula, ...)

# S3 method for class 'simplex_zois'
update(object, formula., ..., evaluate = TRUE)

# S3 method for class 'simplex_zois'
weights(object, ...)
```

## Arguments

- object, x, formula, fit:

  A fitted `"simplex_zois"` object (the argument name matches the
  corresponding generic).

- model:

  For `coef`, `vcov`, and `terms`, one of `"all"` (not for `terms`),
  `"mean"`, `"dispersion"`, `"zero"`, or `"one"`.

- ...:

  Additional arguments passed to methods (for `anova`, additional fitted
  `"simplex_zois"` models to compare).

- parm:

  For `confint`, numeric indices (including negative indices) or
  parameter names. Defaults to all parameters.

- level:

  For `confint`, the confidence level (default `0.95`).

- k:

  For `AIC` and `extractAIC`, numeric penalty per parameter (default
  `2`).

- scale:

  For `extractAIC`, unused scale parameter retained for generic
  compatibility.

- test:

  For `anova`, `"Chisq"` (default) or `"none"`.

- type:

  For `fitted`, one of `"response"` (default), `"mean"`, `"dispersion"`,
  `"zero"`, or `"one"`.

- formula.:

  For `update`, a formula change following
  [`stats::update.formula()`](https://rdrr.io/r/stats/update.formula.html).

- evaluate:

  For `update`, logical; if `TRUE` (default) evaluates the updated call,
  otherwise returns the call unevaluated.

## Value

`coef`, `fitted`, and `weights` return numeric vectors (or `NULL` when a
boundary component or weights are absent); `vcov` and `confint` return
matrices (or `NULL` for an absent boundary component); `logLik` returns
a `"logLik"` object; `nobs` returns an integer; `AIC` and `BIC` return a
single number (or a data frame for several fits); `extractAIC` returns a
length-2 numeric vector; `anova` returns an `"anova"` data frame;
`formula`, `terms`, and `model.frame` return the corresponding model
objects; `update` returns a refitted `"simplex_zois"` object or
unevaluated call.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`predict.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_zois.md),
[`residuals.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/residuals.simplex_zois.md),
[`simulate.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/simulate.simplex_zois.md),
[`summary.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md)

## Examples

``` r
set.seed(10)
n <- 250
dat <- data.frame(x1 = rnorm(n))
mu <- simplex_linkinv(0.2 + 0.5 * dat$x1, "logit")
pi0 <- plogis(-1.6 - 0.4 * dat$x1)
u <- runif(n)
dat$y <- ifelse(u < pi0, 0, rsimplex(n, mu, 1.5))
fit0 <- fastsimplexzois(y ~ 1 | 1 | 1, data = dat, n_threads = 1L)
fit1 <- fastsimplexzois(y ~ x1 | 1 | x1, data = dat, n_threads = 1L)
coef(fit1)
#>        (Intercept)                 x1  (phi)_(Intercept) (zero)_(Intercept) 
#>          0.2016286          0.5228197          0.2848814         -2.0632803 
#>          (zero)_x1 
#>         -0.6928229 
logLik(fit1)
#> 'log Lik.' 64.23753 (df=5)
anova(fit0, fit1)
#> Likelihood Ratio Test Table
#> 
#> Model 1: y ~ 1 | 1 | 1
#> Model 2: y ~ x1 | 1 | x1
#>         Df LogLik Deviance  Pr(>Chi)    
#> Model 1  3 -9.994                       
#> Model 2  5 64.238   148.46 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
