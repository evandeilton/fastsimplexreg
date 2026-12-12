# Extractor Methods for Simplex GEE Fits

Standard extractor and inference methods for objects of class
`"simplex_gee"` produced by
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md).

- `coef`:

  Returns estimated regression coefficients (`model = "all"`, `"mean"`,
  or `"dispersion"`). Aliased coefficients are `NA`.

- `vcov`:

  Returns the cluster-robust Liang–Zeger sandwich covariance matrix
  (`type = "robust"`, default) or the model-based covariance matrix
  (`type = "naive"`) for `"all"`, `"mean"`, or `"dispersion"`.

- `confint`:

  Returns Wald confidence intervals using either robust
  (`type = "robust"`, default) or model-based (`type = "naive"`)
  standard errors.

- `fitted`:

  Returns fitted marginal means (`model = "mean"`) or fitted dispersions
  (`model = "dispersion"`), respecting
  [`na.exclude()`](https://rdrr.io/r/stats/na.fail.html).

- `residuals`:

  Returns marginal residuals: `"quantile"` (default), `"response"`,
  `"pearson"`, `"deviance"`, `"stdPerr"`, `"stdscor"`, or `"adjvar"`.
  With prior weights \\w\_{ij}\\, `"pearson"`, `"deviance"`, `"stdPerr"`
  and `"stdscor"` include the factor \\\sqrt{w\_{ij}}\\, as in
  [`stats::residuals.glm()`](https://rdrr.io/r/stats/glm.summaries.html);
  `"quantile"`, `"response"` and `"adjvar"` are unweighted.

- `deviance`:

  Returns the marginal unscaled deviance \\\sum_i d(y_i;\hat\mu_i)\\
  (default) or `type = "scaled"` (\\\sum_i
  d(y_i;\hat\mu_i)/\hat\phi_i\\).

- `nobs`, `ngrps`:

  Return the number of observations and the number of clusters with
  positive weight.

- `formula`, `terms`, `model.frame`, `model.matrix`:

  Return the model formula, submodel terms, stored model frame, and
  design matrices.

- `weights`:

  Returns the prior observation weights (or `NULL` when unweighted),
  padded for [`na.exclude()`](https://rdrr.io/r/stats/na.fail.html).

- `update`:

  Refits the GEE model with a modified formula and/or arguments.

## Usage

``` r
# S3 method for class 'simplex_gee'
coef(object, model = c("all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_gee'
vcov(
  object,
  type = c("robust", "naive"),
  model = c("all", "mean", "dispersion"),
  ...
)

# S3 method for class 'simplex_gee'
confint(object, parm, level = 0.95, type = c("robust", "naive"), ...)

# S3 method for class 'simplex_gee'
fitted(object, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_gee'
residuals(
  object,
  type = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor", "adjvar"),
  ...
)

# S3 method for class 'simplex_gee'
deviance(object, type = c("unscaled", "scaled"), ...)

# S3 method for class 'simplex_gee'
nobs(object, ...)

# S3 method for class 'simplex_gee'
ngrps(object, ...)

# S3 method for class 'simplex_gee'
formula(x, ...)

# S3 method for class 'simplex_gee'
terms(x, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_gee'
model.frame(formula, ...)

# S3 method for class 'simplex_gee'
model.matrix(object, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_gee'
update(object, formula., ..., evaluate = TRUE)

# S3 method for class 'simplex_gee'
weights(object, ...)
```

## Arguments

- object, x, formula:

  A fitted `"simplex_gee"` object (the argument name matches the
  corresponding generic).

- model:

  For `coef` and `vcov`, one of `"all"`, `"mean"`, or `"dispersion"`;
  for `fitted`, `terms`, and `model.matrix`, one of `"mean"` or
  `"dispersion"`.

- ...:

  Additional arguments passed to methods.

- type:

  For `vcov` and `confint`, `"robust"` (default) or `"naive"`. For
  `residuals`, one of `"quantile"`, `"response"`, `"pearson"`,
  `"deviance"`, `"stdPerr"`, `"stdscor"`, or `"adjvar"`. For `deviance`,
  `"unscaled"` (default) or `"scaled"`.

- parm:

  For `confint`, numeric indices (including negative indices) or
  parameter names selecting parameters to report. Defaults to all.

- level:

  For `confint`, the confidence level (default `0.95`).

- formula.:

  For `update`, a formula change following
  [`stats::update.formula()`](https://rdrr.io/r/stats/update.formula.html).

- evaluate:

  For `update`, logical; if `TRUE` (default) evaluates the updated call
  and returns the refitted model, otherwise returns the call.

## Value

`coef`, `fitted`, `residuals`, and `weights` return numeric vectors (or
`NULL` for unweighted `weights`); `vcov`, `confint`, and `model.matrix`
return matrices; `deviance` returns a scalar numeric; `nobs` and `ngrps`
return scalar integers; `formula`, `terms`, and `model.frame` return the
corresponding model objects; `update` returns a refitted `"simplex_gee"`
object or unevaluated call.

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`summary.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md),
[`predict.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_gee.md),
[`plot.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_gee.md)

## Examples

``` r
set.seed(1)
M <- 30; ni <- 4; N <- M * ni
dat <- data.frame(
  subject = factor(rep(seq_len(M), each = ni)),
  visit = rep(seq_len(ni), times = M),
  x1 = rnorm(N)
)
b <- rnorm(M, 0, 0.35)[dat$subject]
dat$y <- rsimplex(N, simplex_linkinv(0.1 + 0.5 * dat$x1 + b, "logit"), 1.5)
fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                      corr = "Exc", n_threads = 1L)
coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept) 
#>       -0.01275067        0.51920762        0.85689426 
vcov(fit, type = "robust")
#>                     (Intercept)            x1 (phi)_(Intercept)
#> (Intercept)        0.0053608444 -0.0001698323       0.003361709
#> x1                -0.0001698323  0.0023011039      -0.001368168
#> (phi)_(Intercept)  0.0033617087 -0.0013681684       0.021374393
confint(fit)
#>                        2.5 %    97.5 %
#> (Intercept)       -0.1562549 0.1307536
#> x1                 0.4251885 0.6132267
#> (phi)_(Intercept)  0.5703478 1.1434407
ngrps(fit)
#> [1] 30
deviance(fit)
#> [1] 277.9883
```
