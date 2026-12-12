# Tidying Methods for Simplex Regression Fits

Implements the `tidy()`, `glance()` and `augment()` generics from the
generics (and broom) package for objects of class `"simplex_fast"`
produced by
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
and `"simplex_fast_mixed"` produced by
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).
Methods are registered lazily via delayed S3 registration so no hard
runtime dependency on generics or broom is required.

- `tidy`:

  Returns a `data.frame` summarizing estimated parameters, standard
  errors, Wald z-statistics, p-values and optional Wald confidence
  intervals. For `"simplex_fast"`, columns are `component` (`"mean"` or
  `"dispersion"`), `term`, `estimate`, `std.error`, `statistic` and
  `p.value` (plus `conf.low` and `conf.high` when `conf.int = TRUE`).
  For `"simplex_fast_mixed"`, columns `effect` (`"fixed"` or
  `"ran_pars"`) and `group` are included; random-effect standard
  deviations (`sd__*`) and correlations (`cor__*`) are extracted when
  `"ran_pars"` is included in `effects`.

- `glance`:

  Returns a one-row `data.frame` of model-level fit statistics:
  `pseudo.r.squared`, `logLik`, `AIC`, `BIC`, `deviance`, `df.residual`
  and `nobs` (plus `ngrps` and `nAGQ` for mixed models).

- `augment`:

  Returns a `data.frame` combining observation-level data with fitted
  values (`.fitted` and `.fitted.dispersion`) and, when `newdata` is
  `NULL`, residuals (`.resid`) and (for `"simplex_fast"`) leverages
  (`.hat`) and Cook's distances (`.cooksd`).

## Usage

``` r
# S3 method for class 'simplex_fast'
tidy(x, conf.int = FALSE, conf.level = 0.95, exponentiate = FALSE, ...)

# S3 method for class 'simplex_fast'
glance(x, ...)

# S3 method for class 'simplex_fast'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "mean", "dispersion", "link"),
  type.residuals = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor",
    "adjvar"),
  ...
)

# S3 method for class 'simplex_fast_mixed'
tidy(
  x,
  effects = c("fixed", "ran_pars"),
  conf.int = FALSE,
  conf.level = 0.95,
  exponentiate = FALSE,
  ...
)

# S3 method for class 'simplex_fast_mixed'
glance(x, ...)

# S3 method for class 'simplex_fast_mixed'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "mean", "marginal", "dispersion", "link"),
  type.residuals = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor",
    "adjvar"),
  re.form = NULL,
  ...
)
```

## Arguments

- x:

  A fitted `"simplex_fast"` or `"simplex_fast_mixed"` object.

- conf.int:

  Logical; if `TRUE`, include Wald confidence interval columns
  `conf.low` and `conf.high`. When the covariance matrix is unavailable
  (e.g., `inference = FALSE`), interval bounds are returned as `NA`.

- conf.level:

  Numeric confidence level strictly between `0` and `1` (default
  `0.95`), used when `conf.int = TRUE`.

- exponentiate:

  Logical; if `TRUE`, exponentiate fixed-effect parameter estimates (and
  confidence bounds when `conf.int = TRUE`). For mixed models,
  random-effect standard deviations and correlations are never
  exponentiated.

- ...:

  Additional arguments, currently ignored.

- data:

  Optional `data.frame` used as the base table in `augment()` when
  `newdata` is `NULL`. Defaults to `model.frame(x)`. It must have one
  row per fitted observation, including those with zero weight (which
  `nobs(x)` does not count), or the `na.exclude`-padded length.

- newdata:

  Optional `data.frame` of new observations for prediction in
  `augment()`. When supplied, residual and diagnostic columns are
  omitted.

- type.predict:

  Character string passed to
  [`predict()`](https://rdrr.io/r/stats/predict.html) controlling the
  scale of `.fitted`: `"response"` (default), `"mean"`, `"dispersion"`,
  `"link"` (using the mean linear predictor), or `"marginal"` (for
  `"simplex_fast_mixed"` fits).

- type.residuals:

  Character string passed to
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) controlling
  the `.resid` column: `"quantile"` (default), `"response"`,
  `"pearson"`, `"deviance"`, `"stdPerr"`, `"stdscor"` or `"adjvar"`.

- effects:

  Character vector specifying which components to include for
  `"simplex_fast_mixed"` fits: `"fixed"`, `"ran_pars"`, or both
  (default).

- re.form:

  For `augment.simplex_fast_mixed()`, controls random effects in
  predictions; forwarded to
  [`predict.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast_mixed.md)
  (`NULL` for conditional predictions, `NA`/`~0`/`~-1` for
  population-level predictions).

## Value

A `data.frame` containing coefficient summaries (`tidy`), a one-row
model summary (`glance`), or observation-level augmented data
(`augment`).

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md),
[`summary.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md),
[`summary.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast_mixed.md)

## Examples

``` r
if (requireNamespace("generics", quietly = TRUE)) {
  set.seed(1)
  n <- 200
  dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
  dat$y <- rsimplex(n, mu, exp(-0.4 + 0.3 * dat$z1))
  fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
  generics::tidy(fit, conf.int = TRUE)
  generics::glance(fit)
  head(generics::augment(fit))
}
#>           y         x1         z1   .fitted .fitted.dispersion      .resid
#> 1 0.5709939 -0.6264538  0.4094018 0.4482751          0.8338638  1.11994974
#> 2 0.4993093  0.1836433  1.6888733 0.5762781          0.9842304 -0.67094016
#> 3 0.3841974 -0.8356286  1.5865884 0.4156491          0.9712717 -0.23150986
#> 4 0.7782325  1.5952808 -0.3309078 0.7694484          0.7575905  0.04169775
#> 5 0.5598564  0.3295078 -2.2852355 0.5987528          0.5881061 -0.46139479
#> 6 0.3132867 -0.8204684  2.4976616 0.4179925          1.0929768 -0.84923395
#>          .hat      .cooksd
#> 1 0.006845669 0.0040482164
#> 2 0.003907722 0.0007254454
#> 3 0.007497727 0.0002327647
#> 4 0.020963101 0.0001863519
#> 5 0.006521451 0.0005630938
#> 6 0.006674403 0.0021796441
```
