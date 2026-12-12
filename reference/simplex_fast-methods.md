# Extractor Methods for Simplex Regression Fits

Standard extractor, inference and diagnostic methods for objects of
class `"simplex_fast"` produced by
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md).
They mirror the conventions of the corresponding generics for linear and
generalized linear models.

- `coef`:

  Returns the estimated coefficients. `model = "all"` returns the full
  vector, `"mean"` the mean submodel and `"dispersion"` the dispersion
  submodel.

- `vcov`:

  Returns the variance-covariance matrix of the estimable parameters for
  `"all"` (default), `"mean"` or `"dispersion"`.

- `logLik`:

  Returns the log-likelihood at the estimates, with attributes `df`
  (number of estimable parameters; aliased coefficients are not counted)
  and `nobs`, and class `"logLik"`. For `type = "ML"` it is the
  maximized log-likelihood; for `type = "REML"` it is the log-likelihood
  evaluated at the REML estimates, and the maximized restricted
  log-likelihood is stored as `reml_logLik`.

- `AIC`, `BIC`:

  Information criteria computed from `logLik`. For REML fits they use
  the log-likelihood evaluated at the REML estimates, which is not
  maximized, and a warning asks to compare models with `type = "ML"`
  fits.

- `nobs`:

  Returns the number of observations with positive prior weight, as
  [`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) does for `glm`
  fits. It is also used by `df.residual` and `BIC`.

- `fitted`:

  Returns the fitted means (`model = "mean"`) or fitted dispersions
  (`model = "dispersion"`).

- `residuals`:

  Returns residuals: `"quantile"` (the default; Dunn and Smyth, 1996,
  \\\Phi^{-1}\\F(y_i;\hat\mu_i,\hat\phi_i)\\\\, deterministic for the
  continuous simplex distribution), `"response"` (\\y - \hat\mu\\),
  `"pearson"` (\\(y - \hat\mu)/\sqrt{\hat\phi\\V(\hat\mu)}\\ with
  \\V(\mu) = \\\mu(1-\mu)\\^3\\), `"deviance"`
  (\\\mathrm{sign}(y-\hat\mu)\sqrt{d(y;\hat\mu)/\hat\phi}\\),
  `"stdPerr"` (standardized Pearson residuals using the exact simplex
  variance), `"stdscor"` (standardized score residuals), and `"adjvar"`
  (adjusted dependent variable on the mean link scale). With prior
  weights \\w_i\\, the Pearson, deviance, standardized Pearson and
  standardized score residuals are multiplied by \\\sqrt{w_i}\\, as in
  [`stats::residuals.glm()`](https://rdrr.io/r/stats/glm.summaries.html),
  so that the squared deviance residuals sum to the scaled deviance. The
  quantile, response and adjusted-dependent residuals are not weighted.

- `confint`:

  Returns Wald confidence intervals \\\hat\theta \pm
  z\_{1-\alpha/2}\\\mathrm{SE}(\hat\theta)\\ (`method = "wald"`,
  default) or profile-likelihood confidence intervals
  (`method = "profile"`).

- `weights`:

  Returns the prior observation weights (padded under `na.exclude`), or
  `NULL` for unweighted fits.

- `deviance`:

  Returns the unscaled deviance \\\sum_i w_i\\ d(y_i;\hat\mu_i)\\, or
  `type = "scaled"` for \\\sum_i w_i\\ d(y_i;\hat\mu_i)/\hat\phi_i\\,
  with \\w_i\\ the prior weights (1 when absent).

- `anova`:

  Compares two or more nested `"simplex_fast"` and/or
  `"simplex_fast_mixed"` fits via likelihood-ratio tests. When
  `boundary = TRUE` (default) and a consecutive pair differs solely by
  adding one random effect (unchanged fixed-effect degrees of freedom),
  computes the boundary-adjusted chi-bar-squared p-value of Self and
  Liang (1987) and Stram and Lee (1994). REML fits are compared through
  their restricted log-likelihoods `reml_logLik`, and only with other
  REML fits of the same kind (fixed-effects or mixed) that share the
  estimable mean design, response, prior weights, mean offset and mean
  link; any other combination involving a REML fit is an error asking to
  refit with `type = "ML"`.

- `extractAIC`:

  Returns `c(edf, AIC)` with penalty `k` (default `2`), enabling
  compatibility with stepwise selection utilities.

- `hatvalues`:

  Returns diagonal leverage values \\h\_{ii} = w\_{\mu,i}\\ x_i^\top
  (X^\top W\_\mu X)^{-1} x_i\\, with \\W\_\mu =
  \mathrm{diag}(w\_{\mu,i})\\ the expected Fisher information weights of
  the mean submodel, \\w\_{\mu,i} = w_i (\mu_i')^2 \[1/\\\hat\phi_i \hat
  u_i^3\\ + 3/\hat u_i\]\\, \\\hat u_i = \hat\mu_i(1 - \hat\mu_i)\\,
  which include the prior weights \\w_i\\. They sum to the number of
  estimable mean coefficients. A mean saturated at the numerical
  boundary of the link has leverage 0, as it does not contribute to the
  score.

- `cooks.distance`:

  Returns approximate Cook's distances \\D_i = r\_{S,i}^2 \\ h\_{ii} /
  \\p\_{\mathrm{est}} (1 - h\_{ii})^2\\\\ combining the (weighted)
  standardized score residuals and the leverages.

- `estfun`, `bread`:

  sandwich methods returning the per-observation score matrix \\\partial
  \ell_i / \partial \theta\\ and the inverse average information matrix
  \\n\\\widehat{\mathrm{Var}}(\hat\theta)\\ for robust sandwich
  covariance estimation.

- `model.matrix`:

  Returns the mean (`model = "mean"`) or dispersion
  (`model = "dispersion"`) design matrix. Requires `x = TRUE` or
  `model = TRUE` at fitting time.

- `terms`:

  Returns the `"terms"` object for the mean or dispersion submodel.

- `formula`:

  Returns the (multi-part) model formula.

- `model.frame`:

  Returns the stored model frame (requires `model = TRUE` at fitting
  time).

- `update`:

  Refits the model with a modified formula and/or arguments, preserving
  the multi-part (`|`) Formula structure.

## Usage

``` r
# S3 method for class 'simplex_fast'
coef(object, model = c("all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_fast'
vcov(object, model = c("all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_fast'
logLik(object, ...)

# S3 method for class 'simplex_fast'
nobs(object, ...)

# S3 method for class 'simplex_fast'
AIC(object, ..., k = 2)

# S3 method for class 'simplex_fast'
BIC(object, ...)

# S3 method for class 'simplex_fast'
fitted(object, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_fast'
residuals(
  object,
  type = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor", "adjvar"),
  ...
)

# S3 method for class 'simplex_fast'
deviance(object, type = c("unscaled", "scaled"), ...)

# S3 method for class 'simplex_fast'
anova(object, ..., test = c("Chisq", "none"), boundary = TRUE)

# S3 method for class 'simplex_fast'
extractAIC(fit, scale = 0, k = 2, ...)

# S3 method for class 'simplex_fast'
hatvalues(model, ...)

# S3 method for class 'simplex_fast'
cooks.distance(model, ...)

# S3 method for class 'simplex_fast'
estfun(x, ...)

# S3 method for class 'simplex_fast'
bread(x, ...)

# S3 method for class 'simplex_fast'
model.matrix(object, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_fast'
terms(x, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_fast'
formula(x, ...)

# S3 method for class 'simplex_fast'
model.frame(formula, ...)

# S3 method for class 'simplex_fast'
update(object, formula., ..., evaluate = TRUE)

# S3 method for class 'simplex_fast'
weights(object, ...)

# S3 method for class 'simplex_fast'
confint(object, parm, level = 0.95, method = c("wald", "profile"), ...)
```

## Arguments

- object, x, formula, fit:

  An object of class `"simplex_fast"` (the argument name matches the
  corresponding generic).

- model:

  For `hatvalues` and `cooks.distance`, an object of class
  `"simplex_fast"`. For `coef` and `vcov`, one of `"all"`, `"mean"` or
  `"dispersion"`; for `fitted`, `model.matrix` and `terms`, one of
  `"mean"` or `"dispersion"`.

- ...:

  Additional arguments passed to methods (for `anova`, additional fitted
  `"simplex_fast"` or `"simplex_fast_mixed"` models to compare).

- k:

  For `AIC` and `extractAIC`, numeric penalty per parameter (defaults to
  `2`).

- type:

  For `residuals`, one of `"quantile"`, `"response"`, `"pearson"`,
  `"deviance"`, `"stdPerr"`, `"stdscor"` or `"adjvar"`. For `deviance`,
  `"unscaled"` (default) or `"scaled"`.

- test:

  For `anova`, character string specifying the test statistic: `"Chisq"`
  (default) or `"none"`.

- boundary:

  For `anova`, logical; when `TRUE` (default), applies the asymptotic
  50:50 chi-bar-squared mixture p-value (\\\frac{1}{2}\chi^2_0 +
  \frac{1}{2}\chi^2_1\\ when comparing fixed vs. one random effect, or
  \\\frac{1}{2}\chi^2\_{q_0} + \frac{1}{2}\chi^2\_{q_0+1}\\ when
  comparing \\q_0\\ vs. \\q_0 + 1\\ random effects with identical
  fixed-effect degrees of freedom) instead of the standard \\\chi^2\\
  reference distribution.

- scale:

  For `extractAIC`, unused scale parameter retained for generic
  compatibility.

- formula.:

  For `update`, a change to the model formula, following the conventions
  of
  [`stats::update.formula()`](https://rdrr.io/r/stats/update.formula.html).

- evaluate:

  For `update`, logical; if `TRUE` (default) the updated call is
  evaluated and the refitted model returned, otherwise the updated call
  is returned unevaluated.

- parm:

  For `confint`, a specification of which parameters to report, either
  numeric indices (including negative indices) or parameter names.
  Defaults to all.

- level:

  For `confint`, the confidence level.

- method:

  For `confint`, `"wald"` (default) for Wald intervals or `"profile"`
  for profile-likelihood intervals.

## Value

`coef`, `fitted`, `residuals`, `hatvalues`, `cooks.distance`, `AIC`,
`BIC` and `nobs` return numeric vectors; `vcov`, `confint`,
`model.matrix`, `estfun` and `bread` return matrices; `logLik` returns a
`"logLik"` object; `deviance` returns a single number; `extractAIC`
returns a length-2 numeric vector; `anova` returns an `"anova"` data
frame; `terms`, `formula` and `model.frame` return the corresponding
model-description objects; `update` returns a refitted `"simplex_fast"`
object or an unevaluated call.

## References

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

Jorgensen, B. (1997). *The Theory of Dispersion Models*. Chapman & Hall,
London.

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*,
**82**(398), 605–610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Stram, D. O. and Lee, J. W. (1994). Variance components testing in the
longitudinal mixed effects model. *Biometrics*, **50**(4), 1171–1177.
[doi:10.2307/2533455](https://doi.org/10.2307/2533455)

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`summary.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md),
[`predict.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast.md),
[`plot.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md),
[`simulate.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/simulate.simplex_fast.md)

## Examples

``` r
set.seed(1)
n <- 300
dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
mu <- simplex_linkinv(0.2 + 0.7 * dat$x1, link = "logit")
dat$y <- rsimplex(n, mu, exp(-0.5 + 0.4 * dat$z1))
fit0 <- fastsimplexreg(y ~ 1 | z1, data = dat, n_threads = 1L)
fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L, x = TRUE)
coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept)          (phi)_z1 
#>         0.1950703         0.6843177        -0.4100963         0.4615958 
coef(fit, model = "mean")
#> (Intercept)          x1 
#>   0.1950703   0.6843177 
vcov(fit, model = "mean")
#>               (Intercept)            x1
#> (Intercept)  3.967385e-04 -2.862233e-05
#> x1          -2.862233e-05  3.131687e-04
logLik(fit)
#> 'log Lik.' 331.9836 (df=4)
AIC(fit)
#> [1] -655.9672
anova(fit0, fit)
#> Likelihood Ratio Test Table
#> 
#> Model 1: y ~ 1 | z1
#> Model 2: y ~ x1 | z1
#>         Df LogLik Deviance  Pr(>Chi)    
#> Model 1  3 109.34                       
#> Model 2  4 331.98   445.28 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
nobs(fit)
#> [1] 300
deviance(fit)
#> [1] 221.8609
head(fitted(fit))
#>         1         2         3         4         5         6 
#> 0.4418584 0.5795047 0.4069073 0.7835964 0.6036168 0.4094134 
head(residuals(fit, type = "stdscor"))
#>          1          2          3          4          5          6 
#>  0.2858385  0.5219814 -0.1188515 -1.4837641 -1.9375587  0.5034141 
head(hatvalues(fit))
#>           1           2           3           4           5           6 
#> 0.002695615 0.004257185 0.002187284 0.012422724 0.001499710 0.002550326 
head(cooks.distance(fit))
#>            1            2            3            4            5            6 
#> 1.107168e-04 5.849359e-04 1.551624e-05 1.402085e-02 2.823519e-03 3.248139e-04 
confint(fit)
#>                        2.5 %     97.5 %
#> (Intercept)        0.1560311  0.2341094
#> x1                 0.6496330  0.7190023
#> (phi)_(Intercept) -0.5701349 -0.2500577
#> (phi)_z1           0.3098414  0.6133501
head(model.matrix(fit, model = "mean"))
#>   (Intercept)         x1
#> 1           1 -0.6264538
#> 2           1  0.1836433
#> 3           1 -0.8356286
#> 4           1  1.5952808
#> 5           1  0.3295078
#> 6           1 -0.8204684
formula(fit)
#> y ~ x1 | z1
#> <environment: 0x60d2ccf4bba0>
```
