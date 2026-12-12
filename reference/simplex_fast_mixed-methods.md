# Extractor Methods for Simplex Mixed-Model Fits

Standard extractor methods for objects of class `"simplex_fast_mixed"`
produced by
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md).

- `coef`, `fixef`:

  Fixed-effect coefficients (`model = "all"`, `"mean"` or
  `"dispersion"`). `"all"` returns the mean block followed by the
  dispersion block with `(phi)_` prefixes. Aliased coefficients are
  `NA`. [`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html) is
  an alias for [`coef()`](https://rdrr.io/r/stats/coef.html) matching
  nlme/lme4 conventions. Random effects are obtained with
  [`ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html).

- `vcov`:

  Covariance matrix of the estimable parameters. `model = "fixed"`
  (default) returns the fixed-effects block conforming to
  [`coef()`](https://rdrr.io/r/stats/coef.html); `model = "all"` returns
  the full matrix including the packed log-Cholesky variance components
  `omega`; `"mean"` and `"dispersion"` return the respective submodel
  blocks.

- `logLik`:

  Marginal log-likelihood at the estimates (maximized for `type = "ML"`;
  evaluated at the REML estimates for `type = "REML"`), with `df` the
  number of estimable parameters (aliased coefficients excluded,
  variance components included) and `nobs`.

- `nobs`:

  Number of observations with positive prior weight; it is the sample
  size of `BIC` and of the residual degrees of freedom.

- `ngrps`:

  Number of groups with at least one such observation.

- `fitted`:

  Fitted means (conditional on the empirical-Bayes random effects) or
  fitted dispersions.

- `residuals`:

  Conditional residuals: `"quantile"` (default; Dunn and Smyth, 1996),
  `"response"`, `"pearson"`, `"deviance"`, `"stdPerr"`, `"stdscor"` or
  `"adjvar"`. With prior weights \\w_i\\, the `"pearson"`, `"deviance"`,
  `"stdPerr"` and `"stdscor"` residuals include the factor
  \\\sqrt{w_i}\\, as in `glm` and lme4 fits; the `"response"`,
  `"quantile"` and `"adjvar"` residuals are unweighted.

- `ranef`:

  Empirical-Bayes random-effect modes (`method = "mode"`, default) or
  adaptive Gauss-Hermite posterior means (`method = "mean"`), returned
  as a groups-by-`q` matrix; with `postVar = TRUE`, posterior
  covariances are attached as the `"postVar"` attribute. A group whose
  observations all have zero weight has random effect zero and
  covariance \\\hat\Sigma\\.

- `VarCorr`:

  The estimated random-effect covariance matrix \\\Sigma\\, with
  standard deviations and correlations.

- `confint`:

  Wald (`method = "wald"`, default) or profile-likelihood
  (`method = "profile"`) confidence intervals over the full parameter
  vector `c(beta, gamma, omega)` (with variance components on the
  unconstrained log-Cholesky scale). For `type = "REML"` fits the
  profile intervals use the marginal (ML) log-likelihood, with a
  warning.

- `weights`:

  Prior observation weights (padded under `na.exclude`), or `NULL` for
  unweighted fits.

- `deviance`:

  The unscaled deviance \\\sum_i d(y_i;\hat\mu_i)\\ (default) or
  `type = "scaled"` (\\\sum_i d(y_i;\hat\mu_i)/\hat\phi_i\\), evaluated
  at the conditional fitted means.

- `anova`:

  Compares two or more nested `"simplex_fast_mixed"` and/or
  `"simplex_fast"` fits via marginal likelihood-ratio tests. When
  `boundary = TRUE` (default) and a consecutive pair differs solely by
  adding one random effect (unchanged fixed-effect degrees of freedom),
  computes the boundary-adjusted chi-bar-squared p-value of Self and
  Liang (1987) and Stram and Lee (1994). `type = "REML"` fits can be
  compared only with other `type = "REML"` mixed fits that share the
  response, the weights, the mean link, `nAGQ` and the fixed-effect mean
  design (including its offset); the REML log-likelihoods are then used.
  Any other comparison involving a REML mixed fit stops with a request
  to refit with `type = "ML"`.

- `extractAIC`:

  Returns `c(edf, AIC)` with penalty `k` (default `2`), with the same
  warning as `AIC` and `BIC` for `type = "REML"` fits.

- `model.matrix`:

  The mean (`model = "mean"`), dispersion (`"dispersion"`) or
  random-effects (`"random"`) design matrix. Requires `x = TRUE` or
  `model = TRUE` at fitting time.

- `terms`:

  The `"terms"` object of the mean, dispersion or random-effects part.

- `formula`:

  Returns the (multi-part) fixed-effects model formula.

- `model.frame`:

  Returns the stored model frame (requires `model = TRUE` at fitting
  time).

- `update`:

  Refits the model with a modified formula and/or arguments, preserving
  the multi-part (`|`) Formula structure.

- `simulate`:

  Draws `nsim` response vectors with
  [`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
  either conditional on the estimated random effects (`re.form = NULL`,
  default) or unconditionally by simulating fresh cluster random effects
  from \\N_q(0, \hat\Sigma)\\ (`re.form = NA`, `~0` or `~-1`). For fits
  with `na.action = na.exclude` the omitted observations are rows of
  `NA`, as in [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  and [`residuals()`](https://rdrr.io/r/stats/residuals.html).

## Usage

``` r
# S3 method for class 'simplex_fast_mixed'
AIC(object, ..., k = 2)

# S3 method for class 'simplex_fast_mixed'
BIC(object, ...)

# S3 method for class 'simplex_fast_mixed'
coef(object, model = c("all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_fast_mixed'
fixef(object, model = c("all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_fast_mixed'
vcov(object, model = c("fixed", "all", "mean", "dispersion"), ...)

# S3 method for class 'simplex_fast_mixed'
weights(object, ...)

# S3 method for class 'simplex_fast_mixed'
confint(object, parm, level = 0.95, method = c("wald", "profile"), ...)

# S3 method for class 'simplex_fast_mixed'
logLik(object, ...)

# S3 method for class 'simplex_fast_mixed'
nobs(object, ...)

# S3 method for class 'simplex_fast_mixed'
fitted(object, model = c("mean", "dispersion"), ...)

# S3 method for class 'simplex_fast_mixed'
residuals(
  object,
  type = c("quantile", "response", "pearson", "deviance", "stdPerr", "stdscor", "adjvar"),
  ...
)

# S3 method for class 'simplex_fast_mixed'
deviance(object, type = c("unscaled", "scaled"), ...)

# S3 method for class 'simplex_fast_mixed'
anova(object, ..., test = c("Chisq", "none"), boundary = TRUE)

# S3 method for class 'simplex_fast_mixed'
extractAIC(fit, scale = 0, k = 2, ...)

# S3 method for class 'simplex_fast_mixed'
model.matrix(object, model = c("mean", "dispersion", "random"), ...)

# S3 method for class 'simplex_fast_mixed'
terms(x, model = c("mean", "dispersion", "random"), ...)

# S3 method for class 'simplex_fast_mixed'
formula(x, ...)

# S3 method for class 'simplex_fast_mixed'
model.frame(formula, ...)

# S3 method for class 'simplex_fast_mixed'
update(object, formula., ..., evaluate = TRUE)

# S3 method for class 'simplex_fast_mixed'
simulate(object, nsim = 1, seed = NULL, re.form = NULL, ...)

# S3 method for class 'simplex_fast_mixed'
ranef(object, postVar = FALSE, method = c("mode", "mean"), ...)

# S3 method for class 'simplex_fast_mixed'
VarCorr(x, sigma = 1, ...)
```

## Arguments

- object, x, formula, fit:

  A fitted `"simplex_fast_mixed"` object (the argument name matches the
  corresponding generic).

- ...:

  Additional arguments passed to methods (for `anova`, additional fitted
  `"simplex_fast_mixed"` or `"simplex_fast"` models to compare).

- k:

  For `extractAIC`, numeric penalty per parameter (defaults to `2`).

- model:

  For `coef` and `fixef`, one of `"all"`, `"mean"` or `"dispersion"`;
  for `vcov`, one of `"fixed"` (default), `"all"`, `"mean"` or
  `"dispersion"`; for `fitted`, one of `"mean"` or `"dispersion"`; for
  `model.matrix` and `terms`, one of `"mean"`, `"dispersion"` or
  `"random"`.

- parm:

  For `confint`, which parameters to report: numeric positions
  (including negative indices) or names, over the full vector
  `c(beta, gamma, omega)`. Defaults to all.

- level:

  For `confint`, the confidence level.

- method:

  For `ranef`, `"mode"` (default, empirical-Bayes posterior modes) or
  `"mean"` (adaptive Gauss-Hermite posterior means). For `confint`,
  `"wald"` (default) or `"profile"`.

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

- nsim:

  For `simulate`, the number of response vectors to draw.

- seed:

  For `simulate`, an optional seed, handled as in
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html).

- re.form:

  For `simulate`, controls how random effects are handled: `NULL`
  (default) simulates conditionally on the estimated random effects,
  while `NA`, `~0` or `~-1` simulates unconditionally by drawing fresh
  cluster random effects from \\N_q(0, \hat\Sigma)\\.

- postVar:

  For `ranef`, logical; attach posterior covariances. Modes and
  covariances are evaluated at the estimates stored in the fit. A
  cluster whose conditional mode is not found has `NA` in both, with a
  warning.

- sigma:

  For `VarCorr`, present to match the signature of
  [`nlme::VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html).
  Supplying anything other than `1` raises a warning and is ignored.

## Value

`coef`, `fixef`, `fitted` and `residuals` return numeric vectors;
`vcov`, `confint` and `model.matrix` return matrices; `ranef` returns a
matrix; `VarCorr` returns the covariance matrix with
`stddev`/`correlation` attributes; `logLik` returns a `"logLik"` object;
`deviance` returns a single number; `extractAIC` returns a length-2
numeric vector; `anova` returns an `"anova"` data frame; `terms`,
`formula` and `model.frame` return the corresponding model-description
objects; `update` returns a refitted `"simplex_fast_mixed"` object or
unevaluated call; `simulate` returns a `data.frame` with `nsim` columns
(`sim_1`, `sim_2`, ...).

## References

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*,
**82**(398), 605–610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Stram, D. O. and Lee, J. W. (1994). Variance components testing in the
longitudinal mixed effects model. *Biometrics*, **50**(4), 1171–1177.
[doi:10.2307/2533455](https://doi.org/10.2307/2533455)

## See also

[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)

## Examples

``` r
set.seed(1)
J <- 40; nj <- 8; n <- J * nj
dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
b <- rnorm(J, 0, 0.7)[dat$g]
dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
fit0 <- fastsimplexregmixed(y ~ 1, random = ~ 1 | g, data = dat,
                            nAGQ = 7, n_threads = 1)
fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                           nAGQ = 7, n_threads = 1)

coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept) 
#>         0.3410841        -0.5725670         0.1107283 
vcov(fit)
#>                     (Intercept)            x1 (phi)_(Intercept)
#> (Intercept)        1.464806e-02 -5.058474e-06     -2.159685e-05
#> x1                -5.058474e-06  6.805795e-04     -4.654877e-06
#> (phi)_(Intercept) -2.159685e-05 -4.654877e-06      7.153339e-03
vcov(fit, model = "all")
#>                     (Intercept)            x1 (phi)_(Intercept)
#> (Intercept)        1.464806e-02 -5.058474e-06     -2.159685e-05
#> x1                -5.058474e-06  6.805795e-04     -4.654877e-06
#> (phi)_(Intercept) -2.159685e-05 -4.654877e-06      7.153339e-03
#> logsd.(Intercept) -3.181293e-05  2.081024e-04     -2.073717e-04
#>                   logsd.(Intercept)
#> (Intercept)           -3.181293e-05
#> x1                     2.081024e-04
#> (phi)_(Intercept)     -2.073717e-04
#> logsd.(Intercept)      1.351850e-02
VarCorr(fit)
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5617   0.7495
head(ranef(fit))
#>   (Intercept)
#> 1   0.8802828
#> 2   1.0375039
#> 3   0.5322452
#> 4  -1.6966210
#> 5   0.5896761
#> 6   0.1134635
confint(fit)
#>                         2.5 %      97.5 %
#> (Intercept)        0.10387121  0.57829691
#> x1                -0.62369834 -0.52143558
#> (phi)_(Intercept) -0.05504036  0.27649701
#> logsd.(Intercept) -0.51623833 -0.06047189
anova(fit0, fit)
#> Likelihood Ratio Test Table
#> 
#> Model 1: y ~ 1 | random = ~1 | g
#> Model 2: y ~ x1 | random = ~1 | g
#>         Df LogLik Deviance  Pr(>Chi)    
#> Model 1  3 136.91                       
#> Model 2  4 269.87   265.92 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
ngrps(fit)
#> [1] 40
deviance(fit)
#> [1] 314.2069
formula(fit)
#> y ~ x1
#> <environment: 0x63de67b960f0>
head(model.matrix(fit, "random"))
#>   (Intercept)
#> 1           1
#> 2           1
#> 3           1
#> 4           1
#> 5           1
#> 6           1
head(simulate(fit, nsim = 2, seed = 1))
#>       sim_1     sim_2
#> 1 0.8615928 0.8659729
#> 2 0.8190643 0.5228179
#> 3 0.8878083 0.8830729
#> 4 0.5020941 0.6995746
#> 5 0.6218005 0.6290025
#> 6 0.9252704 0.9187389
```
