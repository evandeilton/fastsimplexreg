# Fit a Fast Simplex Regression with Variable Dispersion

Fits, by maximum likelihood, a simplex regression model with separate
submodels for the mean and the dispersion. The formula interface uses
the multi-part formulas of the Formula package:

`y ~ x1 + x2 | z1 + z2`

The first right-hand side component models the mean \\\mu\\; the second
component models the dispersion \\\phi\\. When the second component is
omitted, as in `y ~ x1 + x2`, the dispersion is constant (equivalent to
`| 1`). A low-level matrix interface, `fastsimplexreg.fit()`, is also
provided for direct calls without formula parsing.

The mean supports the `logit`, `probit`, `cloglog`, `neglog` (`loglog`)
and `cauchit` links; the dispersion supports the `log` (default), `sqrt`
and `identity` links. Estimation defaults to maximum likelihood
(`type = "ML"`) with optional restricted maximum likelihood
(`type = "REML"`) for small-sample dispersion bias reduction. The
log-likelihood, analytic score, analytic observed and expected
information matrices, link transformations and native optimizer run
entirely in C++ with optional OpenMP parallelism.

## Usage

``` r
fastsimplexreg(
  formula,
  data,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  start = NULL,
  maxit = 300L,
  rel_tol = 1e-09,
  grad_tol = 1e-06,
  n_threads = 1L,
  inference = TRUE,
  information = c("observed", "expected"),
  hessian_rel_step = 1e-05,
  trace = FALSE,
  subset = NULL,
  na.action = stats::na.omit,
  model = TRUE,
  x = FALSE,
  y = TRUE,
  control = NULL,
  link.phi = c("log", "sqrt", "identity"),
  type = c("ML", "REML"),
  weights = NULL
)

fastsimplexreg.fit(
  y,
  X,
  Z = NULL,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  start = NULL,
  maxit = 300L,
  rel_tol = 1e-09,
  grad_tol = 1e-06,
  n_threads = 1L,
  inference = TRUE,
  information = c("observed", "expected"),
  offset_mu = NULL,
  offset_phi = NULL,
  trace = FALSE,
  control = NULL,
  link.phi = c("log", "sqrt", "identity"),
  type = c("ML", "REML"),
  weights = NULL
)
```

## Arguments

- formula:

  A multi-part formula, for example `y ~ x1 + x2 | z1 + z2`. Each part
  may carry its own [`offset()`](https://rdrr.io/r/stats/offset.html)
  term: in `y ~ x1 + offset(a) | z1 + offset(b)`, `a` is added to the
  mean linear predictor and `b` to the dispersion linear predictor, each
  on its own link scale, and neither is estimated. The two are kept
  separate and are rebuilt from `newdata` in
  [`predict.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast.md).

- data:

  A `data.frame` (or object coercible to one) containing the response
  and covariates.

- link:

  Character string selecting the mean link: `"logit"`, `"probit"`,
  `"cloglog"`, `"neglog"`, `"loglog"` (alias for `"neglog"`) or
  `"cauchit"`.

- start:

  Optional numeric starting vector `c(beta, gamma)`. When `NULL`,
  offset-aware link-specific starting values are computed in C++. `beta`
  and `gamma` correspond to the non-aliased columns of `X` and `Z`.

- maxit:

  Integer; the maximum number of optimizer iterations.

- rel_tol:

  Numeric; tolerance on the relative change of the objective between
  iterations, \\\|f\_{k-1} - f_k\| / (1 + \|f\_{k-1}\|)\\.

- grad_tol:

  Numeric; absolute tolerance on the infinity norm of the gradient of
  the negative log-likelihood.

- n_threads:

  Integer number of OpenMP threads. Use `0L` to request all threads
  available to the backend. Defaults to `1L` (serial). Results are
  reproducible for a fixed `n_threads`; across different thread counts,
  floating-point reduction order can introduce rounding-level
  differences.

- inference:

  Logical; if `TRUE`, computes the information matrix, the
  variance-covariance matrix and the standard errors.

- information:

  Character; which information matrix to invert for the standard errors.
  `"observed"` (default) uses the exact analytic observed information
  (negative Hessian of the log-likelihood). `"expected"` uses the exact
  closed-form Fisher information, which for the simplex distribution is
  block diagonal in \\(\beta, \gamma)\\ and positive definite by
  construction.

- hessian_rel_step:

  Numeric; positive scalar retained for interface compatibility.
  Observed information for fixed-effects models is evaluated
  analytically.

- trace:

  Logical; if `TRUE`, prints optimizer progress.

- subset:

  Optional expression selecting a subset of observations, evaluated
  inside `data` as in [`stats::lm()`](https://rdrr.io/r/stats/lm.html) –
  for example `subset = x1 > 0`. A plain index, logical or row-name
  vector also works. An `NA` in a logical subset drops that row.

- na.action:

  A function indicating how to handle missing values (such as
  [`stats::na.omit()`](https://rdrr.io/r/stats/na.fail.html) or
  [`stats::na.exclude()`](https://rdrr.io/r/stats/na.fail.html)).

- model:

  Logical; if `TRUE`, stores the model frame in the fitted object.

- x:

  Logical; if `TRUE`, stores the design matrices `X` and `Z`.

- y:

  Logical; if `TRUE`, stores the response in the fitted object. For
  `fastsimplexreg.fit()`, a numeric response vector strictly inside
  \\(0, 1)\\.

- control:

  Optional control list created by
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md).
  When supplied, its entries supply defaults for `maxit`, `rel_tol`,
  `grad_tol`, `n_threads`, `inference`, `information`,
  `hessian_rel_step` and `trace` unless overridden by explicit arguments
  in the call.

- link.phi:

  Character string selecting the dispersion link: `"log"` (default),
  `"sqrt"` or `"identity"`.

- type:

  Character string selecting the estimation criterion: `"ML"` (default,
  maximum likelihood) or `"REML"` (restricted maximum likelihood,
  adjusting dispersion estimation for the degrees of freedom used by the
  mean submodel).

- weights:

  Optional non-negative finite prior observation weights with strictly
  positive sum. In `fastsimplexreg()`, evaluated inside `data` first and
  then in the calling frame (matching
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) and
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html)) and aligned with
  `subset` and `na.action`. In `fastsimplexreg.fit()`, a numeric vector
  of length `length(y)`.

- X:

  For `fastsimplexreg.fit()`, numeric design matrix for the mean
  submodel.

- Z:

  For `fastsimplexreg.fit()`, optional numeric design matrix for the
  dispersion submodel. When `NULL`, a constant intercept column is used.

- offset_mu, offset_phi:

  For `fastsimplexreg.fit()`, optional numeric offset vectors for the
  mean and dispersion linear predictors.

## Value

For `fastsimplexreg()`, an object of S3 class `"simplex_fast"`: a list
whose main components are `coefficients` (a list with `mean` and
`dispersion` estimates), `par` (the full coefficient vector, with `NA`
for aliased columns), `aliased`, `standard_errors`, `vcov`, `hessian`,
`inference`, `information`, `fitted.values` (fitted means),
`dispersion.values` (fitted dispersions), `linear.predictors`,
`residuals` (response residuals), `pseudo.r.squared` (squared
correlation between \\g(y)\\ and \\\hat\eta\_\mu\\, following Ferrari
and Cribari-Neto, 2004; `0` for intercept-only fits), `logLik`, `AIC`,
`BIC`, `nobs`, `df.residual`, `convergence`, `message`, `iterations`,
`gradient` and the stored `terms`/`design` metadata used for prediction.
Inference diagnostics are also stored: `vcov_rank`, `vcov_pseudo`,
`vcov_eigenvalues`, `vcov_condition` and `n_saturated`. Standard errors
of unidentified parameters are `NA`, never `0`.

For `fastsimplexreg.fit()`, a plain list containing the estimation and
inference components without formula/model-frame metadata.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

Cox, D. R. and Reid, N. (1987). Parameter orthogonality and approximate
conditional inference. *Journal of the Royal Statistical Society: Series
B (Methodological)*, **49**(1), 1–39.
[doi:10.1111/j.2517-6161.1987.tb01422.x](https://doi.org/10.1111/j.2517-6161.1987.tb01422.x)

Ferrari, S. L. P. and Cribari-Neto, F. (2004). Beta regression for
modelling rates and proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.
[doi:10.1080/0266476042000214501](https://doi.org/10.1080/0266476042000214501)

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

Efron, B. and Hinkley, D. V. (1978). Assessing the accuracy of the
maximum likelihood estimator: observed versus expected Fisher
information. *Biometrika*, **65**(3), 457–483.
[doi:10.1093/biomet/65.3.457](https://doi.org/10.1093/biomet/65.3.457)

## See also

[`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md),
[`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`simplex_linkinv()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md),
[`predict.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast.md),
[`summary.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md)

## Examples

``` r
# Simulated data with variable dispersion.
set.seed(123)
n <- 500
dat <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4), z1 = rnorm(n))
mu <- simplex_linkinv(-0.4 + 0.8 * dat$x1 - 0.5 * dat$x2, link = "logit")
phi <- exp(-1 + 0.6 * dat$z1)
dat$y <- rsimplex(n, mu, phi)

fit <- fastsimplexreg(y ~ x1 + x2 | z1, data = dat, link = "logit",
                      n_threads = 1L)
summary(fit)
#> 
#> Call:
#> fastsimplexreg(formula = y ~ x1 + x2 | z1, data = dat, link = "logit", 
#>     n_threads = 1L)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.74669 -0.66921  0.00848  0.69170  3.50068 
#> 
#> Coefficients (mean model with logit link):
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.402296   0.013259  -30.34   <2e-16 ***
#> x1           0.798845   0.008579   93.11   <2e-16 ***
#> x2          -0.502866   0.020845  -24.12   <2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -1.06349    0.06326  -16.81   <2e-16 ***
#> z1           0.65605    0.05964   11.00   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: 778.1 | AIC: -1546 | BIC: -1525 
#> Deviance: 227.8 | Pseudo R-squared: 0.8816 | Observations: 500 | Iterations: 8 
#> Convergence: 0 - Converged: relative objective tolerance satisfied. 
coef(fit)
#>       (Intercept)                x1                x2 (phi)_(Intercept) 
#>        -0.4022961         0.7988451        -0.5028659        -1.0634889 
#>          (phi)_z1 
#>         0.6560537 
head(predict(fit, type = "both"))
#>          mu       phi
#> 1 0.2994267 0.9472463
#> 2 0.3575136 0.3212728
#> 3 0.6990694 0.4829044
#> 4 0.2996769 0.3972772
#> 5 0.3096233 0.3055646
#> 6 0.7246758 0.3190289

# Low-level matrix interface.
X <- model.matrix(~ x1 + x2, data = dat)
Z <- model.matrix(~ z1, data = dat)
raw_fit <- fastsimplexreg.fit(dat$y, X, Z, link = "logit")
raw_fit$coefficients
#> $mean
#> (Intercept)          x1          x2 
#>  -0.4022961   0.7988451  -0.5028659 
#> 
#> $dispersion
#> (Intercept)          z1 
#>  -1.0634889   0.6560537 
#> 

# Real data: reading accuracy from the 'betareg' package.
if (requireNamespace("betareg", quietly = TRUE)) {
  data("ReadingSkills", package = "betareg")
  rs <- fastsimplexreg(accuracy ~ dyslexia + iq | dyslexia,
                       data = ReadingSkills, link = "logit")
  summary(rs)
}
#> 
#> Call:
#> fastsimplexreg(formula = accuracy ~ dyslexia + iq | dyslexia, 
#>     data = ReadingSkills, link = "logit")
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.37009 -0.80218  0.14154  0.90867  1.55584 
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.37697    0.15352   8.969  < 2e-16 ***
#> dyslexia    -0.97657    0.15485  -6.307 2.85e-10 ***
#> iq          -0.04369    0.07130  -0.613     0.54    
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   1.4242     0.2152   6.617 3.66e-11 ***
#> dyslexia     -2.6917     0.2162 -12.450  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: 68.01 | AIC:  -126 | BIC: -117.1 
#> Deviance:  1538 | Pseudo R-squared: 0.5383 | Observations: 44 | Iterations: 9 
#> Convergence: 0 - Converged: gradient tolerance satisfied. 
```
