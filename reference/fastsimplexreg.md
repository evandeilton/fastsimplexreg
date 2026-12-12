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

  Numeric; convergence tolerance on the Newton decrement \\g^\top H^{-1}
  g\\ when the Hessian \\H\\ is positive definite, and on \\\max_j
  \|g_j\|\\ otherwise (see Details).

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
  (negative Hessian of the log-likelihood), as recommended by Efron and
  Hinkley (1978). `"expected"` uses the exact closed-form Fisher
  information, which for the simplex distribution is block diagonal in
  \\(\beta, \gamma)\\ and positive definite by construction.

- trace:

  Logical; if `TRUE`, prints optimizer progress. The gradient shown
  refers to covariates scaled to unit root mean square.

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
  `grad_tol`, `n_threads`, `inference`, `information` and `trace` unless
  overridden by explicit arguments in the call.

- link.phi:

  Character string selecting the dispersion link: `"log"` (default),
  `"sqrt"` or `"identity"`.

- type:

  Character string selecting the estimation criterion: `"ML"` (default,
  maximum likelihood) or `"REML"` (Cox–Reid restricted maximum
  likelihood for the dispersion coefficients, based on the observed
  information of the mean coefficients; see Details).

- weights:

  Optional non-negative finite prior observation weights with strictly
  positive sum. In `fastsimplexreg()`, evaluated inside `data` first and
  then in the calling frame (matching
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) and
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html)) and aligned with
  `subset` and `na.action`. In `fastsimplexreg.fit()`, a numeric vector
  of length `length(y)`. A coefficient that cannot be estimated from the
  observations with positive weight is `NA`, as in
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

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
`BIC`, `estimation_type` (`"ML"` or `"REML"`), `reml_logLik` (for
`type = "REML"`, the restricted log-likelihood \\\ell_R(\hat\gamma)\\ at
the estimate, in the units of the data; `NULL` otherwise), `nobs`
(number of observations with positive weight, also used by `df.residual`
and `BIC`), `df.residual`, `convergence`, `message`, `iterations`,
`gradient` and the stored `terms`/`design` metadata used for prediction.
Inference diagnostics are also stored: `vcov_rank`, `vcov_pseudo`,
`vcov_eigenvalues`, `vcov_condition` and `n_saturated`. Standard errors
of unidentified parameters are `NA`, never `0`. For `type = "REML"`,
`logLik`, `AIC` and `BIC` are computed from the log-likelihood evaluated
at the REML estimates, not from the maximized log-likelihood.

For `fastsimplexreg.fit()`, a plain list containing the estimation and
inference components without formula/model-frame metadata.

## Details

With prior weights \\w_i\\, the log-likelihood is \\\ell(\beta, \gamma)
= \sum_i w_i \\-\frac{1}{2}\log(2\pi\phi_i) - \frac{3}{2}\log\[y_i(1 -
y_i)\] - d(y_i; \mu_i)/(2\phi_i)\\\\, with unit deviance \\d(y; \mu) =
(y - \mu)^2 / \\y(1 - y)\mu^2(1 - \mu)^2\\\\.

**REML.** With `type = "REML"`, the dispersion coefficients maximize the
Cox–Reid (1987) adjusted profile log-likelihood \$\$\ell_R(\gamma) =
\ell(\hat\beta\_\gamma, \gamma) - \frac{1}{2} \log\det
J\_{\beta\beta}(\hat\beta\_\gamma, \gamma),\$\$ where
\\\hat\beta\_\gamma\\ is the maximum likelihood estimate of \\\beta\\
for fixed \\\gamma\\ and \$\$J\_{\beta\beta} = -\frac{\partial^2
\ell}{\partial\beta\\ \partial\beta^\top} = X^\top \mathrm{diag}\\w_i
c_i / \phi_i\\ X, \qquad c_i = \frac{1}{2} \frac{\partial^2 d(y_i;
\mu_i)}{\partial \eta_i^2} = \frac{1}{2}\\d\_{\mu\mu}(\mu_i')^2 + d\_\mu
\mu_i''\\,\$\$ is the observed information of the mean coefficients
(\\\mu_i'\\ and \\\mu_i''\\ are derivatives of the inverse mean link).
The mean and dispersion parameters are orthogonal, so the adjustment
accounts for the \\p\\ estimable mean coefficients. The reported mean
coefficients are \\\hat\beta\_{\hat\gamma}\\. \\\ell_R\\ is maximized by
BFGS on its analytic gradient, which includes the dependence of
\\\hat\beta\_\gamma\\ on \\\gamma\\. \\\ell_R\\ is defined only where
\\J\_{\beta\beta}\\ is positive definite, and it can be unbounded above
near dispersion values where \\J\_{\beta\beta}\\ becomes singular, so
the reported estimate is an interior local maximum of \\\ell_R\\. Trial
points where \\J\_{\beta\beta}\\ is not positive definite are rejected
by the line search. Unless `start` is supplied, the optimizer starts
from the maximum likelihood estimates and, if that run does not
converge, restarts from the default starting values and then from the
maximum likelihood fit with constant dispersion; when no run reaches a
stationary point, the fit is returned with `convergence = 2`. With at
most 200 observations of positive weight, the first two runs are always
made and the stationary point with the larger \\\ell_R\\ is returned.
Other local maxima can exist; supply `start` to check for them.

**Units of the covariates.** The optimizer works with the columns of
both design matrices divided by their root mean squares, and all results
are returned in the original units. Multiplying a covariate by \\s\\
divides its coefficient and standard error by \\s\\ and leaves the
fitted values and the log-likelihood unchanged. The restricted
log-likelihood \\\ell_R\\ contains \\\log\det J\_{\beta\beta}\\ in the
units of the data, so it decreases by \\\log s\\ when the covariate is
in the mean submodel.

**Convergence.** At the returned estimate, with gradient \\g\\ and
Hessian \\H\\ of the minimized objective (the negative log-likelihood
or, for the REML dispersion coefficients, \\-\ell_R\\),
`convergence = 0` means that the Newton decrement \\g^\top H^{-1} g
\le\\ `grad_tol` when \\H\\ is positive definite, and that \\\max_j
\|g_j\| \le\\ `grad_tol`, with the columns of the designs scaled to unit
root mean square, when it is not. The Newton decrement does not depend
on the units of the covariates; it is proportional to the weights, as
the information is. To first order, \\\|\hat\theta_j - \theta^\*\_j\|
\le (g^\top H^{-1} g)^{1/2}\\\mathrm{SE}(\hat\theta_j)\\, with the
standard error from \\H^{-1}\\, so with a positive definite \\H\\ the
default bounds the error by \\10^{-3}\\ standard errors. Weights with a
very small sum give large standard errors and therefore a loose bound.
`convergence = 1` means that `maxit` iterations were used without
meeting this condition, and `convergence = 2` that the optimizer stopped
at a point that does not meet it; `message` states the final \\\max_j
\|g_j\|\\ in the original units and the Newton decrement.

With the `sqrt` and `identity` dispersion links, the likelihood is
unbounded when the dispersion linear predictor of an observation fitted
almost exactly can approach zero, and then no maximum likelihood
estimate exists. A fitted dispersion that collapses toward zero produces
a warning; with these two links it is also reported as
`convergence = 2`.

With constant dispersion (intercept-only dispersion submodel without a
dispersion offset), \\J\_{\beta\beta} \propto 1/\phi\\ and \\\hat\beta\\
does not depend on \\\phi\\, so the REML estimate has the closed form
\$\$\hat\phi\_{\mathrm{REML}} = \frac{\sum_i w_i\\ d(y_i;
\hat\mu_i)}{\sum_i w_i - p},\$\$ with \\\hat\mu_i\\ the maximum
likelihood fitted means. For REML fits, standard errors come from the
information matrix of \\\ell\\ (observed or expected, as set by
`information`) evaluated at the REML estimates, and `logLik`, `AIC` and
`BIC` use \\\ell\\ evaluated at the REML estimates, which is not a
maximized log-likelihood. [`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html) and `glance()` warn for REML
fits; compare models by AIC or BIC with `type = "ML"` fits.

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
#> Deviance: 227.8 | Pseudo R-squared: 0.8816 | Observations: 500 | Iterations: 9 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 5.01e-05, Newton decrement = 5.72e-13). 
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
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 9.59e-07, Newton decrement = 7.04e-15). 
```
