# Fast Longitudinal Score-Based Simplex GEE Regression

Fits a marginal longitudinal simplex regression model for continuous
proportions in \\(0, 1)\\ using score-based generalized estimating
equations (Song and Tan, 2000; Song, Qiu and Tan, 2004; Zhang, Qiu and
Shi, 2016) with Liang–Zeger cluster-robust sandwich covariance
estimation and Pan (2001) quasi-likelihood information criteria (`QIC`
and `QICu`).

Separate submodels for the marginal mean \\\mu\\ and dispersion \\\phi\\
are specified using the multi-part Formula interface
`y ~ mean_terms | dispersion_terms`. When the dispersion part is
omitted, a constant dispersion (`| 1`) is fitted.

## Usage

``` r
fastsimplexgee(
  formula,
  id,
  time = NULL,
  data,
  corr = c("Ind", "Exc", "AR1", "CAR1"),
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  link.phi = c("log", "sqrt", "identity"),
  weights = NULL,
  start = NULL,
  maxit = 100L,
  tol = 1e-07,
  n_threads = 1L,
  trace = FALSE,
  subset = NULL,
  na.action = stats::na.omit,
  model = TRUE,
  x = FALSE,
  y = TRUE,
  control = NULL
)
```

## Arguments

- formula:

  A multi-part formula `y ~ mean_terms | dispersion_terms`. Each part
  may include its own [`offset()`](https://rdrr.io/r/stats/offset.html)
  term. When the dispersion part is omitted, the dispersion is constant
  (`| 1`).

- id:

  Cluster or subject identifier, evaluated inside `data` first and then
  in the calling environment (accepts a bare column name such as
  `id = subject`, a column name string, or a vector of length
  `nrow(data)`). Must contain at least 2 clusters.

- time:

  Optional observation time variable, evaluated inside `data` first and
  then in the calling environment. Required (numeric and finite) when
  `corr = "CAR1"`. When `NULL` for `"Ind"`, `"Exc"`, or `"AR1"`,
  observations within each cluster are assigned sequential indices
  `1, 2, ..., n_i`.

- data:

  A `data.frame` (or object coercible to one) containing the response,
  covariates, and cluster identifier.

- corr:

  Character string selecting the working correlation structure: `"Ind"`
  (default), `"Exc"`, `"AR1"`, or `"CAR1"`.

- link:

  Character string selecting the mean link function: `"logit"`
  (default), `"probit"`, `"cloglog"`, `"neglog"`, `"loglog"`, or
  `"cauchit"`.

- link.phi:

  Character string selecting the dispersion link function: `"log"`
  (default), `"sqrt"`, or `"identity"`.

- weights:

  Optional non-negative prior observation weights, evaluated inside
  `data` first and then in the calling environment.

- start:

  Optional finite numeric starting vector `c(beta, gamma)` over the
  non-aliased columns of `X` and `Z`. When `NULL`, link- and
  offset-aware starting values are computed in C++.

- maxit:

  Integer; maximum number of GEE alternating iterations (default
  `100L`).

- tol:

  Numeric; positive convergence tolerance on relative parameter changes
  and the correlation parameter update (default `1e-7`).

- n_threads:

  Integer number of OpenMP threads (`0L` requests all available threads;
  default `1L`).

- trace:

  Logical; if `TRUE`, prints iteration progress.

- subset:

  Optional expression selecting a subset of observations, evaluated
  inside `data` first and then in the calling environment.

- na.action:

  Missing-data handler such as
  [`stats::na.omit()`](https://rdrr.io/r/stats/na.fail.html) or
  [`stats::na.exclude()`](https://rdrr.io/r/stats/na.fail.html). Applied
  jointly across the formula, `id`, `time`, and `weights`.

- model, x, y:

  Logical; store the model frame, design matrices, and response vector
  in the fitted object.

- control:

  Optional control list created by
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md).
  Supplies defaults for `maxit`, `n_threads`, and `trace` unless
  overridden by explicit arguments.

## Value

An object of S3 class `"simplex_gee"`: a list containing `coefficients`
(a list with `mean` and `dispersion`), `par`, `aliased`, `vcov` (robust
Liang–Zeger sandwich covariance matrix), `vcov_naive` (model-based
covariance matrix), `bread`, `meat`, `standard_errors` (robust SEs, `NA`
for aliased columns), `standard_errors_naive`, `alpha` (estimated
working correlation), `corr`, `QIC`, `QICu`, `logLik_ind`, `acf`
(empirical standardized-score lag autocorrelations), `fitted.values`,
`dispersion.values`, `linear.predictors`, `residuals`,
`pseudo.r.squared`, `ngrps`, `groups`, `nobs`, `df`, `df.residual`,
`convergence`, `message`, `iterations`, `n_saturated`, `prior.weights`,
`offset`, `terms`, `design`, `n_threads`, `na.action`, and optionally
`model`, `x`, and `y`.

## Details

Within each cluster \\i = 1, \dots, M\\, observations are ordered by
`(id, time)` and correlated through the working correlation matrix
\\R_i(\alpha)\\ acting on the marginal standardized score vector of the
simplex distribution. Four working correlation structures are supported:

- `"Ind"`:

  Independence (\\R_i = I\_{n_i}\\, \\\alpha = 0\\).

- `"Exc"`:

  Exchangeable / equicorrelated (\\R\_{i,jk} = \alpha\\ for \\j \ne
  k\\).

- `"AR1"`:

  First-order autoregressive (\\R\_{i,jk} = \alpha^{\|j - k\|}\\).

- `"CAR1"`:

  Continuous-time first-order autoregressive (\\R\_{i,jk} =
  \alpha^{\|t\_{ij} - t\_{ik}\|}\\), which accommodates irregularly
  spaced observation times.

Estimation alternates damped Fisher-scoring updates for the mean and
dispersion parameters with method-of-moments (or golden-section least
squares for `"CAR1"`) updates for the working correlation parameter
\\\alpha\\, executed entirely in C++ with optional OpenMP parallelism
over clusters. Both the robust Liang–Zeger sandwich covariance matrix
(`vcov`) and the model-based covariance matrix (`vcov_naive`) are
computed.

Aliased columns of the mean or dispersion design are detected via
pivoted QR prior to fitting, omitted from the estimating equations, and
reported as `NA` in the returned coefficient and standard error vectors.

## References

Pan, W. (2001). Akaike's information criterion in generalized estimating
equations. *Biometrics*, **57**(1), 120–125.
[doi:10.1111/j.0006-341X.2001.00120.x](https://doi.org/10.1111/j.0006-341X.2001.00120.x)

Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
continuous proportional data. *Biometrics*, **56**(2), 496–502.
[doi:10.1111/j.0006-341X.2000.00496.x](https://doi.org/10.1111/j.0006-341X.2000.00496.x)

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
[doi:10.1002/bimj.200110052](https://doi.org/10.1002/bimj.200110052)

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md),
[`summary.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md),
[`predict.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_gee.md),
[`plot.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_gee.md)

## Examples

``` r
set.seed(1)
M <- 40; ni <- 5; N <- M * ni
dat <- data.frame(
  subject = factor(rep(seq_len(M), each = ni)),
  visit = rep(seq_len(ni), times = M),
  x1 = rnorm(N)
)
b <- rnorm(M, 0, 0.4)[dat$subject]
mu <- simplex_linkinv(0.2 + 0.6 * dat$x1 + b, "logit")
dat$y <- rsimplex(N, mu, 1.5)

fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                      corr = "AR1", n_threads = 1L)
summary(fit)
#> 
#> Call:
#> fastsimplexgee(formula = y ~ x1, id = subject, time = visit, 
#>     data = dat, corr = "AR1", n_threads = 1L)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.97337 -0.70448 -0.03399  0.69568  2.31532 
#> 
#> Coefficients (mean model with logit link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.26015    0.07077   3.676 0.000237 ***
#> x1           0.62981    0.04352  14.472  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   1.0259     0.1079   9.507   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Working correlation: AR1 | alpha: 0.3403 
#> QIC:  -195 | QICu: -197.4 | Pseudo R-squared: 0.4042 
#> Groups: 40 | Observations: 200 | Iterations: 7 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied. 
coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept) 
#>         0.2601467         0.6298132         1.0258841 
```
