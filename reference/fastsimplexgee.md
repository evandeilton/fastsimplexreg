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
  `corr = "CAR1"`. With `corr = "AR1"` it must be integer-valued (such
  as visit numbers) and defines the lags, so rows dropped by `subset`,
  `na.action`, or missing visits keep their gaps. With `"Ind"` and
  `"Exc"` it only orders the observations. When `NULL`, observations
  within each cluster are assigned sequential indices `1, 2, ..., n_i`.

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
  `data` first and then in the calling environment. See the section
  *Prior weights*.

- start:

  Optional finite numeric starting vector `c(beta, gamma)` over the
  non-aliased columns of `X` and `Z`. When `NULL`, link- and
  offset-aware starting values are computed in C++.

- maxit:

  Integer; maximum number of GEE alternating iterations (default
  `100L`).

- tol:

  Numeric; positive convergence tolerance on relative parameter changes
  and on changes of the fitted working correlations (default `1e-7`).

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
working correlation parameter), `log_alpha` (its logarithm for `"CAR1"`,
otherwise `NA`), `alpha_boundary` (`TRUE` when `alpha` is on the
boundary of its range), `corr`, `QIC`, `QICu`, `logLik_ind`, `acf`
(weighted mean products of the standardized score residuals by lag, with
attributes `"lag"`, `"n_pairs"` and `"n_eff"`, the effective number of
pairs given the weights), `vcov_pseudo` (`TRUE` when the covariance
matrices use a pseudo-inverse), `fitted.values`, `dispersion.values`,
`linear.predictors`, `residuals`, `pseudo.r.squared`, `ngrps`, `groups`,
`nobs`, `df`, `df.residual`, `convergence`, `message`, `iterations`,
`n_saturated`, `prior.weights`, `offset`, `terms`, `design`,
`n_threads`, `na.action`, and optionally `model`, `x`, and `y`.

## Details

Estimation alternates damped Fisher-scoring updates for the mean and
dispersion parameters with updates of \\\alpha\\, executed entirely in
C++ with optional OpenMP parallelism over clusters. When a scoring step
for the mean needs strong damping, a Newton step with the observed
Jacobian replaces it. `convergence = 0` requires that the undamped
scoring step at the returned estimates is at most `10 * tol` in relative
size, so that the estimating equations are solved.

Numerical fallbacks are reported by warnings: a ridge added to a
near-singular sensitivity matrix, and a pseudo-inverse covariance when
the final sensitivity matrix is singular.

Aliased columns of the mean or dispersion design are detected via
pivoted QR prior to fitting, omitted from the estimating equations, and
reported as `NA` in the returned coefficient and standard error vectors.

## Estimating equations

With \\\phi\_{ij}\\ the dispersion (\\\sigma^2\_{ij}\\ in the
references), let \\s\_{ij}\\ be the marginal simplex score in
\\\mu\_{ij}\\ and \\I\_{ij} = \mathrm{Var}(s\_{ij}) =
1/\\\phi\_{ij}\mu\_{ij}^3(1-\mu\_{ij})^3\\ +
3/\\\mu\_{ij}(1-\mu\_{ij})\\\\ its variance, so that \\r\_{ij} =
s\_{ij}/\sqrt{I\_{ij}}\\ has mean 0 and variance 1. The mean parameters
solve \$\$\sum\_{i=1}^{M} \tilde{D}\_i^\top R_i(\alpha)^{-1} r_i = 0,
\qquad \tilde{D}\_i = A_i^{1/2} D_i,\$\$ with \\A_i =
\mathrm{diag}(I\_{ij})\\ and \\D_i = \partial\mu_i/\partial\beta^\top\\;
this is equation (4) of Song, Qiu and Tan (2004). Constant dispersion is
estimated by \\\hat\phi = \sum\_{ij} d(y\_{ij};\hat\mu\_{ij})/(N - p)\\
(the bias-corrected moment estimator, equation 10 of Zhang, Qiu and Shi,
2016), where \\d\\ is the unit deviance, \\N\\ the number of
observations, and \\p\\ the number of mean parameters (with weights, the
weighted mean of \\d\\ times \\N/(N - p)\\). A dispersion submodel (more
than one dispersion column, or a varying dispersion offset) solves
equation (6) of Song, Qiu and Tan (2004) with variance function
\\2\phi^2\\, that is, \\\sum\_{ij} (\partial\phi\_{ij}/\partial\gamma)
\\d(y\_{ij};\mu\_{ij}) - \phi\_{ij}\\/(2\phi\_{ij}^2) = 0\\, without a
degrees-of-freedom correction.

## Working correlation

Within each cluster \\i = 1, \dots, M\\, observations are ordered by
`(id, time)`. Four working correlation structures are supported:

- `"Ind"`:

  Independence (\\R_i = I\_{n_i}\\, \\\alpha = 0\\).

- `"Exc"`:

  Exchangeable / equicorrelated (\\R\_{i,jk} = \alpha\\ for \\j \ne
  k\\).

- `"AR1"`:

  First-order autoregressive (\\R\_{i,jk} = \alpha^{\|t\_{ij} -
  t\_{ik}\|}\\) with integer times \\t\_{ij}\\, so a missing visit
  leaves a lag greater than 1. Without `time`, the times are the
  positions \\1, \dots, n_i\\.

- `"CAR1"`:

  Continuous-time first-order autoregressive (\\R\_{i,jk} =
  \alpha^{\|t\_{ij} - t\_{ik}\|}\\, \\0 \le \alpha \< 1\\), which
  accommodates irregularly spaced observation times.

For `"Exc"`, `"AR1"` and `"CAR1"`, \\\alpha\\ solves equation (5) of
Song, Qiu and Tan (2004), which is equation (17) of Zhang, Qiu and Shi
(2016), with an identity working covariance \\H_i\\. It is the
least-squares fit of the correlation function to the products of the
standardized residuals, \$\$\hat\alpha = \arg\min\_\alpha
\sum\_{i=1}^{M} \sum\_{j\<k} w\_{i,jk} \\r\_{ij} r\_{ik} -
R\_{i,jk}(\alpha)\\^2, \qquad w\_{i,jk} = \sqrt{w\_{ij} w\_{ik}},\$\$
over all within-cluster pairs. Because \\r\_{ij}\\ has variance 1, the
products need no residual scale, and the equation has no correction for
\\p\\. For `"Exc"` the solution is the mean product, \\\hat\alpha = \sum
w\_{i,jk} r\_{ij} r\_{ik} / \sum w\_{i,jk}\\. The pair weights extend
the equation, which is unweighted in the references; all are 1 without
`weights`.

For `"AR1"` and `"CAR1"` the criterion can have several minima, and the
global one is returned. On integer times with \\\hat\alpha \> 0\\ both
structures give the same fit. \\\alpha\\ is the correlation at a lag of
one unit of `time`, so changing the unit from 1 to \\c\\ changes it to
\\\alpha^c\\ and leaves the estimates, standard errors and fitted
correlations unchanged. In the notation of the references, the decay
parameter is \\\log\alpha\\, returned as `log_alpha` for `"CAR1"`.
`"AR1"` and `"CAR1"` stop with an error when a cluster has tied or
numerically coincident times.

All pairs have the same weight whatever their lag. When the correlation
does not decay with the lag (as under a subject-specific level) and the
clusters are long, \\\hat\alpha\\ of `"AR1"` and `"CAR1"` is close to 1
and \\\hat\beta\\ can be much less efficient than under `"Exc"`; panel 5
of
[`plot.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_gee.md)
shows this lack of fit. The iterations may then stop with
`convergence = 1`, because the equations for \\\beta\\ and \\\alpha\\
may have no joint solution inside the range of \\\alpha\\; raising
`maxit` does not help. Use `corr = "Exc"` for such data.

The range of \\\alpha\\ is \\(-1/(\max n_i - 1), 1)\\ for `"Exc"`, which
keeps \\R_i\\ positive definite, \\(-1, 1)\\ for `"AR1"`, and \\\[0,
1)\\ for `"CAR1"`. When all `"AR1"` lags are even, the sign of
\\\alpha\\ is not identified and \\\[0, 1)\\ is used. Open limits are
approached up to a correlation of \\1 - 10^{-4}\\ (at the longest lag
for `"AR1"` and `"CAR1"`) and up to \\1 - 10^{-4}\\ times the lower
limit of `"Exc"`. An estimate on the boundary gives a warning and sets
`alpha_boundary`.

## Covariance and assumptions

The fit returns the model-based covariance \\B^{-1}\\ (`vcov_naive`),
with \\B\\ the expected sensitivity matrix, and the Liang–Zeger sandwich
\\B^{-1} M B^{-1}\\ (`vcov`), with \\M\\ the sum over clusters of outer
products of the estimating functions. Because \\s\_{ij}\\ is nonlinear
in \\y\_{ij}\\, \\E(s\_{ij}) = 0\\ requires \\Y\_{ij}\\ to have a
marginal simplex distribution with mean \\\mu\_{ij}\\; a correctly
specified mean alone is not enough. Under that marginal law,
\\\hat\beta\\ is consistent for any working correlation and any
dispersion submodel. The sandwich covariance is consistent for any
working correlation; because \\B\\ is evaluated at the fitted
dispersion, it also requires a correct dispersion submodel. The sandwich
uses no small-sample correction and is biased downward when the number
of clusters is small (Mancl and DeRouen, 2001).

`QIC` and `QICu` extend Pan (2001) to the pair of submodels: the
quasi-likelihood is the full simplex log-likelihood under working
independence, and the penalties \\2\\\mathrm{tr}(B\_{\mathrm{ind}}
\hat{V}\_{\mathrm{robust}})\\ and \\2k\\ count the mean and dispersion
parameters jointly.

## Prior weights

Weights multiply the contributions of the observations: both
\\\tilde{D}\_i\\ and \\r_i\\ are scaled by \\\sqrt{w\_{ij}}\\ and the
dispersion equation by \\w\_{ij}\\. Multiplying all weights by a
constant leaves the estimates, \\\alpha\\, and the sandwich covariance
unchanged and divides the model-based covariance by that constant.
Observations with zero weight are excluded from the fit and from `nobs`,
`df.residual`, and `ngrps`, but still receive fitted values.

## References

Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, **73**(1), 13–22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

Mancl, L. A. and DeRouen, T. A. (2001). A covariance estimator for GEE
with improved small-sample properties. *Biometrics*, **57**(1), 126–134.
[doi:10.1111/j.0006-341X.2001.00126.x](https://doi.org/10.1111/j.0006-341X.2001.00126.x)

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
#> -2.96082 -0.71025 -0.04234  0.68968  2.30101 
#> 
#> Coefficients (mean model with logit link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.26455    0.07022   3.767 0.000165 ***
#> x1           0.63433    0.04771  13.296  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   1.0363     0.1079   9.602   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Working correlation: AR1 | alpha: 0.5198 
#> QIC: -194.7 | QICu: -197.4 | Pseudo R-squared: 0.4042 
#> Groups: 40 | Observations: 200 | Iterations: 5 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied. 
coef(fit)
#>       (Intercept)                x1 (phi)_(Intercept) 
#>         0.2645469         0.6343299         1.0363210 
```
