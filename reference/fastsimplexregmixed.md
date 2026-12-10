# Fast Simplex Mixed-Effects Regression with Variable Dispersion

Fits a two-level (nested) simplex mixed model for continuous proportions
in the open interval \\(0, 1)\\ by maximum marginal likelihood, using
adaptive Gauss-Hermite quadrature (AGHQ). Conditional on a cluster
random effect \\b_j \sim N_q(0, \Sigma)\\, \$\$y\_{ij} \mid b_j \sim
\mathrm{Simplex}(\mu\_{ij}, \phi\_{ij}), \quad g(\mu\_{ij}) =
x\_{ij}^\top\beta + z\_{ij}^\top b_j, \quad \log\phi\_{ij} =
w\_{ij}^\top\gamma.\$\$ The fixed-effects mean and dispersion submodels
use the same multi-part Formula interface as
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md);
the random effects and the grouping factor are given through `random`.

## Usage

``` r
fastsimplexregmixed(
  formula,
  data,
  random,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  nAGQ = 11L,
  start = NULL,
  maxit = 300L,
  rel_tol = 1e-09,
  grad_tol = 1e-06,
  n_threads = 1L,
  inference = TRUE,
  hessian_rel_step = 1e-05,
  inner_maxit = 50L,
  inner_tol = 1e-08,
  trace = FALSE,
  subset = NULL,
  na.action = stats::na.omit,
  model = TRUE,
  x = FALSE,
  y = TRUE,
  control = NULL,
  weights = NULL
)
```

## Arguments

- formula:

  A multi-part formula `y ~ mean_terms | dispersion_terms`. When the
  dispersion part is omitted the dispersion is constant. Each part may
  carry its own [`offset()`](https://rdrr.io/r/stats/offset.html) term,
  added to the linear predictor of that submodel on its own link scale,
  kept separate per submodel and rebuilt from `newdata` in
  [`predict.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_fast_mixed.md).

- data:

  A `data.frame` (or object coercible to one) containing the response,
  covariates and grouping factor.

- random:

  A one-sided formula giving the random-effects design and the grouping
  factor, `~ z1 + z2 | group` (lme4-style bar). `~ 1 | group` is a
  random intercept; `~ 1 + x1 | group` a random intercept and slope.
  Offset terms are not permitted in `random`.

- link:

  Mean link: one of `"logit"`, `"probit"`, `"cloglog"`, `"neglog"`,
  `"loglog"` (alias for `"neglog"`) or `"cauchit"`. The dispersion uses
  a log link.

- nAGQ:

  Number of adaptive Gauss-Hermite quadrature points per random- effect
  dimension. Values below 5 are accepted with a warning (`nAGQ = 1` is
  the Laplace approximation). The default is `11L`; the tensor grid has
  `nAGQ^q` nodes per cluster, and the call stops when that exceeds
  `1e5`.

- start:

  Optional starting vector `c(beta, gamma, omega)`. When `NULL`,
  offset-aware link-specific starting values are used. `beta` and
  `gamma` correspond to the non-aliased columns of `X` and `W`, so the
  length is `ncol(X) + ncol(W) + q * (q + 1) / 2` of the reduced
  designs.

- maxit:

  Maximum number of BFGS iterations.

- rel_tol:

  Tolerance on the relative change of the objective between two BFGS
  iterations, \\\|f\_{k-1} - f_k\| / (1 + \|f\_{k-1}\|)\\.

- grad_tol:

  Absolute tolerance on the infinity norm of the gradient of the
  negative marginal log-likelihood.

- n_threads:

  Number of OpenMP threads; the loop over clusters is parallelized. Use
  `0L` to request all threads available to the backend. Defaults to
  `1L`. For higher-dimensional random effects (`q > 3`) with
  `n_threads != 1L`, RhpcBLASctl (if installed) temporarily pins BLAS to
  one thread during optimization to prevent oversubscription.

- inference:

  Logical; compute the Hessian, covariance matrix and standard errors.

- hessian_rel_step:

  Relative step for the finite-difference Hessian of the marginal score.

- inner_maxit:

  Maximum iterations of the per-cluster inner solver. Must be at least
  `10L` so the inner solver reaches the posterior mode.

- inner_tol:

  Convergence tolerance of the inner solver.

- trace:

  Logical; print optimizer progress.

- subset:

  Optional expression selecting a subset of observations, evaluated
  inside `data` as in [`stats::lm()`](https://rdrr.io/r/stats/lm.html) –
  for example `subset = x1 > 0`. A plain index, logical or row-name
  vector also works.

- na.action:

  Missing-data handler (such as
  [`stats::na.omit()`](https://rdrr.io/r/stats/na.fail.html) or
  [`stats::na.exclude()`](https://rdrr.io/r/stats/na.fail.html)).

- model, x, y:

  Logical; store the model frame, the design matrices, and the response
  in the fitted object. The stored mean and dispersion designs are the
  full ones, aliased columns included.

- control:

  Optional control list created by
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md).
  When supplied, its entries supply defaults for `maxit`, `rel_tol`,
  `grad_tol`, `n_threads`, `inference`, `hessian_rel_step`,
  `inner_maxit`, `inner_tol` and `trace` unless overridden by explicit
  arguments in the call.

- weights:

  Optional non-negative finite prior observation weights with strictly
  positive sum, evaluated inside `data` first and then in the calling
  frame (matching [`stats::lm()`](https://rdrr.io/r/stats/lm.html) and
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html)) and aligned with
  `subset` and `na.action`.

## Value

An object of S3 class `"simplex_fast_mixed"`: a list whose main
components are `coefficients` (a list with the `mean` and `dispersion`
fixed-effect estimates), `par` (the full vector `c(beta, gamma, omega)`,
with `NA` for aliased coefficients), `aliased` (a named logical over the
fixed-effect parameters, `TRUE` where aliased), `omega` (the packed
log-Cholesky parameters), `D` (the Cholesky factor) and `Sigma` (the
estimated random-effect covariance), `ranef` (the empirical-Bayes modes,
a groups-by-`q` matrix) with `ranef.postvar`, `standard_errors` (full
length, `NA` for aliased coefficients), `vcov` and `hessian` (over the
estimable parameters only), `inference`, `fitted.values` (means
conditional on the random-effect modes), `dispersion.values`,
`linear.predictors`, `residuals` (response residuals),
`pseudo.r.squared` (squared correlation between \\g(y)\\ and the
conditional mean linear predictor \\\hat\eta\_\mu\\, following Ferrari
and Cribari-Neto, 2004; `0` when \\\hat\eta\_\mu\\ is constant),
`logLik` (the marginal log-likelihood), `AIC`, `BIC`, `nobs`, `ngrps`,
`groups`, `nAGQ`, `q`, `df` (the number of estimable parameters),
`df.residual`, `convergence`, `message`, `iterations`, `gradient`, the
`offset` applied to each submodel and the stored `terms`/`design`
metadata used for prediction. The same inference diagnostics as
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
are stored: `vcov_rank`, `vcov_pseudo`, `vcov_eigenvalues`,
`vcov_condition` and `n_saturated`.

## Details

The marginal likelihood integrates the cluster random effects out with
AGHQ (`nAGQ` points per dimension). `nAGQ = 1` is the Laplace
approximation and is accepted with a warning: because the analytic score
is the score of the exact marginal likelihood rather than of the
`nAGQ`-point quadrature, `nAGQ >= 5` is recommended and `nAGQ >= 11`
should be used for inference. The per-cluster inner mode-finding,
quadrature and analytic score are implemented in C++ (`RcppArmadillo`,
`BLAS`) and parallelized over clusters with OpenMP, so the fit scales to
large nested data sets. The random-effect covariance \\\Sigma = D
D^\top\\ is estimated on an unconstrained log-Cholesky scale,
guaranteeing a positive-definite estimate.

This function supports a single grouping factor (two-level nesting),
Gaussian random effects in the mean submodel, and fixed-effect
(variable) dispersion.

Columns of the mean or dispersion design that are linear combinations of
earlier columns (aliased) are detected using pivoted QR as in
[`stats::lm()`](https://rdrr.io/r/stats/lm.html), reported in a warning
and omitted from the numerical optimization. Their coefficients and
standard errors are reported as `NA`, while `vcov` and `hessian` cover
the estimable parameters only.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

Ferrari, S. L. P. and Cribari-Neto, F. (2004). Beta regression for
modelling rates and proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.
[doi:10.1080/0266476042000214501](https://doi.org/10.1080/0266476042000214501)

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, **4**(1), 12–35.
[doi:10.1080/10618600.1995.10474663](https://doi.org/10.1080/10618600.1995.10474663)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md),
[`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html),
[`ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html),
[`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html)

## Examples

``` r
set.seed(1)
J <- 60; nj <- 8; n <- J * nj
dat <- data.frame(
  g  = factor(rep(seq_len(J), each = nj)),
  x1 = rnorm(n),
  z1 = rnorm(n)
)
b <- rnorm(J, 0, 0.7)[dat$g]
mu <- simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit")
dat$y <- rsimplex(n, mu, exp(-0.4 + 0.3 * dat$z1))
fit <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
                           nAGQ = 7, n_threads = 1)
summary(fit)
#> 
#> Call:
#> fastsimplexregmixed(formula = y ~ x1 | z1, data = dat, random = ~1 | 
#>     g, nAGQ = 7, n_threads = 1)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -3.21755 -0.67903 -0.03123  0.61146  2.47898 
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.13676    0.10024   1.364    0.172    
#> x1          -0.61152    0.01545 -39.573   <2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.40413    0.06902  -5.855 4.76e-09 ***
#> z1           0.37948    0.06423   5.908 3.47e-09 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Random effects:
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5885   0.7672
#> 
#> Log-likelihood: 495.9 | AIC: -981.9 | BIC:  -961 
#> Pseudo R-squared: 0.8893 | Observations: 480 | Groups: 60 | nAGQ: 7 | Iterations: 20 
#> Convergence: 0 - Converged: relative objective tolerance satisfied. 
VarCorr(fit)
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5885   0.7672

# Real data: gasoline yield with a random intercept per crude-oil batch.
if (requireNamespace("betareg", quietly = TRUE)) {
  data("GasolineYield", package = "betareg")
  gy <- fastsimplexregmixed(yield ~ temp, random = ~ 1 | batch,
                            data = GasolineYield, link = "logit", nAGQ = 15)
  summary(gy)
}
#> 
#> Call:
#> fastsimplexregmixed(formula = yield ~ temp, data = GasolineYield, 
#>     random = ~1 | batch, link = "logit", nAGQ = 15)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.19861 -0.47152  0.15437  0.53801  1.29449 
#> 
#> Coefficients (mean model with logit link):
#>               Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -5.5767677  0.2709674  -20.58   <2e-16 ***
#> temp         0.0119791  0.0006187   19.36   <2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.1049     0.3047  -3.626 0.000288 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Random effects:
#> Random effects covariance (group: batch)
#>             Variance Std.Dev.
#> (Intercept)   0.3406   0.5836
#> 
#> Log-likelihood: 53.17 | AIC: -98.34 | BIC: -92.48 
#> Pseudo R-squared: 0.9613 | Observations: 32 | Groups: 10 | nAGQ: 15 | Iterations: 62 
#> Convergence: 0 - Converged: relative objective tolerance satisfied. 
```
