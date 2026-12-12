# Fast Simplex Mixed-Effects Regression with Variable Dispersion

Fits a two-level (nested) simplex mixed model for continuous proportions
in the open interval \\(0, 1)\\ by maximum marginal likelihood (ML) or
restricted maximum likelihood (REML), using adaptive Gauss-Hermite
quadrature (AGHQ). Conditional on a cluster random effect \\b_j \sim
N_q(0, \Sigma)\\, \$\$y\_{ij} \mid b_j \sim \mathrm{Simplex}(\mu\_{ij},
\phi\_{ij}), \quad g(\mu\_{ij}) = x\_{ij}^\top\beta + z\_{ij}^\top b_j,
\quad \log\phi\_{ij} = w\_{ij}^\top\gamma.\$\$ The fixed-effects mean
and dispersion submodels use the same multi-part Formula interface as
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
  weights = NULL,
  type = c("ML", "REML")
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
  Offset terms are not permitted in `random`. The call stops when a
  column of the random-effects design is a linear combination of the
  others, because \\\Sigma\\ is then not identified.

- link:

  Mean link: one of `"logit"`, `"probit"`, `"cloglog"`, `"neglog"`,
  `"loglog"` (alias for `"neglog"`) or `"cauchit"`. The dispersion uses
  a log link.

- nAGQ:

  Number of adaptive Gauss-Hermite quadrature points per random- effect
  dimension; `nAGQ = 1` is the Laplace approximation. The default is
  `11L` and the maximum `200L`; the tensor grid has `nAGQ^q` nodes per
  cluster, and the call stops when that exceeds `1e5`.

- start:

  Optional starting vector `c(beta, gamma, omega)`. When `NULL`,
  offset-aware link-specific starting values are used, and further ones
  when needed (see Details). `beta` and `gamma` correspond to the
  non-aliased columns of `X` and `W`, so the length is
  `ncol(X) + ncol(W) + q * (q + 1) / 2` of the reduced designs.

- maxit:

  Maximum number of BFGS iterations.

- rel_tol:

  Tolerance on the relative change of the objective between two BFGS
  iterations, \\\|f\_{k-1} - f_k\| / (1 + \|f\_{k-1}\|)\\.

- grad_tol:

  Tolerance on the Newton decrement \\g^\top H^{-1} g\\ when the Hessian
  \\H\\ is positive definite, and on \\\max_j \|g_j\|\\ otherwise (see
  Details).

- n_threads:

  Number of OpenMP threads; the loop over clusters is parallelized. Use
  `0L` to request all threads available to the backend. Defaults to
  `1L`. For higher-dimensional random effects (`q > 3`) with
  `n_threads != 1L`, RhpcBLASctl (if installed) temporarily pins BLAS to
  one thread during optimization to prevent oversubscription.

- inference:

  Logical; compute the Hessian, covariance matrix and standard errors.

- hessian_rel_step:

  Relative step for the central-difference Hessian computed from the
  exact gradient of the marginal log-likelihood (for `type = "REML"`, of
  its \\\beta\\ block \\H\_{\beta\beta}\\).

- inner_maxit:

  Maximum iterations of the per-cluster inner solver. Must be at least
  `10L` so the inner solver reaches the posterior mode.

- inner_tol:

  Convergence tolerance of the inner Fisher-scoring solver; the mode is
  then refined by Newton steps on the observed curvature.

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
  `subset` and `na.action`. Rows with zero weight are left out of the
  estimation, of the detection of aliased columns, and of `nobs`,
  `ngrps`, `df.residual` and `BIC`, but they have fitted values.

- type:

  Character string selecting the estimation criterion: `"ML"` (default,
  maximum marginal likelihood) or `"REML"` (restricted maximum
  likelihood; see Details).

## Value

An object of S3 class `"simplex_fast_mixed"`: a list whose main
components are `coefficients` (a list with the `mean` and `dispersion`
fixed-effect estimates), `par` (the full vector `c(beta, gamma, omega)`,
with `NA` for aliased coefficients), `aliased` (a named logical over the
fixed-effect parameters, `TRUE` where aliased), `omega` (the packed
log-Cholesky parameters), `D` (the Cholesky factor) and `Sigma` (the
estimated random-effect covariance), `ranef` (the empirical-Bayes modes,
a groups-by-`q` matrix) with `ranef.postvar`, both evaluated at `par`,
`standard_errors` (full length, `NA` for aliased coefficients), `vcov`
and `hessian` (over the estimable parameters only), `inference`,
`fitted.values` (means conditional on the random-effect modes),
`dispersion.values`, `linear.predictors`, `residuals` (response
residuals), `pseudo.r.squared` (squared correlation between \\g(y)\\ and
the conditional mean linear predictor \\\hat\eta\_\mu\\, following
Ferrari and Cribari-Neto, 2004; `0` when \\\hat\eta\_\mu\\ is constant),
`logLik` (the marginal log-likelihood), `estimation_type` (`"ML"` or
`"REML"`), `reml_logLik` (the maximized \\\ell_R\\ for REML fits, `NULL`
otherwise), `reml_laplace_rise` (the diagnostic of the Laplace
approximation over \\\beta\\ described in Details, `NULL` for ML fits),
`AIC`, `BIC`, `nobs` and `ngrps` (the numbers of observations with
positive weight and of clusters that have any), `groups`, `nAGQ`, `q`,
`n_multimodal` (the number of clusters whose conditional log-density has
more than one local maximum at the estimates), `df` (the number of
estimable parameters), `df.residual`, `convergence`, `message`,
`iterations`, `gradient` (of the negative marginal log-likelihood; for
REML fits, its \\\beta\\ block followed by the gradient of \\-\ell_R\\
in \\\psi\\), the `offset` applied to each submodel and the stored
`terms`/`design` metadata used for prediction. The same inference
diagnostics as
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
are stored: `vcov_rank`, `vcov_pseudo`, `vcov_eigenvalues`,
`vcov_condition` and `n_saturated`.

## Details

The marginal likelihood integrates the cluster random effects out with
AGHQ (Pinheiro and Bates, 1995) with `nAGQ` points per dimension. With
\\\Sigma = D D^\top\\, \\b_j = D v_j\\ and \\v_j \sim N_q(0, I)\\, the
integral is computed over the standardized effects \\v_j\\. The nodes
are \\\hat v_j + \sqrt{2}\\ C_j t_k\\, where \\\hat v_j(\theta)\\ is the
mode of the log-integrand in \\v\\, \\R_j\\ is the upper-triangular
Cholesky factor of its observed curvature \\Q_j(\theta) = R_j^\top R_j\\
at the mode, and \\C_j = R_j^{-1}\\ (so \\C_j C_j^\top = Q_j^{-1}\\). No
inverse of \\\Sigma\\ is needed, and a singular \\\Sigma\\ is a regular
point. `nAGQ = 1` is the Laplace approximation. The fit maximizes the
`nAGQ`-point approximation that is reported as `logLik`, using its exact
gradient: the derivative of the quadrature sum at fixed nodes plus the
movement of the nodes through \\\hat v_j(\theta)\\ (implicit function
theorem) and through \\C_j\\, which involves third derivatives of the
simplex log-density in the linear predictor (Stringer, 2023). The
Hessian used for standard errors is the central-difference Jacobian of
this gradient.

The integration error of the approximation depends on the cluster sizes
and on the dispersion: it is small for large clusters with moderate
dispersion, and small clusters with large dispersion may need many
quadrature points. Check that the estimates are stable by refitting with
a larger `nAGQ`, for example `update(fit, nAGQ = 25)`. The nodes and
weights are accurate to rounding for every allowed `nAGQ` (1 to 200);
very small weights are kept on the logarithmic scale.

The conditional mode maximizes the log-integrand \\h_j(b)\\. When every
response of a cluster lies in a link-specific central range (for the
logit link, about 0.03 to 0.97), the simplex log-density is concave in
the linear predictor and \\h_j\\ has a single maximum. Otherwise \\h_j\\
can have several local maxima; the mode is then the highest local
maximum found by Newton ascents started from a grid over the region that
can contain it (\\q \le 2\\) or from several points (\\q \ge 3\\). Where
two maxima have similar heights, the approximate log-likelihood is
discontinuous in \\\theta\\ at the points where the highest maximum
changes from one to the other. The jump is largest for small `nAGQ` and
shrinks as `nAGQ` grows, because the exact marginal likelihood is
continuous. A fit with several maxima in some cluster at the estimates
gives a warning and stores the number of such clusters in
`n_multimodal`; use `nAGQ` of 25 or more in that case.

**Units of the covariates.** Each column of the three designs is divided
by its root mean square before the optimization, and the estimates,
covariance matrix, Hessian, gradient, log-likelihoods and random effects
are returned in the units of the data. Rescaling a covariate therefore
changes only the units of the results (and \\\ell_R\\, below, by a
constant). `start` is also given in the units of the data.

**Convergence.** At the returned estimate, with gradient \\g\\ and
Hessian \\H\\ of the minimized objective for the scaled columns,
`convergence = 0` means that the Newton decrement \\g^\top H^{-1} g
\le\\ `grad_tol` when \\H\\ is positive definite, and that \\\max_j
\|g_j\| \le\\ `grad_tol` when it is not. The Newton decrement does not
depend on the units of the covariates; it is proportional to the
weights, as the information is. Its square root bounds the distance to
the optimum of the local quadratic approximation in standard errors. For
REML, \\g\\ holds the score of \\\beta\\ and the gradient of
\\-\ell_R(\psi)\\, with the corresponding diagonal blocks of \\H\\.
`convergence = 1` means that `maxit` iterations were used without
meeting this condition, and `convergence = 2` that the optimizer stopped
at a point that does not meet it; `message` states the final \\\max_j
\|g_j\|\\ in the original units and the Newton decrement.

**Singular covariance.** The maximum can lie on the boundary, where
\\\Sigma\\ is singular: a variance component at zero or a correlation of
one. The gradient in the log-Cholesky parameters \\\omega\\ then
vanishes whatever the likelihood does. When \\\Sigma\\ has a direction
with standard deviation below \\e^{-4}\\ on the scale of the linear
predictor, the log-likelihood is therefore evaluated at larger variances
in that direction, together with its one-sided derivative in the
variance, and the iterations are restarted from any better point. The
fit has code 0 at the boundary only when the log-likelihood does not
rise from it, and the better of the solutions is returned. Directions in
which \\H\\ is flat for this reason are left out of the Newton
decrement, which is then the one for the other directions. The
parameters in \\\omega\\ that define them have no standard error, and
the other standard errors are conditional on the singular \\\Sigma\\,
with a warning.

**Several maxima.** The log-likelihood can have several local maxima,
mainly when some responses lie outside the central range described
above, and the estimates are a local maximum. Unless `start` is given,
two more runs from the fit without random effects, with standard
deviations \\e^{-3}\\ and \\e\\, are made when the first one does not
converge or, with at most 1000 observations, when some response lies
outside that range. The converged solution with the highest
log-likelihood is returned. With few quadrature points the approximate
log-likelihood can rise without bound next to parameter values where a
conditional mode is degenerate, so higher values reached by runs that
did not converge are not used. When the model without random effects has
a higher log-likelihood, the iterations are also started from it. A
global maximum is not guaranteed.

The per-cluster inner mode-finding, quadrature and gradient are
implemented in C++ (`RcppArmadillo`, `BLAS`) and parallelized over
clusters with OpenMP, so the fit scales to large nested data sets. The
random-effect covariance \\\Sigma = D D^\top\\ is estimated on an
unconstrained log-Cholesky scale, guaranteeing a positive-definite
estimate.

With `type = "REML"`, the dispersion coefficients and the variance
components, \\\psi = (\gamma, \omega)\\, maximize the restricted
log-likelihood \$\$\ell_R(\psi) = \ell_m\\\hat\beta(\psi), \psi\\ -
\frac{1}{2} \log \det H\_{\beta\beta}\\\hat\beta(\psi), \psi\\,\$\$
where \\\ell_m\\ is the AGHQ marginal log-likelihood,
\\\hat\beta(\psi)\\ maximizes \\\ell_m(\beta, \psi)\\ over \\\beta\\,
and \\H\_{\beta\beta} = -\partial^2 \ell_m / \partial\beta
\partial\beta^\top\\ is the observed fixed-effect information, obtained
by central differences of the exact gradient of \\\ell_m\\. \\\ell_R\\
is the restricted likelihood obtained by integrating the mean
coefficients out of the AGHQ marginal likelihood with the Laplace
approximation under a flat prior on \\\beta\\, i.e. the Laplace
approximation of \\\log \int L_m(\beta, \psi)\\ d\beta\\; in the linear
mixed model this integral gives the REML criterion of Patterson and
Thompson (1971). The constant \\(p/2) \log(2\pi)\\ is omitted, as in
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md).
The random effects remain integrated by AGHQ; only \\\beta\\ is
integrated by the Laplace approximation. \\\ell_R\\ is defined at
\\\psi\\ when \\\hat\beta(\psi)\\ solves the score equation and
\\H\_{\beta\beta}\\ is positive definite; the line search rejects other
points. The estimates are a local maximum of \\\ell_R\\, which is
unbounded above where \\H\_{\beta\beta}\\ approaches singularity. With
few quadrature points and clusters with several modes, \\\ell_R\\ can be
too irregular to have a local maximum near the ML estimates; the search
then stops after 12 consecutive, or 40 in total, trial points without
progress, with code 2, and a larger `nAGQ` is needed. The accuracy of
the Laplace approximation over \\\beta\\ is measured at the estimates:
along each eigenvector \\v\\ of \\H\_{\beta\beta}\\ with eigenvalue
\\\lambda\\, with the columns of the mean design scaled to unit root
mean square, `reml_laplace_rise` is the mean increase of \\-\ell_m\\ at
\\\hat\beta \pm v / \sqrt{\lambda}\\, which is 0.5 when \\\ell_m\\ is
quadratic in \\\beta\\. Values outside 0.25 to 0.75 give a warning.
Unless `start` is given, the iterations start from each converged ML
solution, with a singular \\\Sigma\\ moved to the interior, and, when
none of these runs converges, from the ML estimates obtained with more
quadrature points and then from the default starting values (also used
when ML needed the additional starts). The converged run with the
largest \\\ell_R\\ is returned, after the same check at the boundary as
for ML. Multiplying a mean covariate by \\c \> 0\\ lowers \\\ell_R\\ by
the constant \\\log c\\, so values of \\\ell_R\\ are comparable only
between fits with the same mean design. \\\ell_R\\ is maximized by BFGS
over \\\psi\\, followed by Newton refinement, solving for
\\\hat\beta(\psi)\\ by Newton iterations at each step. Its gradient is
the total derivative of \\\ell_R\\ along \\\hat\beta(\psi)\\: the exact
gradient of \\\ell_m\\, with \\\partial\hat\beta / \partial\psi^\top\\
from the implicit function theorem, plus central differences of \\\log
\det H\_{\beta\beta}\\ along the tangent of the profile path. The
reported \\\hat\beta\\ is \\\hat\beta(\hat\psi)\\. The covariance of
\\\hat\psi\\, \\V\_\psi\\, is the inverse of a finite-difference Hessian
of \\-\ell_R\\. With \\J = \partial\hat\beta / \partial\psi^\top =
-H\_{\beta\beta}^{-1} H\_{\beta\psi}\\ at \\\hat\psi\\, where
\\H\_{\beta\psi} = -\partial^2 \ell_m / \partial\beta
\partial\psi^\top\\ is obtained by central differences of the exact
gradient, the delta method gives \\\mathrm{Var}(\hat\beta) =
H\_{\beta\beta}^{-1} + J V\_\psi J^\top\\ and \\\mathrm{Cov}(\hat\beta,
\hat\psi) = J V\_\psi\\, which account for the estimation of \\\psi\\.
ML estimates of the variance components can be biased in small samples
(Bonat et al., 2018), and REML adjusts for the estimation of \\\beta\\.
`logLik`, `AIC` and `BIC` use the marginal log-likelihood at the REML
estimates, and the value of \\\ell_R\\ is stored as `reml_logLik`. A
REML fit takes markedly longer than an ML fit of the same model.

This function supports a single grouping factor (two-level nesting),
Gaussian random effects in the mean submodel, and fixed-effect
(variable) dispersion.

Columns of the mean or dispersion design that are linear combinations of
earlier columns (aliased) are detected using pivoted QR as in
[`stats::lm()`](https://rdrr.io/r/stats/lm.html), reported in a warning
and omitted from the numerical optimization. Their coefficients and
standard errors are reported as `NA`, while `vcov` and `hessian` cover
the estimable parameters only. For REML fits `hessian` is the
information matrix whose inverse is the delta-method covariance
described above.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

Bonat, W. H., Lopes, J. E., Shimakura, S. E. and Ribeiro Jr., P. J.
(2018). Likelihood analysis for a class of simplex mixed models.
*Chilean Journal of Statistics*, **9**(2), 3–17.

Ferrari, S. L. P. and Cribari-Neto, F. (2004). Beta regression for
modelling rates and proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.
[doi:10.1080/0266476042000214501](https://doi.org/10.1080/0266476042000214501)

Patterson, H. D. and Thompson, R. (1971). Recovery of inter-block
information when block sizes are unequal. *Biometrika*, **58**(3),
545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, **4**(1), 12–35.
[doi:10.1080/10618600.1995.10474663](https://doi.org/10.1080/10618600.1995.10474663)

Stringer, A. (2023). Exact gradient evaluation for adaptive quadrature
approximate marginal likelihood in mixed models for grouped data. *arXiv
preprint* arXiv:2310.01589.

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
#> -3.21753 -0.67903 -0.03123  0.61146  2.47897 
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.13675    0.10024   1.364    0.172    
#> x1          -0.61152    0.01545 -39.573   <2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.40412    0.06902  -5.855 4.77e-09 ***
#> z1           0.37947    0.06423   5.908 3.47e-09 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Random effects:
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5885   0.7672
#> 
#> Log-likelihood: 495.9 | AIC: -981.9 | BIC:  -961 
#> Pseudo R-squared: 0.8893 | Observations: 480 | Groups: 60 | nAGQ: 7 | Iterations: 21 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 2.55e-10, Newton decrement = 1.06e-21). 
VarCorr(fit)
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5885   0.7672

# Restricted maximum likelihood for the dispersion and variance components.
fit_reml <- fastsimplexregmixed(y ~ x1 | z1, random = ~ 1 | g, data = dat,
                                nAGQ = 7, n_threads = 1, type = "REML")
VarCorr(fit_reml)
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5986   0.7737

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
#> Pseudo R-squared: 0.9613 | Observations: 32 | Groups: 10 | nAGQ: 15 | Iterations: 42 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 2.51e-09, Newton decrement = 7.89e-24). 
```
