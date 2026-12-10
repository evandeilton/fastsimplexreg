# Simplex mixed models for nested proportion data

## 1. Nested proportion data

Continuous proportions in $`(0, 1)`$ often come in clusters: repeated
measurements on the same subject, students in schools, or batches in an
experiment. Ignoring that clustering understates uncertainty and can
distort estimates.
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
extends
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/articles/fastsimplexreg.md)
with cluster-specific random effects while keeping variable dispersion.

## 2. The two-level simplex mixed model

For observation $`i`$ in cluster $`j`$, conditional on a random effect
$`b_j \sim N_q(0, \Sigma)`$,
``` math
y_{ij} \mid b_j \sim \mathrm{Simplex}(\mu_{ij}, \phi_{ij}), \qquad
g(\mu_{ij}) = x_{ij}^\top\beta + z_{ij}^\top b_j, \qquad
\log\phi_{ij} = w_{ij}^\top\gamma.
```
The mean link $`g`$ can be `logit`, `probit`, `cloglog`, `neglog` (alias
`loglog`), or `cauchit`; dispersion uses a log link and carries fixed
effects. Case `weights` and per-submodel
[`offset()`](https://rdrr.io/r/stats/offset.html) terms are also
supported.

Because $`b_j`$ is unobserved, estimation maximizes the marginal
likelihood
``` math
\ell(\theta) = \sum_j \log \int_{\mathbb{R}^q}
  \exp\!\Big\{\textstyle\sum_i \log f(y_{ij}\mid b)\Big\}\,
  N(b; 0, \Sigma)\, \mathrm{d}b,
```
approximated by **adaptive Gauss-Hermite quadrature** (AGHQ; Pinheiro
and Bates, 1995). Each cluster integral is centered at its posterior
mode and scaled by its curvature before applying an `nAGQ`-point
Gauss-Hermite rule. The covariance $`\Sigma = D D^\top`$ is
parameterized on an unconstrained log-Cholesky scale so it stays
positive definite.

### The `random` interface

Random effects use the familiar lme4-style bar:

- `random = ~ 1 | subject` — random intercept;
- `random = ~ 1 + t | subject` — random intercept and slope in `t`;
- `random = ~ 0 + t | subject` — random slope only.

## 3. A worked example: gasoline yield by crude-oil batch

We use `GasolineYield` from **betareg**: `yield` is the proportion of
crude oil converted to gasoline across temperatures `temp` for 10
crude-oil `batch`es.

``` r

if (has_betareg) {
  data("GasolineYield", package = "betareg")
} else {
  set.seed(1)
  J <- 10; nj <- 3; n <- J * nj
  batch <- factor(rep(seq_len(J), each = nj))
  temp <- rep(c(205, 275, 345), J) + rnorm(n, 0, 5)
  b <- rnorm(J, 0, 0.5)[batch]
  mu <- simplex_linkinv(-2.5 + 0.006 * temp + b, "logit")
  GasolineYield <- data.frame(yield = rsimplex(n, mu, exp(-1)), temp = temp,
                              batch = batch)
}
str(GasolineYield)
#> 'data.frame':    32 obs. of  6 variables:
#>  $ yield   : num  0.122 0.223 0.347 0.457 0.08 0.131 0.266 0.074 0.182 0.304 ...
#>  $ gravity : num  50.8 50.8 50.8 50.8 40.8 40.8 40.8 40 40 40 ...
#>  $ pressure: num  8.6 8.6 8.6 8.6 3.5 3.5 3.5 6.1 6.1 6.1 ...
#>  $ temp10  : num  190 190 190 190 210 210 210 217 217 217 ...
#>  $ temp    : num  205 275 345 407 218 273 347 212 272 340 ...
#>  $ batch   : Factor w/ 10 levels "1","2","3","4",..: 1 1 1 1 2 2 2 3 3 3 ...
#>   ..- attr(*, "contrasts")= num [1:10, 1:9] 1 0 0 0 0 0 0 0 0 0 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:10] "1" "2" "3" "4" ...
#>   .. .. ..$ : chr [1:9] "1" "2" "3" "4" ...
```

``` r

fit <- fastsimplexregmixed(
  yield ~ temp,
  random = ~ 1 | batch,
  data = GasolineYield,
  link = "logit",
  nAGQ = 15,
  n_threads = 1
)
summary(fit)
#> 
#> Call:
#> fastsimplexregmixed(formula = yield ~ temp, data = GasolineYield, 
#>     random = ~1 | batch, link = "logit", nAGQ = 15, n_threads = 1)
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
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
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

Variance components and cluster random effects (empirical-Bayes modes by
default, or AGHQ posterior means via `method = "mean"`):

``` r

VarCorr(fit)
#> Random effects covariance (group: batch)
#>             Variance Std.Dev.
#> (Intercept)   0.3406   0.5836
head(cbind(mode = ranef(fit)[, 1], mean = ranef(fit, method = "mean")[, 1]))
#>        mode      mean
#> 1 0.9356345 0.9425120
#> 2 0.4541725 0.4659208
#> 3 0.6156294 0.6282207
#> 4 0.1598587 0.1690256
#> 5 0.1528583 0.1663123
#> 6 0.1309976 0.1434677
```

To test whether the random intercept improves on the pooled
fixed-effects fit, [`anova()`](https://rdrr.io/r/stats/anova.html) uses
the boundary-adjusted chi-bar-squared mixture (Self and Liang, 1987;
Stram and Lee, 1994):

``` r

fit_fixed <- fastsimplexreg(yield ~ temp, data = GasolineYield, link = "logit")
anova(fit_fixed, fit)
#> Likelihood Ratio Test Table
#> 
#> Model 1: yield ~ temp
#> Model 2: yield ~ temp | random = ~1 | batch
#> Boundary-adjusted chi-bar-squared p-value used for variance-component test.
#>         Df LogLik Deviance  Pr(>Chi)    
#> Model 1  3 37.647                       
#> Model 2  4 53.172   31.051 1.257e-08 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

### Conditional, population, and marginal predictions

[`predict()`](https://rdrr.io/r/stats/predict.html) supports three views
of the mean:

- **conditional** (default): includes the cluster’s estimated random
  effect;
- **population** (`re.form = NA`): sets $`b = 0`$ on the link scale;
- **marginal** (`type = "marginal"`): integrates
  $`E_b[g^{-1}(x^\top\beta + z^\top b)]`$ over
  $`b \sim N(0, \hat\Sigma)`$ by Gauss-Hermite quadrature.

``` r

b1 <- levels(GasolineYield$batch)[1]
newd <- data.frame(temp = c(250, 350, 450),
                   batch = factor(b1, levels = levels(GasolineYield$batch)))
data.frame(
  temp        = newd$temp,
  conditional = predict(fit, newdata = newd, type = "response"),
  population  = predict(fit, newdata = newd, type = "response", re.form = NA),
  marginal    = predict(fit, newdata = newd, type = "marginal")
)
#>   temp conditional population   marginal
#> 1  250   0.1616028 0.07030688 0.07998817
#> 2  350   0.3897324 0.20035584 0.21548913
#> 3  450   0.6790645 0.45359426 0.45697455
```

### Diagnostics

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the same
four diagnostic panels as
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
using residuals conditional on the estimated random effects:

``` r

plot(fit, which = 1:4)
```

![](fastsimplexregmixed_files/figure-html/diagnostics-1.png)

## 4. Choosing `nAGQ` and performance

`nAGQ` trades accuracy for cost, and `nAGQ = 1` (Laplace) is not
recommended for inference: use `nAGQ >= 5` always, and `nAGQ >= 11` when
reporting standard errors or confidence intervals. Because the
quadrature grid has $`\mathtt{nAGQ}^q`$ nodes per cluster, keep the
random-effects dimension small ($`q \le 3`$). For $`q \le 3`$, the
entire per-cluster solver runs in stack arithmetic with no BLAS calls
inside OpenMP, so cluster parallelism (`n_threads`) scales cleanly.

## 5. Scope

[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
supports a single grouping factor (two-level nesting), Gaussian random
effects in the mean submodel, and fixed-effect variable dispersion. If
you prefer a marginal longitudinal model without random effects, see
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
in the [longitudinal GEE and zero/one-inflated models
vignette](https://evandeilton.github.io/fastsimplexreg/articles/gee-and-zois.md)
(Song and Tan, 2000; Song, Qiu, and Tan, 2004).

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116. <https://doi.org/10.1016/0047-259X(91)90008-P>

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, **4**(1), 12–35.
<https://doi.org/10.1080/10618600.1995.10474663>

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*,
**82**(398), 605–610. <https://doi.org/10.1080/01621459.1987.10478472>

Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
continuous proportional data. *Biometrics*, **56**(2), 496–502.
<https://doi.org/10.1111/j.0006-341X.2000.00496.x>

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
<https://doi.org/10.1002/bimj.200110052>

Stram, D. O. and Lee, J. W. (1994). Variance components testing in the
longitudinal mixed effects model. *Biometrics*, **50**(4), 1171–1177.
<https://doi.org/10.2307/2533455>
