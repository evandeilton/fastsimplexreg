# fastsimplexreg

`fastsimplexreg` fits **simplex regression** models for continuous
proportions in $`(0, 1)`$ — and on $`[0, 1]`$ when boundary zeros or
ones are present — with separate submodels for the mean and the
dispersion, following Barndorff-Nielsen and Jorgensen (1991). The
package covers four model families:

- [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md):
  fixed-effects simplex regression by maximum likelihood (ML) or
  Cox-Reid restricted maximum likelihood (REML).
- [`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md):
  two-level simplex mixed-effects models estimated by ML or REML with
  adaptive Gauss-Hermite quadrature (AGHQ).
- [`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md):
  marginal longitudinal simplex GEE with `"Ind"`, `"Exc"`, `"AR1"`, and
  continuous-time `"CAR1"` working correlations.
- [`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md):
  zero-, one-, and zero-one-inflated simplex models for proportions on
  $`[0, 1]`$.

The numerical core — log-likelihood, analytic score and observed
Hessian, Fisher-scoring/Newton and BFGS optimizers, AGHQ, GEE,
closed-form CDF, quantiles, random generation, residuals, and prediction
— is written in C++17 with `RcppArmadillo` and optional `OpenMP`.

## The model

For continuous proportions $`Y_i \in (0, 1)`$ with mean
$`\mu_i \in (0, 1)`$ and dispersion $`\phi_i > 0`$,

``` math
Y_i \sim \mathrm{Simplex}(\mu_i, \phi_i), \qquad
g(\mu_i) = \mathbf{x}_i^\top \boldsymbol\beta, \qquad
h(\phi_i) = \mathbf{z}_i^\top \boldsymbol\gamma,
```

with density

``` math
f(y; \mu, \phi) = \left[2\pi\phi\,\{y(1-y)\}^3\right]^{-1/2}
\exp\!\left\lbrace -\frac{1}{2\phi}\,
\frac{(y-\mu)^2}{y(1-y)\,\mu^2(1-\mu)^2}\right\rbrace, \qquad 0 < y < 1.
```

## Installation

You can install the development version from
[GitHub](https://github.com/evandeilton/fastsimplexreg):

``` r

# install.packages("remotes")
remotes::install_github("evandeilton/fastsimplexreg")
```

## Formula interface and links

Mean and dispersion submodels are separated by `|` using `Formula`:

``` r

fit <- fastsimplexreg(y ~ x1 + x2 | z1 + z2, data = dat, link = "logit")
```

Omitting the second part (`y ~ x1 + x2`) fits a constant dispersion
(`| 1`). Each part may carry its own
[`offset()`](https://rdrr.io/r/stats/offset.html), and case `weights`
are supported across all four model families.

| Mean link           | $`g(\mu)`$                 | $`g^{-1}(\eta)`$            |
|---------------------|----------------------------|-----------------------------|
| `logit`             | $`\log\{\mu/(1-\mu)\}`$    | $`1/(1 + e^{-\eta})`$       |
| `probit`            | $`\Phi^{-1}(\mu)`$         | $`\Phi(\eta)`$              |
| `cloglog`           | $`\log\{-\log(1-\mu)\}`$   | $`1 - \exp(-\exp(\eta))`$   |
| `neglog` / `loglog` | $`-\log\{-\log(\mu)\}`$    | $`\exp(-\exp(-\eta))`$      |
| `cauchit`           | $`\tan\{\pi(\mu - 1/2)\}`$ | $`1/2 + \arctan(\eta)/\pi`$ |

The `neglog` link follows Zhang, Qiu, and Shi (2016). The dispersion
link (`link.phi`) defaults to `"log"`, and also supports `"sqrt"` and
`"identity"` in
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
and
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md).

## Fixed-effects regression

Using `ReadingSkills` from **betareg**, we model reading `accuracy` by
`dyslexia` and `iq`, letting dispersion vary with `dyslexia`:

``` r

library(fastsimplexreg)
data("ReadingSkills", package = "betareg")

fit <- fastsimplexreg(accuracy ~ dyslexia + iq | dyslexia,
                      data = ReadingSkills, link = "logit")
summary(fit)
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
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood: 68.01 | AIC:  -126 | BIC: -117.1 
#> Deviance:  1538 | Pseudo R-squared: 0.5383 | Observations: 44 | Iterations: 9 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 9.59e-07, Newton decrement = 7.04e-15).
```

Standard extractors, profile confidence intervals, and Cox-Reid REML
(`type = "REML"`) work out of the box:

``` r

coef(fit)
#>       (Intercept)          dyslexia                iq (phi)_(Intercept) 
#>          1.376968         -0.976566         -0.043688          1.424190 
#>    (phi)_dyslexia 
#>         -2.691746
confint(fit)
#>                        2.5 %      97.5 %
#> (Intercept)        1.0760679  1.67786898
#> dyslexia          -1.2800613 -0.67307074
#> iq                -0.1834391  0.09606314
#> (phi)_(Intercept)  1.0023478  1.84603270
#> (phi)_dyslexia    -3.1155143 -2.26797755
head(predict(fit, type = "both"))
#>          mu      phi
#> 1 0.9103083 61.30958
#> 2 0.9111500 61.30958
#> 3 0.9115700 61.30958
#> 4 0.9091711 61.30958
#> 5 0.9155270 61.30958
#> 6 0.9159282 61.30958
```

## Mixed-effects models

For clustered proportions,
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)
adds Gaussian random effects
$`\mathbf{b}_j \sim N_q(\mathbf{0}, \boldsymbol\Sigma)`$ to the mean
submodel and integrates them out by AGHQ (Pinheiro and Bates, 1995). On
`GasolineYield` (10 crude-oil batches):

``` r

data("GasolineYield", package = "betareg")

mfit <- fastsimplexregmixed(yield ~ temp, random = ~ 1 | batch,
                            data = GasolineYield, link = "logit", nAGQ = 15)
summary(mfit)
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
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Random effects:
#> Random effects covariance (group: batch)
#>             Variance Std.Dev.
#> (Intercept)   0.3406   0.5836
#> 
#> Log-likelihood: 53.17 | AIC: -98.34 | BIC: -92.48 
#> Pseudo R-squared: 0.9613 | Observations: 32 | Groups: 10 | nAGQ: 15 | Iterations: 42 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 2.5e-09, Newton decrement = 7.84e-24).
VarCorr(mfit)
#> Random effects covariance (group: batch)
#>             Variance Std.Dev.
#> (Intercept)   0.3406   0.5836
```

REML estimation (`type = "REML"`), population-marginal predictions
(`predict(mfit, type = "marginal")`), AGHQ posterior means
(`ranef(mfit, method = "mean")`), profile confidence intervals, and
boundary-adjusted likelihood-ratio tests
([`anova()`](https://rdrr.io/r/stats/anova.html)) are included.

## Longitudinal GEE

For marginal repeated-measures models,
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)
implements score-based simplex GEE (Song and Tan, 2000; Song, Qiu, and
Tan, 2004) with Liang-Zeger robust standard errors and QIC (Pan, 2001):

``` r

set.seed(1)
n_id <- 40
t_per <- 5
dat_gee <- data.frame(
  id   = rep(seq_len(n_id), each = t_per),
  time = rep(seq_len(t_per), times = n_id),
  x    = rnorm(n_id * t_per)
)
dat_gee$y <- rsimplex(nrow(dat_gee),
                      simplex_linkinv(0.2 + 0.6 * dat_gee$x, "logit"), 0.8)

gfit <- fastsimplexgee(y ~ x, id = id, time = time, data = dat_gee,
                       corr = "AR1")
summary(gfit)
#> 
#> Call:
#> fastsimplexgee(formula = y ~ x, id = id, time = time, data = dat_gee, 
#>     corr = "AR1")
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.35729 -0.71048 -0.03537  0.65160  2.72272 
#> 
#> Coefficients (mean model with logit link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.18012    0.02864   6.288 3.21e-10 ***
#> x            0.55324    0.02818  19.634  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)
#> (Intercept) 0.007757   0.079703   0.097    0.922
#> 
#> Working correlation: AR1 | alpha: -0.03858 
#> QIC: -337.9 | QICu: -336.3 | Pseudo R-squared: 0.5586 
#> Groups: 40 | Observations: 200 | Iterations: 5 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied.
```

## Zero/one-inflated proportions

When responses include exact `0`s or `1`s,
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)
jointly models the interior simplex distribution and the boundary
probabilities (Ospina and Ferrari, 2010, 2012), with standard
extractors, randomized quantile residuals, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) diagnostics:

``` r

set.seed(2)
n <- 300
dat_z <- data.frame(x = rnorm(n))
y_int <- rsimplex(n, simplex_linkinv(0.3 + 0.5 * dat_z$x, "logit"), 0.8)
u <- runif(n)
dat_z$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y_int))

zfit <- fastsimplexzois(y ~ x | 1 | 1 | 1, data = dat_z)
coef(zfit)
#>        (Intercept)                  x  (phi)_(Intercept) (zero)_(Intercept) 
#>          0.3066839          0.5398407         -0.2923833         -2.0023242 
#>  (one)_(Intercept) 
#>         -2.0340729
head(predict(zfit, type = "all"))
#>    response        mu       phi       pi0       pi1
#> 1 0.4633675 0.4557394 0.7464824 0.1066667 0.1033333
#> 2 0.5775244 0.6002419 0.7464824 0.1066667 0.1033333
#> 3 0.7053408 0.7620347 0.7464824 0.1066667 0.1033333
#> 4 0.4388405 0.4246926 0.7464824 0.1066667 0.1033333
#> 5 0.5500485 0.5654623 0.7464824 0.1066667 0.1033333
#> 6 0.5721443 0.5934316 0.7464824 0.1066667 0.1033333
```

## Performance notes

- **Analytic score and observed Hessian** for every mean and dispersion
  link, paired with a hybrid Fisher-scoring/Newton solver for moderate
  dimensions and scaled BFGS for wide designs.
- **Zero-allocation AGHQ engine** for `q <= 3` random effects, avoiding
  BLAS contention inside OpenMP loops.
- **C++ OpenMP throughout**: fitting, inference, residuals, deviance,
  predictions, and `d`/`p`/`q`/`r` distribution functions all run in
  compiled code (`n_threads = 1L` by default; `n_threads = 0L` requests
  all available threads).
- **Lightweight imports**: `ggplot2` and `patchwork` are optional
  (`Suggests`), and `broom`/`generics` and `sandwich` methods register
  automatically when those packages are loaded.

See the [benchmark
article](https://evandeilton.github.io/fastsimplexreg/articles/benchmark.html)
for timing comparisons against `simplexreg` and `betareg` (the
reproducible study ships in `inst/benchmark/`).

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116. <https://doi.org/10.1016/0047-259X(91)90008-P>

Cox, D. R. and Reid, N. (1987). Parameter orthogonality and approximate
conditional inference. *Journal of the Royal Statistical Society: Series
B (Methodological)*, **49**(1), 1–39.
<https://doi.org/10.1111/j.2517-6161.1987.tb01422.x>

Ospina, R. and Ferrari, S. L. P. (2010). Inflated beta distributions.
*Statistical Papers*, **51**(1), 111–126.
<https://doi.org/10.1007/s00362-008-0125-4>

Ospina, R. and Ferrari, S. L. P. (2012). A general class of zero-or-one
inflated beta regression models. *Computational Statistics & Data
Analysis*, **56**(6), 1609–1623.
<https://doi.org/10.1016/j.csda.2011.10.005>

Pan, W. (2001). Akaike’s information criterion in generalized estimating
equations. *Biometrics*, **57**(1), 120–125.
<https://doi.org/10.1111/j.0006-341X.2001.00120.x>

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, **4**(1), 12–35.
<https://doi.org/10.1080/10618600.1995.10474663>

Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
continuous proportional data. *Biometrics*, **56**(2), 496–502.
<https://doi.org/10.1111/j.0006-341X.2000.00496.x>

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
<https://doi.org/10.1002/bimj.200110052>

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
<https://doi.org/10.18637/jss.v071.i11>

## License

MIT © José Evandeilton Lopes.
