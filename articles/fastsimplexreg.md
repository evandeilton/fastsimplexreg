# Fast simplex regression with variable dispersion

## 1. Bounded proportions and the simplex distribution

Continuous proportions and rates in the open interval $`(0, 1)`$ — a
share of budget spent, a recovery rate, a test accuracy — do not fit
ordinary linear regression well: their support is bounded and their
variance shrinks toward $`0`$ and $`1`$. Two likelihood-based families
are standard in this setting: beta regression and **simplex
regression**. This package implements the simplex family.

A random variable $`Y \in (0, 1)`$ follows the simplex distribution
(Barndorff-Nielsen and Jorgensen, 1991) with mean $`\mu \in (0, 1)`$ and
dispersion $`\phi > 0`$, written $`Y \sim \mathrm{Simplex}(\mu, \phi)`$,
when its density is
``` math
f(y; \mu, \phi) = \bigl[2\pi\,\phi\,\{y(1-y)\}^3\bigr]^{-1/2}
  \exp\!\left\{ -\frac{1}{2\phi}\, d(y; \mu) \right\},
\qquad
d(y; \mu) = \frac{(y-\mu)^2}{y(1-y)\,\mu^2(1-\mu)^2},
```
where $`d(y; \mu)`$ is the unit deviance. The mean of $`Y`$ is $`\mu`$,
and to first order $`\mathrm{Var}(Y) \approx \phi\, \mu^3(1-\mu)^3`$.
The dispersion $`\phi`$ corresponds to $`\sigma^2`$ in Barndorff-Nielsen
and Jorgensen (1991).

``` r

grid <- seq(0.001, 0.999, length.out = 400)
op <- par(mar = c(4, 4, 1, 1))
plot(grid, dsimplex(grid, mu = 0.5, phi = 1), type = "l", lwd = 2,
     xlab = "y", ylab = "density", ylim = c(0, 4))
lines(grid, dsimplex(grid, mu = 0.5, phi = 0.3), lwd = 2, lty = 2, col = "#1a5276")
lines(grid, dsimplex(grid, mu = 0.3, phi = 1),   lwd = 2, lty = 3, col = "#a93226")
legend("topright", bty = "n",
       legend = c("mu=0.5, phi=1", "mu=0.5, phi=0.3", "mu=0.3, phi=1"),
       lwd = 2, lty = 1:3, col = c("black", "#1a5276", "#a93226"))
```

![](fastsimplexreg_files/figure-html/density-shape-1.png)

``` r

par(op)
```

Smaller $`\phi`$ concentrates mass around $`\mu`$; moving $`\mu`$ away
from $`1/2`$ skews the distribution.

## 2. The regression model

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
models the mean and the dispersion at the same time:
``` math
Y_i \sim \mathrm{Simplex}(\mu_i, \phi_i), \qquad
g(\mu_i) = x_i^\top\beta, \qquad
h(\phi_i) = z_i^\top\gamma.
```
The mean link $`g`$ can be `logit`, `probit`, `cloglog`, `neglog` (alias
`loglog`), or `cauchit`. The dispersion link $`h`$ (`link.phi`) defaults
to `log`, with `sqrt` and `identity` also available.

| Mean link           | $`g(\mu)`$                 | $`g^{-1}(\eta)`$            |
|---------------------|----------------------------|-----------------------------|
| `logit`             | $`\log\{\mu/(1-\mu)\}`$    | $`1/(1+e^{-\eta})`$         |
| `probit`            | $`\Phi^{-1}(\mu)`$         | $`\Phi(\eta)`$              |
| `cloglog`           | $`\log\{-\log(1-\mu)\}`$   | $`1 - \exp(-e^{\eta})`$     |
| `neglog` / `loglog` | $`-\log\{-\log\mu\}`$      | $`\exp(-e^{-\eta})`$        |
| `cauchit`           | $`\tan\{\pi(\mu - 1/2)\}`$ | $`1/2 + \arctan(\eta)/\pi`$ |

The two submodels are separated by `|` in a `Formula`:

``` r

fastsimplexreg(y ~ x1 + x2 | z1 + z2, data = dat, link = "logit")
```

Omitting the second part (`y ~ x1 + x2`) fits constant dispersion. Both
parts accept independent
[`offset()`](https://rdrr.io/r/stats/offset.html) terms, and case
`weights` are supported.

## 3. A worked example: reading skills

We use `ReadingSkills` from **betareg**: `accuracy` is a
reading-accuracy score in $`(0, 1)`$ for 44 children, `dyslexia` marks
dyslexia status, and `iq` is a standardized nonverbal IQ score.

``` r

if (has_betareg) {
  data("ReadingSkills", package = "betareg")
} else {
  set.seed(1)
  n <- 44
  ReadingSkills <- data.frame(
    dyslexia = factor(rep(c("no", "yes"), each = n / 2)),
    iq = rnorm(n)
  )
  mu <- simplex_linkinv(1.0 - 0.9 * (ReadingSkills$dyslexia == "yes") +
                          0.4 * ReadingSkills$iq, "logit")
  ReadingSkills$accuracy <- rsimplex(n, mu, exp(0.5))
}
head(ReadingSkills)
#>   accuracy dyslexia     iq accuracy1
#> 1  0.88386       no  0.827   0.88386
#> 2  0.76524       no  0.590   0.76524
#> 3  0.91508       no  0.471   0.91508
#> 4  0.98376       no  1.144   0.98376
#> 5  0.88386       no -0.676   0.88386
#> 6  0.70905       no -0.795   0.70905
```

We let the mean depend on `dyslexia` and `iq`, and the dispersion depend
on `dyslexia`:

``` r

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

The usual extractors, profile confidence intervals, and nested model
tests work as in [`glm()`](https://rdrr.io/r/stats/glm.html):

``` r

fit0 <- fastsimplexreg(accuracy ~ dyslexia + iq,
                       data = ReadingSkills, link = "logit")
anova(fit0, fit)
#> Likelihood Ratio Test Table
#> 
#> Model 1: accuracy ~ dyslexia + iq
#> Model 2: accuracy ~ dyslexia + iq | dyslexia
#>         Df LogLik Deviance  Pr(>Chi)    
#> Model 1  4 31.675                       
#> Model 2  5 68.005   72.661 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
confint(fit)
#>                        2.5 %      97.5 %
#> (Intercept)        1.0760679  1.67786898
#> dyslexia          -1.2800613 -0.67307074
#> iq                -0.1834391  0.09606314
#> (phi)_(Intercept)  1.0023478  1.84603270
#> (phi)_dyslexia    -3.1155143 -2.26797755
```

In small samples, Cox-Reid restricted maximum likelihood (Cox and Reid,
1987) reduces downward bias in the dispersion estimates:

``` r

fit_reml <- fastsimplexreg(accuracy ~ dyslexia + iq | dyslexia,
                           data = ReadingSkills, type = "REML")
rbind(ML = coef(fit, "dispersion"), REML = coef(fit_reml, "dispersion"))
#>      (Intercept)  dyslexia
#> ML      1.424190 -2.691746
#> REML    1.500095 -2.657209
```

### Diagnostics and link comparison

By default, [`residuals()`](https://rdrr.io/r/stats/residuals.html)
returns deterministic quantile residuals (Dunn and Smyth, 1996);
exact-variance Pearson (`"stdPerr"`), standardized score (`"stdscor"`),
deviance, and response residuals are also available, alongside
[`hatvalues()`](https://rdrr.io/r/stats/influence.measures.html) and
[`cooks.distance()`](https://rdrr.io/r/stats/influence.measures.html).

``` r

plot(fit, which = 1:4)
```

![](fastsimplexreg_files/figure-html/diagnostics-1.png)

Comparing all five mean links by AIC takes a few lines:

``` r

links <- c("logit", "probit", "cloglog", "neglog", "cauchit")
aic <- sapply(links, function(lk)
  AIC(fastsimplexreg(accuracy ~ dyslexia + iq | dyslexia,
                     data = ReadingSkills, link = lk)))
round(sort(aic), 2)
#> cauchit  neglog   logit  probit cloglog 
#> -126.25 -126.06 -126.01 -125.95 -125.84
```

## 4. The distribution family

[`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`psimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`qsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
and
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
follow base R recycling, `NA`, `log`, `log.p`, and `lower.tail`
conventions. The CDF is evaluated in closed form on the log scale so
tail probabilities stay accurate.

``` r

dsimplex(c(0.2, 0.5, 0.8), mu = 0.5, phi = 1)
#> [1] 0.06924763 3.19153824 0.06924763
psimplex(c(0.2, 0.5, 0.8), mu = 0.5, phi = 1)
#> [1] 0.001349898 0.500000000 0.998650102

qs <- qsimplex(c(0.1, 0.5, 0.9), mu = 0.35, phi = 0.8)
rbind(q = qs, p_back = psimplex(qs, mu = 0.35, phi = 0.8))
#>             [,1]      [,2]     [,3]
#> q      0.2345842 0.3440717 0.473921
#> p_back 0.1000000 0.5000000 0.900000

set.seed(42)
y <- rsimplex(5000, mu = 0.35, phi = 0.8)
c(sample_mean = mean(y), target_mu = 0.35)
#> sample_mean   target_mu 
#>   0.3481143   0.3500000
```

## 5. Going further: longitudinal GEE and boundary 0/1 data

For clustered data with random effects, see the [mixed-models
vignette](https://evandeilton.github.io/fastsimplexreg/articles/fastsimplexregmixed.md)
([`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)).
Two additional model families cover marginal longitudinal data and
boundary values — see the [longitudinal GEE and zero/one-inflated models
vignette](https://evandeilton.github.io/fastsimplexreg/articles/gee-and-zois.md)
for the full theory and worked examples:

- **[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md)**
  fits score-based simplex GEE (Song and Tan, 2000; Song, Qiu, and
  Tan, 2004) with `"Ind"`, `"Exc"`, `"AR1"`, or `"CAR1"` correlation,
  Liang-Zeger robust standard errors, and QIC (Pan, 2001):

``` r

set.seed(10)
dat_g <- data.frame(
  id   = rep(1:30, each = 4),
  time = rep(1:4, times = 30),
  x    = rnorm(120)
)
dat_g$y <- rsimplex(120, simplex_linkinv(0.2 + 0.5 * dat_g$x, "logit"), 0.8)
gfit <- fastsimplexgee(y ~ x, id = id, time = time, data = dat_g, corr = "AR1")
coef(gfit)
#>       (Intercept)                 x (phi)_(Intercept) 
#>        0.19023671        0.45100146       -0.09392611
c(alpha = gfit$alpha, QIC = gfit$QIC)
#>        alpha          QIC 
#>    0.1726435 -202.9454325
```

- **[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md)**
  handles proportions on $`[0, 1]`$ with exact `0`s and/or `1`s, in the
  spirit of the inflated beta models of Ospina and Ferrari (2010, 2012):

``` r

set.seed(11)
dat_z <- data.frame(x = rnorm(250))
u <- runif(250)
y0 <- rsimplex(250, simplex_linkinv(0.3 + 0.5 * dat_z$x, "logit"), 0.8)
dat_z$y <- ifelse(u < 0.10, 0, ifelse(u > 0.92, 1, y0))

zfit <- fastsimplexzois(y ~ x | 1 | 1 | 1, data = dat_z)
coef(zfit)
#>        (Intercept)                  x  (phi)_(Intercept) (zero)_(Intercept) 
#>          0.3096494          0.4754881         -0.2202538         -2.1041342 
#>  (one)_(Intercept) 
#>         -2.3272777
```

## 6. Performance notes

The numerical path — log-likelihood, analytic score and observed
Hessian, hybrid Fisher-scoring/Newton and scaled BFGS optimizers,
residuals, deviance, prediction, and distribution functions — runs in
C++17 with optional OpenMP parallelism (`n_threads = 1L` by default;
`n_threads = 0L` uses all available threads). Pass `inference = FALSE`
when you only need point estimates on large data sets, or
`information = "expected"` for standard errors from the block-diagonal
Fisher information. The default, `information = "observed"`, follows the
recommendation of Efron and Hinkley (1978).

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116. <https://doi.org/10.1016/0047-259X(91)90008-P>

Cox, D. R. and Reid, N. (1987). Parameter orthogonality and approximate
conditional inference. *Journal of the Royal Statistical Society: Series
B (Methodological)*, **49**(1), 1–39.
<https://doi.org/10.1111/j.2517-6161.1987.tb01422.x>

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
<https://doi.org/10.1080/10618600.1996.10474708>

Efron, B. and Hinkley, D. V. (1978). Assessing the accuracy of the
maximum likelihood estimator: observed versus expected Fisher
information. *Biometrika*, **65**(3), 457–483.
<https://doi.org/10.1093/biomet/65.3.457>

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

Song, P. X.-K. and Tan, M. (2000). Marginal models for longitudinal
continuous proportional data. *Biometrics*, **56**(2), 496–502.
<https://doi.org/10.1111/j.0006-341X.2000.00496.x>

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
<https://doi.org/10.1002/bimj.200110052>

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R package for
regression analysis of proportional data using the simplex distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
<https://doi.org/10.18637/jss.v071.i11>
