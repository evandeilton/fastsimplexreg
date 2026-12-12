# Fit a Zero/One-Inflated Simplex Regression Model

Fits a zero-inflated, one-inflated, or zero-one-inflated simplex (ZOIS)
regression model for continuous proportions taking values in the closed
interval \\\[0, 1\]\\ (Barndorff-Nielsen and Jorgensen, 1991). The
inflated structure follows the inflated beta regressions of Ospina and
Ferrari (2010) for both boundaries and Ospina and Ferrari (2012) for one
boundary. The distribution is a three-component mixture placing point
masses \\\pi_0 = P(Y = 0)\\ at zero and \\\pi_1 = P(Y = 1)\\ at one, and
a continuous \\\mathrm{Simplex}(\mu, \phi)\\ density on the interior
\\(0, 1)\\ with weight \\1 - \pi_0 - \pi_1\\: \$\$E\[Y_i\] =
\pi\_{1,i} + (1 - \pi\_{0,i} - \pi\_{1,i})\\\mu_i.\$\$

Separate submodels for up to four components are specified with the
multi-part Formula interface:

`y ~ mu_terms | phi_terms | zero_terms | one_terms`

## Usage

``` r
fastsimplexzois(
  formula,
  data,
  link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
  link.phi = c("log", "sqrt", "identity"),
  weights = NULL,
  type = c("ML", "REML"),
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
  control = NULL
)
```

## Arguments

- formula:

  A multi-part formula with one to four RHS components:
  `y ~ mu_terms | phi_terms | zero_terms | one_terms`. Each part may
  carry its own [`offset()`](https://rdrr.io/r/stats/offset.html) term.
  Omitted parts default to intercept-only (`~ 1`) when active.

- data:

  A `data.frame` (or object coercible to one) containing the response in
  \\\[0, 1\]\\ and covariates.

- link:

  Character string selecting the mean link function for the interior
  simplex component: `"logit"` (default), `"probit"`, `"cloglog"`,
  `"neglog"`, `"loglog"`, or `"cauchit"`.

- link.phi:

  Character string selecting the dispersion link function for the
  interior simplex component: `"log"` (default), `"sqrt"`, or
  `"identity"`.

- weights:

  Optional non-negative prior observation weights, evaluated inside
  `data` first and then in the calling environment. A coefficient that
  cannot be estimated from the observations with positive weight is
  `NA`.

- type:

  Character string selecting `"ML"` (default) or `"REML"` for the
  interior simplex submodel (Cox–Reid REML as in
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)).
  With `"REML"`, `logLik`, `AIC` and `BIC` are evaluated at the REML
  estimates, and [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) and `glance()` warn.

- maxit:

  Integer; maximum optimizer iterations for the interior and boundary
  submodels (default `300L`).

- rel_tol:

  Numeric; relative objective tolerance for the interior optimizer.

- grad_tol:

  Numeric; convergence tolerance on the Newton decrement or the gradient
  (see the Details of
  [`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)).

- n_threads:

  Integer number of OpenMP threads (`0L` requests all available threads;
  default `1L`).

- inference:

  Logical; if `TRUE` (default), computes the block-diagonal
  variance-covariance matrix and standard errors.

- information:

  Character string selecting `"observed"` (default) or `"expected"`
  Fisher information for the interior submodel.

- trace:

  Logical; if `TRUE`, prints optimizer progress.

- subset:

  Optional expression selecting a subset of observations, evaluated
  inside `data` first and then in the calling environment.

- na.action:

  Missing-data handler such as
  [`stats::na.omit()`](https://rdrr.io/r/stats/na.fail.html) or
  [`stats::na.exclude()`](https://rdrr.io/r/stats/na.fail.html).

- model, x, y:

  Logical; store the model frame, design matrices, and response vector
  in the fitted object.

- control:

  Optional control list created by
  [`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md).

## Value

An object of S3 class `"simplex_zois"`: a list containing `coefficients`
(a list with `mean`, `dispersion`, `zero`, and `one`), `par` (named
parameter vector with prefixes `""`, `"(phi)_"`, `"(zero)_"`, and
`"(one)_"`), `aliased`, `standard_errors`, `vcov` (block-diagonal
covariance matrix over estimable parameters), `fitted.values` (overall
expected value \\\hat\pi_1 + (1 - \hat\pi_0 - \hat\pi_1)\hat\mu\\), `mu`
(conditional interior mean), `dispersion.values` (conditional interior
dispersion), `pi0`, `pi1`, `linear.predictors`, `residuals` (\\y - \hat
E\[Y\]\\), `logLik`, `logLik_components`, `AIC`, `BIC`, `nobs`
(observations with positive weight), `df`, `df.residual`, `n_boundary`
(positive-weight counts of zeros, interior values and ones),
`n_separated`, `has_zero`, `has_one`, `type`, `convergence`, `message`,
`iterations`, `n_saturated`, `prior.weights`, `offset`, `terms`,
`design`, `n_threads`, `na.action`, and optionally `model`, `x`, and
`y`.

## Details

The joint log-likelihood factorizes cleanly into two
parameter-orthogonal pieces:

1.  An interior simplex log-likelihood over observations with \\y_i \in
    (0, 1)\\, maximized via
    [`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md)
    (supporting both `"ML"` and `"REML"`, all mean and dispersion links,
    offsets, and weights).

2.  A boundary discrete-choice log-likelihood over all \\n\\
    observations, maximized by damped Newton–Raphson in C++:

    - When only exact zeros occur (`has_zero = TRUE, has_one = FALSE`),
      a binary logistic regression models \\\mathrm{logit}(\pi_0)\\.

    - When only exact ones occur (`has_zero = FALSE, has_one = TRUE`), a
      binary logistic regression models \\\mathrm{logit}(\pi_1)\\.

    - When both occur, a three-category multinomial logistic regression
      with the interior \\(0, 1)\\ as reference category
      (baseline-category logits) guarantees \\\pi_0 + \pi_1 \< 1\\:
      \$\$\eta\_{0,i} = \log\frac{\pi\_{0,i}}{\pi\_{int,i}}, \quad
      \eta\_{1,i} = \log\frac{\pi\_{1,i}}{\pi\_{int,i}}, \quad
      \pi\_{int,i} = 1 - \pi\_{0,i} - \pi\_{1,i},\$\$ \$\$\pi\_{0,i} =
      \frac{e^{\eta\_{0,i}}}{1 + e^{\eta\_{0,i}} + e^{\eta\_{1,i}}},
      \quad \pi\_{1,i} = \frac{e^{\eta\_{1,i}}}{1 + e^{\eta\_{0,i}} +
      e^{\eta\_{1,i}}}.\$\$

    - When neither zeros nor ones occur in the response, a warning is
      issued and the interior simplex model is fitted alone.

In every case the boundary coefficients are on the scale
\\\log(\pi_0/\pi\_{int})\\ or \\\log(\pi_1/\pi\_{int})\\, so
\\e^{\alpha}\\ is the ratio of the probability of that boundary value to
the probability of an interior value; it is an odds ratio of \\\pi_0\\
or \\\pi_1\\ itself only with one boundary class. This is the
parameterization of the `BEINF` family of gamlss (log links for its
\\\nu\\ and \\\tau\\). It differs from that of Ospina and Ferrari
(2010), who model \\P(Y \in \\0, 1\\)\\ and \\P(Y = 1 \mid Y \in \\0,
1\\)\\, so boundary coefficients of the two are not comparable.

Because the interior parameters \\(\beta, \gamma)\\ and the boundary
parameters \\(\alpha_0, \alpha_1)\\ are variation-independent, the joint
log-likelihood is the sum of the two submodel log-likelihoods and the
joint information matrix is block diagonal. With `type = "ML"` the two
submodel fits together are the joint maximum likelihood estimator. With
`type = "REML"` the interior submodel is fitted by REML and the boundary
submodel by maximum likelihood, so the combined estimate is not a joint
maximum likelihood estimate.

The right-hand-side parts have fixed meanings: part 1 is the mean, part
2 the dispersion, part 3 \\P(Y = 0)\\ and part 4 \\P(Y = 1)\\. An
omitted boundary part is an intercept-only submodel (`~ 1`) when that
class occurs. For a class that does not occur, only the placeholder `1`
is accepted, and any other part is an error; write `y ~ x | z | 1 | w`
for one-inflated data. A class occurs when some observation in it has
positive prior weight.

A boundary submodel is (quasi-)separated when its covariates predict a
class perfectly for some observations; its estimates then do not exist.
A warning is issued when a fitted \\\pi_0\\ or \\\pi_1\\ is within
\\10^{-8}\\ of 0 or 1 while the standard error of its linear predictor
exceeds the absolute value of that predictor; the number of such
observations is stored in `n_separated`. The check is numerical: an
extreme but finite estimate with a large standard error can also trigger
it.

The interior submodel follows the convergence rule of
[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md).
The boundary submodel follows the same rule with a tolerance of at most
\\10^{-10}\\ and its positive weights scaled to mean one, so its
convergence does not depend on the scale of the weights. Both submodels
are fitted with covariates scaled to unit root mean square and reported
in the original units.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

Ospina, R. and Ferrari, S. L. P. (2010). Inflated beta distributions.
*Statistical Papers*, **51**(1), 111–126.
[doi:10.1007/s00362-008-0125-4](https://doi.org/10.1007/s00362-008-0125-4)

Ospina, R. and Ferrari, S. L. P. (2012). A general class of zero-or-one
inflated beta regression models. *Computational Statistics & Data
Analysis*, **56**(6), 1609–1623.
[doi:10.1016/j.csda.2011.10.005](https://doi.org/10.1016/j.csda.2011.10.005)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`summary.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md),
[`predict.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/predict.simplex_zois.md),
[`residuals.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/residuals.simplex_zois.md),
[`simulate.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/simulate.simplex_zois.md),
[`plot.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_zois.md)

## Examples

``` r
set.seed(42)
n <- 300
dat <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
phi <- exp(-0.3 + 0.3 * dat$z1)
eta0 <- -1.8 - 0.5 * dat$x1
eta1 <- -2.0 + 0.4 * dat$x1
denom <- 1 + exp(eta0) + exp(eta1)
pi0 <- exp(eta0) / denom
pi1 <- exp(eta1) / denom
u <- runif(n)
dat$y <- ifelse(u < pi0, 0, ifelse(u > 1 - pi1, 1, rsimplex(n, mu, phi)))

fit <- fastsimplexzois(y ~ x1 | z1 | x1 | x1, data = dat, n_threads = 1L)
summary(fit)
#> 
#> Call:
#> fastsimplexzois(formula = y ~ x1 | z1 | x1 | x1, data = dat, 
#>     n_threads = 1L)
#> 
#> Zero-one-inflated simplex regression (ML)
#> Boundary counts: zero = 38, interior = 235, one = 27 (total = 300)
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.17843    0.02509   7.112 1.14e-12 ***
#> x1           0.54827    0.02576  21.287  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.31457    0.09234  -3.407 0.000658 ***
#> z1           0.30835    0.08952   3.444 0.000572 ***
#> 
#> Coefficients (zero-inflation model, log(pi0/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.9709     0.1963  -10.04  < 2e-16 ***
#> x1           -0.5870     0.1869   -3.14  0.00169 ** 
#> 
#> Coefficients (one-inflation model, log(pi1/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -2.2228     0.2139  -10.39   <2e-16 ***
#> x1            0.3374     0.2149    1.57    0.116    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood:37.68 (interior:231.5, boundary:-193.8)
#> AIC: -59.36 | BIC: -29.73 | df: 8 
#> Convergence: 0 - Converged. 
head(predict(fit, type = "all"))
#>    response        mu       phi        pi0        pi1
#> 1 0.7203183 0.7170940 0.7290601 0.05047848 0.13934690
#> 2 0.4337517 0.4672534 0.9229778 0.15120907 0.06973533
#> 3 0.5795096 0.5932766 0.7389306 0.09115919 0.09912286
#> 4 0.6198251 0.6284131 0.9158420 0.07811474 0.10899276
#> 5 0.5857552 0.5987076 0.6978578 0.08905436 0.10058777
#> 6 0.5064886 0.5300261 0.7171831 0.11836562 0.08340768
```
