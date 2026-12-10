# Fit a Zero/One-Inflated Simplex Regression Model

Fits a zero-inflated, one-inflated, or zero-one-inflated simplex (ZOIS)
regression model for continuous proportions taking values in the closed
interval \\\[0, 1\]\\ (Barndorff-Nielsen and Jorgensen, 1991; Ospina and
Ferrari, 2012). The distribution is a three-component mixture placing
point masses \\\pi_0 = P(Y = 0)\\ at zero and \\\pi_1 = P(Y = 1)\\ at
one, and a continuous \\\mathrm{Simplex}(\mu, \phi)\\ density on the
interior \\(0, 1)\\ with weight \\1 - \pi_0 - \pi_1\\: \$\$E\[Y_i\] =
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
  `data` first and then in the calling environment.

- type:

  Character string selecting `"ML"` (default) or `"REML"` for the
  interior simplex submodel.

- maxit:

  Integer; maximum optimizer iterations for the interior and boundary
  submodels (default `300L`).

- rel_tol:

  Numeric; relative objective tolerance for the interior optimizer.

- grad_tol:

  Numeric; gradient infinity-norm tolerance.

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
E\[Y\]\\), `logLik`, `logLik_components`, `AIC`, `BIC`, `nobs`, `df`,
`df.residual`, `n_boundary`, `has_zero`, `has_one`, `type`,
`convergence`, `message`, `iterations`, `n_saturated`, `prior.weights`,
`offset`, `terms`, `design`, `n_threads`, `na.action`, and optionally
`model`, `x`, and `y`.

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

    - When both exact zeros and ones occur
      (`has_zero = TRUE, has_one = TRUE`), a three-category multinomial
      logistic regression with the interior \\(0, 1)\\ as reference
      category guarantees \\\pi_0 + \pi_1 \< 1\\ identically:
      \$\$\pi\_{0,i} = \frac{e^{\eta\_{0,i}}}{1 + e^{\eta\_{0,i}} +
      e^{\eta\_{1,i}}}, \quad \pi\_{1,i} = \frac{e^{\eta\_{1,i}}}{1 +
      e^{\eta\_{0,i}} + e^{\eta\_{1,i}}}.\$\$

    - When neither zeros nor ones occur in the response, a warning is
      issued and the interior simplex model is fitted alone.

Because the interior parameters \\(\beta, \gamma)\\ and the boundary
parameters \\(\alpha_0, \alpha_1)\\ are variation-independent, the joint
MLE equals the exact combination of the two submodel fits, the joint
log-likelihood is their exact sum, and the joint variance-covariance
matrix is block diagonal.

In a three-part formula `y ~ mu_terms | phi_terms | boundary_terms`,
part 3 models the zero-inflation component when zeros are present; if
the response contains exact ones and no exact zeros, part 3 is
automatically used for the one-inflation component. Any omitted boundary
part defaults to an intercept-only logit submodel (`~ 1`) whenever that
boundary class is observed.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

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
#> Coefficients (zero-inflation model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.9709     0.1963  -10.04  < 2e-16 ***
#> x1           -0.5870     0.1869   -3.14  0.00169 ** 
#> 
#> Coefficients (one-inflation model with logit link):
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
