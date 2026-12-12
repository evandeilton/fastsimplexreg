# Summarize a Simplex Regression Fit

Produces a summary of a fitted `"simplex_fast"` object, including
coefficient tables with standard errors, Wald z-statistics and p-values
for both the mean and dispersion submodels.

## Usage

``` r
# S3 method for class 'simplex_fast'
summary(object, ...)

# S3 method for class 'summary.simplex_fast'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  An object of class `"simplex_fast"`.

- ...:

  Additional arguments, currently ignored.

- x:

  An object of class `"summary.simplex_fast"`.

- digits:

  Integer; the number of significant digits to display.

## Value

An object of class `"summary.simplex_fast"`, a list whose main component
`coefficients` is itself a list with the `mean` and `dispersion`
coefficient tables (each with columns `Estimate`, `Std. Error`,
`z value` and `Pr(>|z|)`), together with the quantile residuals, the
links, fit statistics (log-likelihood, AIC, BIC, deviance and
`pseudo.r.squared`, the squared correlation between \\g(y)\\ and
\\\hat\eta\_\mu\\ following Ferrari and Cribari-Neto, 2004) and
optimizer diagnostics. For REML fits, the log-likelihood, AIC and BIC
are evaluated at the REML estimates and the maximized restricted
log-likelihood is reported as `reml_logLik`. The `print` method returns
its argument invisibly.

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`print.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_fast.md)

## Examples

``` r
set.seed(4)
dat <- data.frame(x1 = rnorm(300), z1 = rnorm(300))
mu <- simplex_linkinv(0.2 + 0.6 * dat$x1, "logit")
dat$y <- rsimplex(300, mu, exp(-0.4 + 0.3 * dat$z1))
fit <- fastsimplexreg(y ~ x1 | z1, data = dat, n_threads = 1L)
summary(fit)
#> 
#> Call:
#> fastsimplexreg(formula = y ~ x1 | z1, data = dat, n_threads = 1L)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.69920 -0.69102 -0.00353  0.72410  3.68788 
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.18209    0.02056   8.855   <2e-16 ***
#> x1           0.59522    0.02052  29.008   <2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.45703    0.08174  -5.591 2.26e-08 ***
#> z1           0.22647    0.08609   2.631  0.00852 ** 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: 323.7 | AIC: -639.3 | BIC: -624.5 
#> Deviance: 192.5 | Pseudo R-squared: 0.7072 | Observations: 300 | Iterations: 8 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 9.16e-12, Newton decrement = 1.34e-25). 
```
