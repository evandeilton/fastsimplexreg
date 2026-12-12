# Summarize a Simplex Mixed-Model Fit

Produces a summary of a fitted `"simplex_fast_mixed"` object, including
coefficient tables with standard errors, Wald z-statistics and p-values
for the fixed-effect mean and dispersion submodels, together with the
estimated random-effect covariance.

## Usage

``` r
# S3 method for class 'simplex_fast_mixed'
summary(object, ...)

# S3 method for class 'summary.simplex_fast_mixed'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  A fitted `"simplex_fast_mixed"` object.

- ...:

  Additional arguments, currently ignored.

- x:

  A `"summary.simplex_fast_mixed"` object.

- digits:

  Number of significant digits.

## Value

An object of class `"summary.simplex_fast_mixed"`, containing the
fixed-effect coefficient tables (`mean` and `dispersion`), the
random-effect variance-covariance summary (`varcorr`), quantile
residuals, fit statistics (`logLik`, `AIC`, `BIC` and
`pseudo.r.squared`, the squared correlation between \\g(y)\\ and the
conditional linear predictor \\\hat\eta\_\mu\\ following Ferrari and
Cribari-Neto, 2004), the `estimation_type` and, for REML fits,
`reml_logLik`, and optimizer diagnostics. The `print` method returns its
argument invisibly.

## See also

[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md)

## Examples

``` r
set.seed(1)
J <- 40; nj <- 8; n <- J * nj
dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
b <- rnorm(J, 0, 0.7)[dat$g]
dat$y <- rsimplex(n, simplex_linkinv(0.3 - 0.6 * dat$x1 + b, "logit"), 1)
fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                           nAGQ = 7, n_threads = 1)
summary(fit)
#> 
#> Call:
#> fastsimplexregmixed(formula = y ~ x1, data = dat, random = ~1 | 
#>     g, nAGQ = 7, n_threads = 1)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.41946 -0.62368 -0.03485  0.56483  2.59886 
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.34108    0.12103   2.818  0.00483 ** 
#> x1          -0.57257    0.02609 -21.948  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)
#> (Intercept)  0.11073    0.08458   1.309     0.19
#> 
#> Random effects:
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.5617   0.7495
#> 
#> Log-likelihood: 269.9 | AIC: -531.7 | BIC: -516.7 
#> Pseudo R-squared: 0.8358 | Observations: 320 | Groups: 40 | nAGQ: 7 | Iterations: 17 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 5.58e-09, Newton decrement = 8.66e-19). 
```
