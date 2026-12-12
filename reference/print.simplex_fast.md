# Print a Simplex Regression Fit

Compactly prints a fitted `"simplex_fast"` object: the formula, links,
number of observations, fit statistics and the mean and dispersion
coefficients. For REML fits, the printed log-likelihood, AIC and BIC are
evaluated at the REML estimates, and the maximized restricted
log-likelihood is printed as the REML log-likelihood.

## Usage

``` r
# S3 method for class 'simplex_fast'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `"simplex_fast"`.

- digits:

  Integer; the number of significant digits to display.

- ...:

  Additional arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`summary.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_fast.md)

## Examples

``` r
set.seed(3)
dat <- data.frame(x1 = rnorm(200))
dat$y <- rsimplex(200, simplex_linkinv(0.3 + 0.5 * dat$x1, "logit"), 1)
fit <- fastsimplexreg(y ~ x1, data = dat, n_threads = 1L)
print(fit)
#> 
#> Fast simplex regression with variable dispersion
#> Formula: y ~ x1
#> Mean link: logit | Dispersion link: log 
#> Observations: 200 
#> Log-likelihood: 179.6 
#> AIC: -353.2 
#> BIC: -343.3 
#> Convergence: 0 - Converged: Newton decrement <= grad_tol (max |gradient| = 9.49e-11, Newton decrement = 1.48e-23). 
#> 
#> Mean coefficients [logit link]:
#> (Intercept)          x1 
#>      0.2656      0.5142 
#> 
#> Dispersion coefficients [log link]:
#> (Intercept) 
#>     -0.0753 
```
