# Print a Zero/One-Inflated Simplex Fit

Compactly prints a fitted `"simplex_zois"` object: model type, formula,
links, boundary observation counts, joint log-likelihood, AIC, BIC,
convergence status, and component coefficient vectors. The boundary
coefficients are on the scale \\\log(\pi_0/\pi\_{int})\\ or
\\\log(\pi_1/\pi\_{int})\\, with \\\pi\_{int} = 1 - \pi_0 - \pi_1\\.

## Usage

``` r
# S3 method for class 'simplex_zois'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `"simplex_zois"`.

- digits:

  Integer; number of significant digits to display.

- ...:

  Additional arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`summary.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_zois.md)

## Examples

``` r
set.seed(42)
n <- 120
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
print(fit)
#> 
#> Zero-one-inflated simplex regression (ML)
#> Formula: y ~ x1 | 1 | 1 | 1
#> Mean link: logit | Dispersion link: log 
#> Observations:120 (zero:18, interior:86, one:16)
#> Log-likelihood: -0.9658 | AIC: 11.93 | BIC: 25.87 
#> Convergence: 0 - Converged. 
#> 
#> Mean coefficients [logit link]:
#> (Intercept)          x1 
#>      0.1190      0.6105 
#> 
#> Dispersion coefficients [log link]:
#> (Intercept) 
#>     -0.4386 
#> 
#> Zero-inflation coefficients [log(pi0/pi_int), baseline-category logit]:
#> (Intercept) 
#>      -1.564 
#> 
#> One-inflation coefficients [log(pi1/pi_int), baseline-category logit]:
#> (Intercept) 
#>     -1.6818 
```
