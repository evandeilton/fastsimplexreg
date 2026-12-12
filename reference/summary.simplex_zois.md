# Summarize a Zero/One-Inflated Simplex Fit

Produces a summary of a fitted `"simplex_zois"` object, including Wald
coefficient tables for the interior mean and dispersion submodels and
any active zero- and/or one-inflation submodels (on the scales
\\\log(\pi_0/\pi\_{int})\\ and \\\log(\pi_1/\pi\_{int})\\), boundary
observation counts, joint and component log-likelihoods, AIC, BIC, and
convergence diagnostics.

## Usage

``` r
# S3 method for class 'simplex_zois'
summary(object, ...)

# S3 method for class 'summary.simplex_zois'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  An object of class `"simplex_zois"`.

- ...:

  Additional arguments, currently ignored.

- x:

  An object of class `"summary.simplex_zois"`.

- digits:

  Integer; number of significant digits to display.

## Value

An object of class `"summary.simplex_zois"`. The `print` method returns
`x` invisibly.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`print.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_zois.md)

## Examples

``` r
set.seed(42)
n <- 120
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
summary(fit)
#> 
#> Call:
#> fastsimplexzois(formula = y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
#> 
#> Zero-one-inflated simplex regression (ML)
#> Boundary counts: zero = 18, interior = 86, one = 16 (total = 120)
#> 
#> Coefficients (mean model with logit link):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.11897    0.03964   3.001  0.00269 ** 
#> x1           0.61053    0.03545  17.220  < 2e-16 ***
#> 
#> Coefficients (dispersion model with log link):
#>             Estimate Std. Error z value Pr(>|z|)   
#> (Intercept)  -0.4386     0.1525  -2.876  0.00403 **
#> 
#> Coefficients (zero-inflation model, log(pi0/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.5640     0.2592  -6.034  1.6e-09 ***
#> 
#> Coefficients (one-inflation model, log(pi1/pi_int), baseline-category logit):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -1.6818     0.2723  -6.177 6.54e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood:-0.9658 (interior:94.07, boundary:-95.04)
#> AIC: 11.93 | BIC: 25.87 | df: 5 
#> Convergence: 0 - Converged. 
```
