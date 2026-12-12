# Print a Simplex GEE Fit

Compactly displays a fitted `"simplex_gee"` object, including the
formula, links, working correlation structure and parameter, cluster and
observation counts, QIC/QICu, convergence status, and estimated
coefficients.

## Usage

``` r
# S3 method for class 'simplex_gee'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `"simplex_gee"`.

- digits:

  Integer; number of significant digits to display.

- ...:

  Additional arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`summary.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/summary.simplex_gee.md)

## Examples

``` r
set.seed(1)
dat <- data.frame(
  subject = factor(rep(seq_len(20), each = 4)),
  visit = rep(seq_len(4), times = 20),
  x1 = rnorm(80)
)
dat$y <- rsimplex(80, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                      corr = "AR1", n_threads = 1L)
print(fit)
#> 
#> Fast simplex GEE regression with variable dispersion
#> Formula: y ~ x1
#> Mean link: logit | Dispersion link: log 
#> Working correlation: AR1 | alpha: 0.0005638 
#> Observations: 80 | Groups: 20 
#> QIC: -100.1 | QICu: -100.7 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied. 
#> 
#> Mean coefficients [logit link]:
#> (Intercept)          x1 
#>      0.0009      0.5738 
#> 
#> Dispersion coefficients [log link]:
#> (Intercept) 
#>      0.4663 
```
