# Summarize a Simplex GEE Fit

Produces a summary of a fitted `"simplex_gee"` object, including
coefficient tables with either cluster-robust (Liang–Zeger sandwich) or
model-based (naive) standard errors, Wald z-statistics, p-values,
working correlation estimates, and Pan (2001) QIC/QICu statistics.

## Usage

``` r
# S3 method for class 'simplex_gee'
summary(object, type = c("robust", "naive"), ...)

# S3 method for class 'summary.simplex_gee'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  An object of class `"simplex_gee"`.

- type:

  Character string selecting standard errors for the summary tables:
  `"robust"` (default) or `"naive"`.

- ...:

  Additional arguments, currently ignored.

- x:

  An object of class `"summary.simplex_gee"`.

- digits:

  Integer; number of significant digits to display.

## Value

An object of class `"summary.simplex_gee"`, containing coefficient
tables (`mean` and `dispersion`), quantile residuals, working
correlation metadata (`corr`, `alpha`, `acf`), fit criteria (`QIC`,
`QICu`, `pseudo.r.squared`, `deviance`), cluster/observation counts, and
convergence diagnostics. The `print` method returns `x` invisibly.

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`print.simplex_gee()`](https://evandeilton.github.io/fastsimplexreg/reference/print.simplex_gee.md)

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
summary(fit)
#> 
#> Call:
#> fastsimplexgee(formula = y ~ x1, id = subject, time = visit, 
#>     data = dat, corr = "AR1", n_threads = 1L)
#> 
#> Quantile residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.70699 -0.64822 -0.07359  0.67723  2.62789 
#> 
#> Coefficients (mean model with logit link; robust sandwich SEs):
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) 0.0008888  0.0613714   0.014    0.988    
#> x1          0.5737966  0.0849395   6.755 1.42e-11 ***
#> 
#> Coefficients (dispersion model with log link; robust sandwich SEs):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.4663     0.1363   3.421 0.000623 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Working correlation: AR1 | alpha: 0.0005638 
#> QIC: -100.1 | QICu: -100.7 | Pseudo R-squared: 0.4869 
#> Groups: 20 | Observations: 80 | Iterations: 5 
#> Convergence: 0 - Converged: parameter and correlation tolerances satisfied. 
```
