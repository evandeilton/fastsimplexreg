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
