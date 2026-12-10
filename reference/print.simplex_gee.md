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
