# Print a Zero/One-Inflated Simplex Fit

Compactly prints a fitted `"simplex_zois"` object: model type, formula,
links, boundary observation counts, joint log-likelihood, AIC, BIC,
convergence status, and component coefficient vectors.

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
