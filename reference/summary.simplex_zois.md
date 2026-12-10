# Summarize a Zero/One-Inflated Simplex Fit

Produces a summary of a fitted `"simplex_zois"` object, including Wald
coefficient tables for the interior mean and dispersion submodels and
any active zero- and/or one-inflation logit submodels, boundary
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
