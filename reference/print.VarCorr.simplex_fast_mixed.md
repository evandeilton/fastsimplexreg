# Print a Simplex Mixed-Model Variance-Covariance Matrix

Prints the random-effect covariance matrix returned by
[`VarCorr.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md),
together with the standard deviations and, for more than one random
effect, the correlation matrix.

## Usage

``` r
# S3 method for class 'VarCorr.simplex_fast_mixed'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `"VarCorr.simplex_fast_mixed"`, as returned by
  [`VarCorr.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md).

- digits:

  Number of significant digits to display.

- ...:

  Additional arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`VarCorr.simplex_fast_mixed()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_fast_mixed-methods.md)

## Examples

``` r
set.seed(1)
J <- 20; nj <- 5; n <- J * nj
dat <- data.frame(g = factor(rep(seq_len(J), each = nj)), x1 = rnorm(n))
b <- rnorm(J, 0, 0.5)[dat$g]
dat$y <- rsimplex(n, simplex_linkinv(0.2 - 0.5 * dat$x1 + b, "logit"), 1)
fit <- fastsimplexregmixed(y ~ x1, random = ~ 1 | g, data = dat,
                           nAGQ = 5, n_threads = 1)
print(VarCorr(fit))
#> Random effects covariance (group: g)
#>             Variance Std.Dev.
#> (Intercept)   0.1463   0.3824
```
