# Simulate Responses from a Zero/One-Inflated Simplex Fit

Simulates response vectors in \\\[0, 1\]\\ from a fitted
`"simplex_zois"` model by drawing boundary indicators from \\(\hat\pi_0,
1 - \hat\pi_0 - \hat\pi_1, \hat\pi_1)\\ and interior responses from
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md).

## Usage

``` r
# S3 method for class 'simplex_zois'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  An object of class `"simplex_zois"`.

- nsim:

  Positive integer number of simulated response vectors.

- seed:

  Optional RNG seed handled as in
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html),
  restoring `.Random.seed` on exit.

- ...:

  Additional arguments, currently ignored.

## Value

A `data.frame` with `nsim` columns (`sim_1`, `sim_2`, ...), each of the
length of `fitted(object)`, with the `"seed"` attribute attached.
Observations with zero weight are simulated too, and rows dropped by
[`stats::na.exclude()`](https://rdrr.io/r/stats/na.fail.html) are `NA`.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)

## Examples

``` r
set.seed(42)
n <- 120
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
sims <- simulate(fit, nsim = 2, seed = 1L)
head(sims)
#>       sim_1     sim_2
#> 1 0.5622156 0.7690104
#> 2 0.4410345 0.0000000
#> 3 0.5661027 0.7437957
#> 4 1.0000000 0.6108578
#> 5 0.6522667 0.0000000
#> 6 1.0000000 0.7412950
```
