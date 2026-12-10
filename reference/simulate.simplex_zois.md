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

A `data.frame` with `nsim` columns (`sim_1`, `sim_2`, ...), each of
length `nobs(object)`, with the `"seed"` attribute attached.

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md)
