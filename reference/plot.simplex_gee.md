# Diagnostic Plots for a Simplex GEE Fit

Produces diagnostic plots for a fitted `"simplex_gee"` object using
ggplot2. Panels 1–4 match
[`plot.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md)
using marginal residuals; Panel 5 displays the mean product of the
standardized score residuals (`x$acf`, with the pair weights of
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md))
by lag with the fitted working correlation overlaid. Lags are visit
positions for `"Ind"` and `"Exc"`, time units for `"AR1"`, and bins of
time gaps for `"CAR1"`, whose working curve is
\\\alpha^{\mathrm{gap}}\\. The dashed marks are \\\pm 1.96/\sqrt{n_k}\\,
with \\n_k\\ the number of pairs at lag \\k\\ (the effective number
\\(\sum w\_{jk})^2/\sum w\_{jk}^2\\ under prior weights); they ignore
the dependence among pairs of the same cluster.

## Usage

``` r
# S3 method for class 'simplex_gee'
plot(
  x,
  which = 1:5,
  type = c("quantile", "deviance", "pearson", "response", "stdPerr", "stdscor", "adjvar"),
  smooth = TRUE,
  ...
)
```

## Arguments

- x:

  A fitted `"simplex_gee"` object.

- which:

  Non-empty integer vector selecting panels, a subset of `1:5`.

- type:

  Type of residual used in panels 1–3: `"quantile"` (default),
  `"deviance"`, `"pearson"`, `"response"`, `"stdPerr"`, `"stdscor"`, or
  `"adjvar"`.

- smooth:

  Logical; if `TRUE` (default) adds a LOESS smoother to panels 1 and 3
  when feasible.

- ...:

  Additional arguments, currently ignored.

## Value

Invisibly, a single `ggplot` object (one panel), a combined patchwork
object (multiple panels when patchwork is installed), or a named list of
`ggplot` objects.

## See also

[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`plot.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md)

## Examples

``` r
set.seed(1)
M <- 30; ni <- 5; N <- M * ni
dat <- data.frame(
  subject = factor(rep(seq_len(M), each = ni)),
  visit = rep(seq_len(ni), times = M),
  x1 = rnorm(N)
)
dat$y <- rsimplex(N, simplex_linkinv(0.1 + 0.5 * dat$x1, "logit"), 1.5)
fit <- fastsimplexgee(y ~ x1, id = subject, time = visit, data = dat,
                      corr = "AR1", n_threads = 1L)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot(fit, which = c(1, 5))
}

```
