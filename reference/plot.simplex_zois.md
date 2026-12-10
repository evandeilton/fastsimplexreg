# Diagnostic Plots for a Zero/One-Inflated Simplex Fit

Produces model-diagnostic plots for a fitted `"simplex_zois"` object
using ggplot2. Up to five panels are available:

1.  Residuals against the overall fitted response \\\hat E\[Y\] =
    \hat\pi_1 + (1 - \hat\pi_0 - \hat\pi_1)\hat\mu\\.

2.  Normal quantile-quantile plot of the residuals, with a reference
    line through the first and third quartiles.

3.  Scale-location plot (\\\sqrt{\|\text{residual}\|}\\ against \\\hat
    E\[Y\]\\).

4.  Observed response against the overall fitted response, with the
    identity line.

5.  Boundary calibration comparing observed proportions and average
    predicted probabilities across the active support components
    (`Zero`, `Interior`, `One`).

## Usage

``` r
# S3 method for class 'simplex_zois'
plot(
  x,
  which = 1:5,
  type = c("quantile", "response"),
  smooth = TRUE,
  seed = NULL,
  ...
)
```

## Arguments

- x:

  A fitted `"simplex_zois"` object.

- which:

  Non-empty integer vector selecting panels, a subset of `1:5`.

- type:

  Residual type used in panels 1–3: `"quantile"` (default) or
  `"response"`. See
  [`residuals.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/residuals.simplex_zois.md).

- smooth:

  Logical; if `TRUE` (default) adds a LOESS smoother to panels 1 and 3
  when there are enough observations and distinct fitted values.

- seed:

  Optional RNG seed used when `type = "quantile"`, restoring
  `.Random.seed` on exit.

- ...:

  Additional arguments, currently ignored.

## Value

Invisibly, a single `ggplot` object (one panel), a combined patchwork
object (multiple panels when patchwork is installed), or a named list of
`ggplot` objects.

## Details

By default, `type = "quantile"` uses randomized quantile residuals (Dunn
and Smyth, 1996), which follow an exact standard normal distribution
under a correctly specified zero/one-inflated simplex model. Supply
`seed` to obtain reproducible panels without altering the caller's RNG
state. When boundary observations (`0` or `1`) are present, points in
panels 1, 3, and 4 are colored by support component while the optional
LOESS smoother is fitted across all observations.

Each panel is a self-contained `ggplot` object. Only the panels
requested in `which` are constructed. When multiple panels are requested
they are combined with patchwork if installed; otherwise they are drawn
sequentially.

## References

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`residuals.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/residuals.simplex_zois.md),
[`plot.simplex_fast()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_fast.md)

## Examples

``` r
set.seed(42)
n <- 200
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot(fit, which = c(2, 5), seed = 1L)
}

```
