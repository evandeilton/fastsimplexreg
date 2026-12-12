# Residuals for a Zero/One-Inflated Simplex Fit

Computes response residuals (\\y_i - \hat E\[Y_i\]\\) or Dunn and Smyth
(1996) randomized quantile residuals for the mixed discrete-continuous
ZOIS distribution.

## Usage

``` r
# S3 method for class 'simplex_zois'
residuals(object, type = c("quantile", "response"), seed = NULL, ...)
```

## Arguments

- object:

  An object of class `"simplex_zois"`.

- type:

  Residual type: `"quantile"` (default) or `"response"`.

- seed:

  Optional RNG seed for the randomization of quantile residuals at the
  boundary observations, restoring `.Random.seed` on exit.

- ...:

  Additional arguments, currently ignored.

## Value

A numeric vector of residuals (respecting
[`na.exclude()`](https://rdrr.io/r/stats/na.fail.html)).

## Details

For `type = "quantile"`, the probability integral transform is
randomized on the point masses at \\0\\ and \\1\\:

- If \\y_i = 0\\, \\u_i \sim \mathrm{Uniform}(0, \hat\pi\_{0,i})\\.

- If \\y_i \in (0, 1)\\, \\u_i = \hat\pi\_{0,i} + (1 - \hat\pi\_{0,i} -
  \hat\pi\_{1,i}) F\_{\mathrm{simplex}}(y_i; \hat\mu_i, \hat\phi_i)\\.

- If \\y_i = 1\\, \\u_i \sim \mathrm{Uniform}(1 - \hat\pi\_{1,i}, 1)\\.

The quantile residual is then \\\Phi^{-1}(u_i)\\.

Given the true parameters, quantile residuals of a correctly specified
model are independent standard normal variables; evaluated at the
estimates they are approximately so. They use the fitted law only, so
prior weights do not enter them.

## References

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236–244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

## See also

[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`plot.simplex_zois()`](https://evandeilton.github.io/fastsimplexreg/reference/plot.simplex_zois.md)

## Examples

``` r
set.seed(42)
n <- 120
dat <- data.frame(x1 = rnorm(n))
y0 <- rsimplex(n, simplex_linkinv(0.2 + 0.6 * dat$x1, "logit"), 0.8)
u <- runif(n)
dat$y <- ifelse(u < 0.12, 0, ifelse(u > 0.90, 1, y0))
fit <- fastsimplexzois(y ~ x1 | 1 | 1 | 1, data = dat, n_threads = 1L)
head(residuals(fit, seed = 1L))
#>          1          2          3          4          5          6 
#> -0.8537001  1.3873865  1.8856069 -0.6058488  0.2183749 -0.8107776 
head(residuals(fit, type = "response"))
#>           1           2           3           4           5           6 
#> -0.04134212  0.54861674  0.44788003 -0.04161855  0.06326532 -0.12278224 
```
