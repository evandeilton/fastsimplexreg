# fastsimplexreg: Fast Simplex Regression with Variable Dispersion

High-performance estimation of simplex regression models for continuous
proportions on \\(0, 1)\\ and \\\[0, 1\]\\. Separate submodels for the
mean and dispersion are specified through a multi-part
[Formula::Formula](https://rdrr.io/pkg/Formula/man/Formula.html)
interface (`y ~ x1 + x2 | z1 + z2`), with five mean links (`logit`,
`probit`, `cloglog`, `neglog`/`loglog`, `cauchit`) and three dispersion
links (`log`, `sqrt`, `identity`). Supports fixed-effects regression via
maximum likelihood (ML) or Cox–Reid restricted maximum likelihood
(REML), two-level mixed-effects models integrated by adaptive
Gauss–Hermite quadrature (AGHQ), longitudinal score-based generalized
estimating equations (GEE), and zero-, one- and zero-one-inflated
simplex regression models. The numerical hot path – log-likelihood,
analytic score, observed and expected information matrices, native C++
optimizers, distribution functions, prediction, link transformations and
diagnostics – is implemented in C++17 with RcppArmadillo, BLAS/LAPACK
and optional OpenMP parallelism.

## References

Barndorff-Nielsen, O. E. and Jorgensen, B. (1991). Some parametric
models on the simplex. *Journal of Multivariate Analysis*, **39**(1),
106–116.
[doi:10.1016/0047-259X(91)90008-P](https://doi.org/10.1016/0047-259X%2891%2990008-P)

Song, P. X.-K., Qiu, Z. and Tan, M. (2004). Modelling heterogeneous
dispersion in marginal models for longitudinal proportional data.
*Biometrical Journal*, **46**(5), 540–553.
[doi:10.1002/bimj.200110052](https://doi.org/10.1002/bimj.200110052)

Zhang, P., Qiu, Z. and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## See also

[`fastsimplexreg()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexreg.fit()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.md),
[`fastsimplexregmixed()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexregmixed.md),
[`fastsimplexgee()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexgee.md),
[`fastsimplexzois()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexzois.md),
[`fastsimplexreg.control()`](https://evandeilton.github.io/fastsimplexreg/reference/fastsimplexreg.control.md),
[`dsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`rsimplex()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex-distribution.md),
[`simplex_linkinv()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md),
[`simplex_linkfun()`](https://evandeilton.github.io/fastsimplexreg/reference/simplex_linkinv.md)

## Author

**Maintainer**: José Evandeilton Lopes <evandeilton@gmail.com>

Authors:

- José Evandeilton Lopes <evandeilton@gmail.com>
