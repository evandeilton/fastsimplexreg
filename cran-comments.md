## Test environments

* local Linux (Ubuntu 26.04, GCC 15.2.0), R 4.6.1
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)

## Purpose of this version

This version corrects wrong estimates in 0.3.1: restricted maximum likelihood
fits, mixed models with few or with more than about 60 quadrature points, and
the working correlation of the GEE fits. NEWS.md lists every change.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* The words flagged as possibly misspelled in DESCRIPTION (`Barndorff`,
  `Jorgensen`, `AGHQ`) are author surnames (Barndorff-Nielsen and Jorgensen,
  1991) and the standard abbreviation for adaptive Gauss-Hermite quadrature.

## Notes

* The package compiles C++17 source via 'Rcpp' and 'RcppArmadillo' and uses
  'OpenMP' when available; every OpenMP use is guarded with `#ifdef _OPENMP`,
  and no R C API or RNG calls run inside OpenMP regions.
* Examples, vignettes, and unit tests default to `n_threads = 1` (with at most
  2 threads in dedicated thread-invariance tests) and modest sample sizes
  (about 45 s for the test suite on Linux with a single-threaded BLAS).
* Checked locally with `_R_CHECK_DEPENDS_ONLY_=true` as well; all `Suggests`
  packages are used conditionally.
* The installed size (~16 Mb on Linux, mostly `libs/`) is the usual footprint
  of a compiled 'RcppArmadillo' package; R >= 4.5 reports it as INFO rather
  than a NOTE.

## Downstream dependencies

There are currently no downstream dependencies.
