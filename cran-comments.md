## Test environments

* local Linux (Ubuntu 26.04, GCC 15.2.0), R 4.6.1
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Notes

* The package compiles C++17 source via 'Rcpp' and 'RcppArmadillo' and uses
  'OpenMP' when available; every OpenMP use is guarded with `#ifdef _OPENMP`,
  and no R C API or RNG calls run inside OpenMP regions.
* Examples, vignettes, and unit tests default to `n_threads = 1` (with at most
  2 to 4 threads in dedicated thread-invariance tests) and modest sample sizes
  so check times remain short (~15 s for the test suite).
* The installed size (~15 Mb, mostly `libs/`) is the usual footprint of a
  compiled 'RcppArmadillo' package; R >= 4.5 reports it as INFO rather than a
  NOTE.

## Downstream dependencies

There are currently no downstream dependencies.
