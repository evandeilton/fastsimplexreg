# Internal mean-link registry. Integer identifiers avoid string matching inside
# the C++ hot path and are shared, verbatim, across the R/C++ boundary:
# logit = 1, probit = 2, cloglog = 3, neglog = 4 (loglog = 4), cauchit = 5.
.simplex_links <- c(logit = 1L, probit = 2L, cloglog = 3L, neglog = 4L,
                    loglog = 4L, cauchit = 5L)

# Internal helper: validate a mean-link name and return its name and integer id.
.normalize_simplex_link <- function(link) {
  link <- match.arg(link, names(.simplex_links))
  list(name = link, id = unname(.simplex_links[[link]]))
}

# Internal dispersion-link registry shared across the R/C++ boundary:
# log = 1, sqrt = 2, identity = 3.
.simplex_disp_links <- c(log = 1L, sqrt = 2L, identity = 3L)

# Internal helper: validate a dispersion-link name and return its name and id.
.normalize_disp_link <- function(link.phi) {
  link.phi <- match.arg(link.phi, names(.simplex_disp_links))
  list(name = link.phi, id = unname(.simplex_disp_links[[link.phi]]))
}

# Internal helper: evaluate the inverse dispersion link phi = h^{-1}(eta_phi).
.simplex_disp_inv <- function(eta_phi, link.phi) {
  switch(
    link.phi,
    log = exp(eta_phi),
    sqrt = eta_phi^2,
    identity = eta_phi,
    stop("Unsupported dispersion link.", call. = FALSE)
  )
}


#' @title Simplex Mean Link Functions and Their Inverses
#'
#' @description
#' Computes the inverse mean link \eqn{\mu = g^{-1}(\eta)} via
#' `simplex_linkinv()` and the forward mean link \eqn{\eta = g(\mu)} via
#' `simplex_linkfun()`, using the same C++ backend employed when fitting a model
#' with [fastsimplexreg()] or [fastsimplexregmixed()]. Five distinct links are
#' supported (with `"loglog"` accepted as an alias for `"neglog"`):
#' \describe{
#'   \item{`logit`}{\eqn{g^{-1}(\eta) = 1 / (1 + e^{-\eta})},
#'     \eqn{g(\mu) = \log\{\mu / (1 - \mu)\}}.}
#'   \item{`probit`}{\eqn{g^{-1}(\eta) = \Phi(\eta)},
#'     \eqn{g(\mu) = \Phi^{-1}(\mu)}.}
#'   \item{`cloglog`}{\eqn{g^{-1}(\eta) = 1 - \exp(-\exp(\eta))},
#'     \eqn{g(\mu) = \log\{-\log(1 - \mu)\}}.}
#'   \item{`neglog`, `loglog`}{\eqn{g^{-1}(\eta) = \exp(-\exp(-\eta))},
#'     \eqn{g(\mu) = -\log\{-\log(\mu)\}}, following the definition in
#'     Zhang et al. (2016).}
#'   \item{`cauchit`}{\eqn{g^{-1}(\eta) = \frac{1}{2} + \frac{1}{\pi}\arctan(\eta)},
#'     \eqn{g(\mu) = \tan\{\pi(\mu - \frac{1}{2})\}}.}
#' }
#'
#' @param eta Numeric vector; the linear predictor for the mean.
#' @param mu Numeric vector; means strictly inside \eqn{(0, 1)}.
#' @param link Character string selecting the mean link. One of `"logit"`,
#'   `"probit"`, `"cloglog"`, `"neglog"`, `"loglog"` or `"cauchit"`.
#' @param n_threads Integer number of OpenMP threads. Use `0L` to request all
#'   threads available to the backend. Defaults to `1L` (serial).
#'
#' @return For `simplex_linkinv()`, a numeric vector of means in \eqn{(0, 1)}
#'   of the same length as `eta`. For `simplex_linkfun()`, a numeric vector of
#'   linear predictors of the same length as `mu`.
#'
#' @references
#' Zhang, P., Qiu, Z. and Shi, C. (2016).
#' simplexreg: An R Package for Regression Analysis of Proportional Data Using
#' the Simplex Distribution.
#' *Journal of Statistical Software*, **71**(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' @seealso [fastsimplexreg()], [fastsimplexregmixed()]
#'
#' @examples
#' eta <- seq(-3, 3, length.out = 7)
#' mu <- simplex_linkinv(eta, link = "logit")
#' mu
#' simplex_linkfun(mu, link = "logit")
#'
#' simplex_linkinv(eta, link = "probit")
#' simplex_linkinv(eta, link = "cloglog")
#' simplex_linkinv(eta, link = "neglog")
#' simplex_linkinv(eta, link = "cauchit")
#'
#' @rdname simplex_linkinv
#' @export
simplex_linkinv <- function(
    eta,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    n_threads = 1L) {
  link_spec <- .normalize_simplex_link(link)
  n_threads <- .simplex_check_threads(n_threads)
  simplex_linkinv_cpp(.as_double_fast(eta), mean_link = link_spec$id,
                      n_threads = n_threads)
}


#' @rdname simplex_linkinv
#' @export
simplex_linkfun <- function(
    mu,
    link = c("logit", "probit", "cloglog", "neglog", "loglog", "cauchit"),
    n_threads = 1L) {
  link_spec <- .normalize_simplex_link(link)
  n_threads <- .simplex_check_threads(n_threads)
  simplex_linkfun_cpp(.as_double_fast(mu), mean_link = link_spec$id,
                      n_threads = n_threads)
}
