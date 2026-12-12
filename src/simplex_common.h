// simplex_common.h
// Shared, header-only numeric core for the fastsimplexreg C++ backend.
//
// Everything here is pure numeric (no R API state, no RNG) and is either
// `inline` (functions), `constexpr` (constants) or a template, so the header
// may be included by several translation units without violating the ODR.
// `compileAttributes()` never scans headers, so nothing here becomes an R
// export; the `// [[Rcpp::export]]` wrappers live in the .cpp files.
//
// The fixed-effects backend (simplex_fast.cpp) and the mixed-effects backend
// (simplex_mixed.cpp) both include this file and share the link functions, the
// per-observation simplex kernel, pure C++ tail/quantile math primitives, the
// native BFGS driver and the Gauss-Hermite rule generator.

#ifndef FASTSIMPLEXREG_SIMPLEX_COMMON_H
#define FASTSIMPLEXREG_SIMPLEX_COMMON_H

#include <RcppArmadillo.h>
#include <cmath>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <string>
#include <utility>
#include <vector>
#include <iomanip>
#include <sstream>
#ifdef _OPENMP
  #include <omp.h>
#endif

namespace simplex_fast {

// Mathematical constants (portable C++17, no reliance on non-standard M_PI).
inline constexpr double LOG_2PI = 1.837877066409345483560659472811;
inline constexpr double HALF_LOG_2PI = 0.5 * LOG_2PI;
inline constexpr double LOG_2 = 0.693147180559945309417232121458;
inline constexpr double INV_SQRT_2PI = 0.398942280401432677939946059934;
inline constexpr double INV_SQRT_2 = 0.707106781186547524400844362105;
inline constexpr double SQRT_PI = 1.772453850905516027298167483341;
inline constexpr double PI = 3.141592653589793238462643383279502884;
inline constexpr double INV_PI = 1.0 / PI;

// Numerical floor used to keep probabilities strictly inside (0, 1) on the
// likelihood path, where the score carries 1 / (mu (1 - mu))^3. The reporting
// path (mean_from_eta_exact) clamps only at MU_LOWER / MU_UPPER.
inline constexpr double DEFAULT_EPS = 1e-12;

// Tightest representable IEEE-754 double bounds strictly inside (0, 1):
// 1 - 2^-53 near 1 and the smallest positive normal near 0.
inline constexpr double MU_UPPER = 1.0 - 0.5 * std::numeric_limits<double>::epsilon();
inline constexpr double MU_LOWER = std::numeric_limits<double>::min();

// Resolve the OpenMP thread count, falling back to serial execution when the
// problem size is below `min_work` so thread-fork overhead never dominates.
inline int resolve_threads(const int n_threads, const std::size_t work,
                           const std::size_t min_work) noexcept {
  if (work < min_work) return 1;
#ifdef _OPENMP
  const int t = (n_threads > 0) ? n_threads : omp_get_max_threads();
  return std::max(1, t);
#else
  (void)n_threads;
  return 1;
#endif
}

// Error-free running-sum update (Knuth's TwoSum): s + x == t + e exactly, so
// accumulating the error e in `c` recovers rounding lost by a plain `s += x`.
// The compensated total is s + c. Branch-free and 6 flops.
inline void two_sum_acc(double& s, double& c, const double x) noexcept {
  const double t = s + x;
  const double bv = t - s;
  c += (s - (t - bv)) + (x - bv);
  s = t;
}

// Integer codes for the mean link functions. Must match the R-side registry:
// logit = 1, probit = 2, cloglog = 3, neglog = 4, cauchit = 5.
enum MeanLink : int {
  LOGIT = 1,
  PROBIT = 2,
  CLOGLOG = 3,
  NEGLOG = 4,
  CAUCHIT = 5
};

// Integer codes for the dispersion link functions. Must match the R-side registry:
// log = 1, sqrt = 2, identity = 3.
enum DispLink : int {
  DISP_LOG = 1,
  DISP_SQRT = 2,
  DISP_IDENTITY = 3
};

// Validate optional observation weights in serial code before entering OpenMP.
inline void validate_weights(const arma::vec& w, const arma::uword n) {
  if (w.n_elem == 0) return;
  if (w.n_elem != n) {
    Rcpp::stop("Weight vector length does not match the number of observations.");
  }
  bool any_pos = false;
  const double* wp = w.memptr();
  for (arma::uword i = 0; i < n; ++i) {
    const double wi = wp[i];
    if (!std::isfinite(wi) || wi < 0.0) {
      Rcpp::stop("Weights must be finite and non-negative.");
    }
    if (wi > 0.0) any_pos = true;
  }
  if (!any_pos) {
    Rcpp::stop("At least one observation weight must be strictly positive.");
  }
}

// Cancellation-free inverse cauchit g^{-1}(eta) = 0.5 + atan(eta) / pi.
inline double cauchit_inv(const double eta) noexcept {
  if (eta < -1.0) return std::atan(-1.0 / eta) * INV_PI;
  if (eta > 1.0)  return 1.0 - std::atan(1.0 / eta) * INV_PI;
  return 0.5 + std::atan(eta) * INV_PI;
}

// Map dispersion linear predictor eta_phi to phi, log(phi), 1/phi, and its
// first two derivatives wrt eta_phi. Returns false if outside the valid domain.
inline bool disp_from_eta(
    const double eta_phi,
    const int disp_link,
    double& phi,
    double& log_phi,
    double& inv_phi,
    double& dphi_over_phi,
    double& dphi,
    double& d2phi) noexcept {

  if (!std::isfinite(eta_phi)) return false;
  switch (disp_link) {
    case DISP_LOG: {
      const double ep = std::min(700.0, std::max(-700.0, eta_phi));
      log_phi = ep;
      inv_phi = std::exp(-ep);
      phi = std::exp(ep);
      dphi_over_phi = 1.0;
      dphi = phi;
      d2phi = phi;
      return std::isfinite(inv_phi) && inv_phi > 0.0;
    }
    case DISP_SQRT: {
      if (!(eta_phi > 0.0)) return false;
      phi = eta_phi * eta_phi;
      if (!(phi > 0.0) || !std::isfinite(phi)) return false;
      log_phi = 2.0 * std::log(eta_phi);
      inv_phi = 1.0 / phi;
      dphi = 2.0 * eta_phi;
      d2phi = 2.0;
      dphi_over_phi = 2.0 / eta_phi;
      return std::isfinite(inv_phi) && std::isfinite(dphi_over_phi);
    }
    case DISP_IDENTITY: {
      if (!(eta_phi > 0.0)) return false;
      phi = eta_phi;
      log_phi = std::log(phi);
      inv_phi = 1.0 / phi;
      dphi = 1.0;
      d2phi = 0.0;
      dphi_over_phi = inv_phi;
      return std::isfinite(inv_phi);
    }
    default:
      return false;
  }
}

// Per-observation dispersion score, negative observed second derivative, and
// expected Fisher information wrt eta_phi.
inline void disp_score_hess(
    const double dev,
    const double inv_phi,
    const double dphi_over_phi,
    const double dphi,
    const double d2phi,
    const int disp_link,
    double& score_phi,
    double& neg_d2_phi,
    double& fisher_phi) noexcept {

  if (disp_link == DISP_LOG) {
    const double dev_inv_phi = dev * inv_phi;
    score_phi = -0.5 + 0.5 * dev_inv_phi;
    neg_d2_phi = 0.5 * dev_inv_phi;
    fisher_phi = 0.5;
    return;
  }
  const double dev_inv_phi = dev * inv_phi;
  const double l_phi = (-0.5 + 0.5 * dev_inv_phi) * inv_phi;
  const double l_phiphi = (0.5 - dev_inv_phi) * inv_phi * inv_phi;
  score_phi = l_phi * dphi;
  neg_d2_phi = -(l_phiphi * dphi * dphi + l_phi * d2phi);
  fisher_phi = 0.5 * dphi_over_phi * dphi_over_phi;
}

// Clamp a probability to the closed interval [eps, 1 - eps].
inline double clamp_prob(const double x, const double eps = DEFAULT_EPS) noexcept {
  return std::min(1.0 - eps, std::max(eps, x));
}

// Clamp mu to [DEFAULT_EPS, 1 - DEFAULT_EPS] and zero its derivatives when
// clamping occurs, keeping the analytic derivatives consistent with the
// clamped objective. Returns true when clamping occurred.
inline bool clamp_prob_deriv(double& mu, double& dmu) noexcept {
  if (mu <= DEFAULT_EPS) { mu = DEFAULT_EPS; dmu = 0.0; return true; }
  if (mu >= 1.0 - DEFAULT_EPS) { mu = 1.0 - DEFAULT_EPS; dmu = 0.0; return true; }
  return false;
}

inline bool clamp_prob_deriv2(double& mu, double& dmu, double& d2mu) noexcept {
  if (mu <= DEFAULT_EPS) { mu = DEFAULT_EPS; dmu = 0.0; d2mu = 0.0; return true; }
  if (mu >= 1.0 - DEFAULT_EPS) { mu = 1.0 - DEFAULT_EPS; dmu = 0.0; d2mu = 0.0; return true; }
  return false;
}

// Numerically stable logistic (inverse-logit) function.
inline double logistic_stable(const double x) noexcept {
  if (x >= 0.0) {
    const double z = std::exp(-x);
    return 1.0 / (1.0 + z);
  }
  const double z = std::exp(x);
  return z / (1.0 + z);
}

// Logistic density mu (1 - mu) = e^{-|x|} / (1 + e^{-|x|})^2, accurate in both
// tails (forming mu (1 - mu) from a rounded mu loses digits as mu -> 1).
inline double logistic_deriv_stable(const double x) noexcept {
  const double z = std::exp(-std::abs(x));
  const double s = 1.0 + z;
  return z / (s * s);
}

// Clamp dispersion linear predictor to a safe exponent range.
inline double clamp_eta_phi(const double x) noexcept {
  constexpr double LO = -700.0;
  constexpr double HI = 700.0;
  return std::min(HI, std::max(LO, x));
}

// exp() with the argument clamped to [-700, 700] to avoid overflow/underflow.
inline double safe_exp(const double x) noexcept {
  return std::exp(clamp_eta_phi(x));
}

// Pure C++ thread-safe log(1 - exp(x)) for x < 0, switching at -log(2)
// (Maechler, 2012). Named `fast_log1mexp` to avoid colliding with Rmath macros.
inline double fast_log1mexp(const double x) noexcept {
  return (x > -LOG_2) ? std::log(-std::expm1(x)) : std::log1p(-std::exp(x));
}

// Pure C++ thread-safe log Mills ratio log(m(x)) = log(Phi(-x) / phi(x)) for
// x >= 0. Uses erfc below x = 3, the Laplace continued fraction with fixed-
// point initialization on [3, 1e8] (accurate to <= 1.5 ulp), and -log(x)
// beyond 1e8.
inline double log_mills_cpp(const double x) noexcept {
  if (x < 3.0) {
    return std::log(0.5 * std::erfc(x * INV_SQRT_2)) + 0.5 * x * x + HALF_LOG_2PI;
  }
  if (x > 1e8) return -std::log(x);
  const int n = (x < 3.5) ? 38 : (x < 4.0) ? 31 : (x < 5.0) ? 26 : (x < 6.0) ? 20
              : (x < 8.0) ? 17 : (x < 10.0) ? 13 : (x < 15.0) ? 11 : (x < 20.0) ? 9
              : (x < 30.0) ? 8 : (x < 50.0) ? 6 : 5;
  double t = 0.5 * (x + std::sqrt(x * x + 4.0 * (n + 1)));
  for (int k = n; k >= 1; --k) t = x + k / t;
  return -std::log(t);
}

// Pure C++ thread-safe log Phi(a) with full accuracy in both tails. When
// `a <= 0` and `out_lm_neg_a` is non-null, stores `log_mills_cpp(-a)` so
// callers do not compute the Mills ratio twice.
inline double log_phi_cdf_cpp(const double a, double* out_lm_neg_a = nullptr) noexcept {
  if (std::isnan(a)) {
    if (out_lm_neg_a) *out_lm_neg_a = a;
    return a;
  }
  if (a <= -3.0) {
    const double lm = log_mills_cpp(-a);
    if (out_lm_neg_a) *out_lm_neg_a = lm;
    return -0.5 * a * a - HALF_LOG_2PI + lm;
  }
  if (a <= 0.0) {
    const double lp = std::log(0.5 * std::erfc(-a * INV_SQRT_2));
    if (out_lm_neg_a) *out_lm_neg_a = lp + 0.5 * a * a + HALF_LOG_2PI;
    return lp;
  }
  if (a <= 8.0) {
    return std::log1p(-0.5 * std::erfc(a * INV_SQRT_2));
  }
  const double lq = -0.5 * a * a - HALF_LOG_2PI + log_mills_cpp(a);
  if (lq < -745.0) return 0.0;
  if (lq < -37.0) return -std::exp(lq);
  return std::log1p(-std::exp(lq));
}

// Pure C++ thread-safe inverse standard normal CDF from log-probability lp <= 0.
// Returns Phi^{-1}(exp(lp)) when lower_tail is true and -Phi^{-1}(exp(lp)) when
// lower_tail is false. Uses Acklam's rational approximation on moderate tails
// and the leading asymptotic expansion on extreme tails, followed by Halley
// refinement on log Phi(z) - lp = 0.
inline double qnorm_logp_cpp(double lp, bool lower_tail) noexcept {
  constexpr double INF = std::numeric_limits<double>::infinity();
  if (std::isnan(lp) || lp > 0.0) return std::numeric_limits<double>::quiet_NaN();
  if (lp == 0.0) return lower_tail ? INF : -INF;
  if (lp == -INF) return lower_tail ? -INF : INF;

  if (lp > -LOG_2) {
    lp = fast_log1mexp(lp);
    lower_tail = !lower_tail;
  }

  double z = 0.0;
  if (lp >= -36.0) {
    const double p = std::exp(lp);
    if (p < 0.02425) {
      constexpr double c1 = -7.784894002430293e-03;
      constexpr double c2 = -3.223964580411365e-01;
      constexpr double c3 = -2.400758277161838e+00;
      constexpr double c4 = -2.549732539343734e+00;
      constexpr double c5 =  4.374664141464968e+00;
      constexpr double c6 =  2.938163982698783e+00;
      constexpr double d1 =  7.784695709041462e-03;
      constexpr double d2 =  3.224671290700398e-01;
      constexpr double d3 =  2.445134137142996e+00;
      constexpr double d4 =  3.754408661907416e+00;
      const double q = std::sqrt(-2.0 * lp);
      z = (((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
          ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0);
    } else {
      constexpr double a1 = -3.969683028665376e+01;
      constexpr double a2 =  2.209460984245205e+02;
      constexpr double a3 = -2.759285104469687e+02;
      constexpr double a4 =  1.383577518672690e+02;
      constexpr double a5 = -3.066479806614716e+01;
      constexpr double a6 =  2.506628277459239e+00;
      constexpr double b1 = -5.447609879822406e+01;
      constexpr double b2 =  1.615858368580409e+02;
      constexpr double b3 = -1.556989798598866e+02;
      constexpr double b4 =  6.680131188771972e+01;
      constexpr double b5 = -1.328068155288572e+01;
      const double q = p - 0.5;
      const double r = q * q;
      z = (((((a1 * r + a2) * r + a3) * r + a4) * r + a5) * r + a6) * q /
          (((((b1 * r + b2) * r + b3) * r + b4) * r + b5) * r + 1.0);
    }
  } else {
    const double t = std::sqrt(-2.0 * lp);
    z = -t + (HALF_LOG_2PI + std::log(t)) / t;
  }

  if (z > 0.0) z = 0.0;
  constexpr double EPS = std::numeric_limits<double>::epsilon();
  for (int it = 0; it < 4; ++it) {
    double lm = 0.0;
    const double f = log_phi_cdf_cpp(z, &lm) - lp;
    if (f == 0.0 || !std::isfinite(f)) break;
    const double h = std::exp(-lm);          // f'(z) = phi(z) / Phi(z) > 0
    if (!(h > 0.0) || !std::isfinite(h)) break;
    const double u = f / h;                  // Newton step
    // f''(z) / f'(z) = -(z + h) <= 0, so Halley denominator is 1 + 0.5*u*(z+h).
    const double r2 = std::max(0.0, z + h);
    const double denom = 1.0 + 0.5 * u * r2;
    const double dz = (denom > 0.5) ? (u / denom) : u;
    z -= dz;
    if (z > 0.0) z = 0.0;
    if (std::abs(dz) <= EPS * std::max(1.0, std::abs(z))) break;
  }

  if (z == 0.0) return 0.0;
  return lower_tail ? z : -z;
}

// Exact variance of the simplex distribution:
//   Var(Y) = mu (1 - mu) [1 - z m(z)],   z = 1 / (sqrt(phi) mu (1 - mu)),
// where m(z) = Phi(-z) / phi(z). For z >= 3 the Laplace continued fraction
// t_1 = z + 2/(z + 3/(z + ...)) yields 1 - z m(z) = 1 / (z t_1 + 1) with no
// catastrophic cancellation; for z > 1e8, 1 - z m(z) = 1/z^2 to full precision
// so Var(Y) = phi * (mu(1-mu))^3 without squaring z.
inline double simplex_exact_var_cpp(const double mu, const double phi) noexcept {
  if (!(mu > 0.0 && mu < 1.0) || !(phi > 0.0) || !std::isfinite(phi)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double u = mu * (1.0 - mu);
  const double z = 1.0 / (std::sqrt(phi) * u);
  if (z > 1e8 || !std::isfinite(z)) {
    return phi * u * u * u;
  }
  if (z < 3.0) {
    const double m = std::exp(log_mills_cpp(z));
    return u * std::max(0.0, 1.0 - z * m);
  }
  const int n = (z < 3.5) ? 38 : (z < 4.0) ? 31 : (z < 5.0) ? 26 : (z < 6.0) ? 20
              : (z < 8.0) ? 17 : (z < 10.0) ? 13 : (z < 15.0) ? 11 : (z < 20.0) ? 9
              : (z < 30.0) ? 8 : (z < 50.0) ? 6 : 5;
  double t = 0.5 * (z + std::sqrt(z * z + 4.0 * (n + 1)));
  for (int k = n; k >= 2; --k) t = z + k / t;
  return u / (z * t + 1.0);
}

// Map a linear predictor eta to the mean mu and dmu/deta on the likelihood
// path (clamped at DEFAULT_EPS with zeroed derivative on saturation).
inline bool mean_from_eta(
    const double eta,
    const int mean_link,
    double& mu,
    double& dmu_deta,
    bool* saturated = nullptr) noexcept {

  bool hit = false;
  switch (mean_link) {
    case LOGIT:
      mu = logistic_stable(eta);
      dmu_deta = logistic_deriv_stable(eta);
      hit = clamp_prob_deriv(mu, dmu_deta);
      if (saturated) *saturated = hit;
      return true;

    case PROBIT:
      mu = 0.5 * std::erfc(-eta * INV_SQRT_2);
      dmu_deta = INV_SQRT_2PI * std::exp(-0.5 * eta * eta);
      hit = clamp_prob_deriv(mu, dmu_deta);
      if (saturated) *saturated = hit;
      return std::isfinite(mu) && std::isfinite(dmu_deta);

    case CLOGLOG: {
      const double exp_eta = safe_exp(eta);
      const double survival = std::exp(-exp_eta);
      mu = -std::expm1(-exp_eta);
      dmu_deta = exp_eta * survival;
      hit = clamp_prob_deriv(mu, dmu_deta);
      if (saturated) *saturated = hit;
      return std::isfinite(mu) && std::isfinite(dmu_deta);
    }

    case NEGLOG: {
      const double exp_minus_eta = safe_exp(-eta);
      mu = std::exp(-exp_minus_eta);
      dmu_deta = mu * exp_minus_eta;
      hit = clamp_prob_deriv(mu, dmu_deta);
      if (saturated) *saturated = hit;
      return std::isfinite(mu) && std::isfinite(dmu_deta);
    }

    case CAUCHIT: {
      mu = cauchit_inv(eta);
      const double inv_den = 1.0 / (1.0 + eta * eta);
      dmu_deta = INV_PI * inv_den;
      hit = clamp_prob_deriv(mu, dmu_deta);
      if (saturated) *saturated = hit;
      return std::isfinite(mu) && std::isfinite(dmu_deta);
    }

    default:
      return false;
  }
}

// Compile-time link-specialized evaluation of mu, dmu/deta, and optionally
// d2mu/deta2 on the likelihood path (clamped at DEFAULT_EPS).
template <int Link>
inline bool mean_from_eta_t(
    const double eta,
    double& mu,
    double& dmu,
    bool* saturated = nullptr) noexcept {
  bool hit = false;
  if constexpr (Link == LOGIT) {
    mu = logistic_stable(eta);
    dmu = logistic_deriv_stable(eta);
    hit = clamp_prob_deriv(mu, dmu);
    if (saturated) *saturated = hit;
    return true;
  } else if constexpr (Link == PROBIT) {
    mu = 0.5 * std::erfc(-eta * INV_SQRT_2);
    dmu = INV_SQRT_2PI * std::exp(-0.5 * eta * eta);
    hit = clamp_prob_deriv(mu, dmu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu);
  } else if constexpr (Link == CLOGLOG) {
    const double exp_eta = safe_exp(eta);
    const double survival = std::exp(-exp_eta);
    mu = -std::expm1(-exp_eta);
    dmu = exp_eta * survival;
    hit = clamp_prob_deriv(mu, dmu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu);
  } else if constexpr (Link == NEGLOG) {
    const double exp_minus_eta = safe_exp(-eta);
    mu = std::exp(-exp_minus_eta);
    dmu = mu * exp_minus_eta;
    hit = clamp_prob_deriv(mu, dmu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu);
  } else if constexpr (Link == CAUCHIT) {
    mu = cauchit_inv(eta);
    const double inv_den = 1.0 / (1.0 + eta * eta);
    dmu = INV_PI * inv_den;
    hit = clamp_prob_deriv(mu, dmu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu);
  } else {
    return false;
  }
}

template <int Link>
inline bool mean_deriv2_from_eta_t(
    const double eta,
    double& mu,
    double& dmu,
    double& d2mu,
    bool* saturated = nullptr) noexcept {
  bool hit = false;
  if constexpr (Link == LOGIT) {
    mu = logistic_stable(eta);
    dmu = logistic_deriv_stable(eta);
    d2mu = dmu * (1.0 - 2.0 * mu);
    hit = clamp_prob_deriv2(mu, dmu, d2mu);
    if (saturated) *saturated = hit;
    return true;
  } else if constexpr (Link == PROBIT) {
    mu = 0.5 * std::erfc(-eta * INV_SQRT_2);
    dmu = INV_SQRT_2PI * std::exp(-0.5 * eta * eta);
    d2mu = -eta * dmu;
    hit = clamp_prob_deriv2(mu, dmu, d2mu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu) && std::isfinite(d2mu);
  } else if constexpr (Link == CLOGLOG) {
    const double exp_eta = safe_exp(eta);
    const double survival = std::exp(-exp_eta);
    mu = -std::expm1(-exp_eta);
    dmu = exp_eta * survival;
    d2mu = dmu * (1.0 - exp_eta);
    hit = clamp_prob_deriv2(mu, dmu, d2mu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu) && std::isfinite(d2mu);
  } else if constexpr (Link == NEGLOG) {
    const double exp_minus_eta = safe_exp(-eta);
    mu = std::exp(-exp_minus_eta);
    dmu = mu * exp_minus_eta;
    d2mu = dmu * (exp_minus_eta - 1.0);
    hit = clamp_prob_deriv2(mu, dmu, d2mu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu) && std::isfinite(d2mu);
  } else if constexpr (Link == CAUCHIT) {
    mu = cauchit_inv(eta);
    const double inv_den = 1.0 / (1.0 + eta * eta);
    dmu = INV_PI * inv_den;
    d2mu = (inv_den == 0.0) ? 0.0 : (-2.0 * (eta * inv_den) * dmu);
    hit = clamp_prob_deriv2(mu, dmu, d2mu);
    if (saturated) *saturated = hit;
    return std::isfinite(mu) && std::isfinite(dmu) && std::isfinite(d2mu);
  } else {
    return false;
  }
}

// Inverse mean link for the reporting path (clamped only at representable
// open-interval bounds MU_LOWER / MU_UPPER).
inline bool mean_from_eta_exact(
    const double eta,
    const int mean_link,
    double& mu) noexcept {

  switch (mean_link) {
    case LOGIT:   mu = logistic_stable(eta); break;
    case PROBIT:  mu = 0.5 * std::erfc(-eta * INV_SQRT_2); break;
    case CLOGLOG: mu = -std::expm1(-safe_exp(eta)); break;
    case NEGLOG:  mu = std::exp(-safe_exp(-eta)); break;
    case CAUCHIT: mu = cauchit_inv(eta); break;
    default:      return false;
  }
  if (!std::isfinite(mu)) return false;
  mu = std::min(MU_UPPER, std::max(MU_LOWER, mu));
  return true;
}

// Unclamped reporting-path inverse link and its first derivative dmu/deta.
inline bool mean_dmu_from_eta_exact(
    const double eta,
    const int mean_link,
    double& mu,
    double& dmu) noexcept {

  switch (mean_link) {
    case LOGIT: {
      const double m = logistic_stable(eta);
      dmu = logistic_deriv_stable(eta);
      mu = std::min(MU_UPPER, std::max(MU_LOWER, m));
      return std::isfinite(mu) && std::isfinite(dmu);
    }
    case PROBIT: {
      const double m = 0.5 * std::erfc(-eta * INV_SQRT_2);
      dmu = INV_SQRT_2PI * std::exp(-0.5 * eta * eta);
      mu = std::min(MU_UPPER, std::max(MU_LOWER, m));
      return std::isfinite(mu) && std::isfinite(dmu);
    }
    case CLOGLOG: {
      if (eta > 700.0) {
        mu = MU_UPPER;
        dmu = 0.0;
        return std::isfinite(eta);
      }
      const double ee = std::exp(eta);
      const double m = -std::expm1(-ee);
      dmu = std::exp(eta - ee);
      mu = std::min(MU_UPPER, std::max(MU_LOWER, m));
      return std::isfinite(mu) && std::isfinite(dmu);
    }
    case NEGLOG: {
      if (eta < -700.0) {
        mu = MU_LOWER;
        dmu = 0.0;
        return std::isfinite(eta);
      }
      const double eme = std::exp(-eta);
      const double m = std::exp(-eme);
      dmu = std::exp(-eta - eme);
      mu = std::min(MU_UPPER, std::max(MU_LOWER, m));
      return std::isfinite(mu) && std::isfinite(dmu);
    }
    case CAUCHIT: {
      const double m = cauchit_inv(eta);
      const double inv_den = 1.0 / (1.0 + eta * eta);
      dmu = INV_PI * inv_den;
      mu = std::min(MU_UPPER, std::max(MU_LOWER, m));
      return std::isfinite(mu) && std::isfinite(dmu);
    }
    default:
      return false;
  }
}

// 1 - mu computed from eta without cancellation (mu = g^{-1}(eta)).
inline double mean_complement_from_eta(const double eta, const int mean_link) noexcept {
  switch (mean_link) {
    case LOGIT:   return logistic_stable(-eta);
    case PROBIT:  return 0.5 * std::erfc(eta * INV_SQRT_2);
    case CLOGLOG: return std::exp(-safe_exp(eta));
    case NEGLOG:  return -std::expm1(-safe_exp(-eta));
    case CAUCHIT: return cauchit_inv(-eta);
    default:      return std::numeric_limits<double>::quiet_NaN();
  }
}

// Mean, dmu/deta and u = mu (1 - mu) for information-type quantities, clamped
// exactly as on the likelihood path (dmu = 0 at saturation), with u formed from
// the cancellation-free complement while mu is inside the clamp.
inline bool mean_info_from_eta(const double eta, const int mean_link, double& mu,
                               double& dmu, double& u) noexcept {
  bool sat = false;
  if (!mean_from_eta(eta, mean_link, mu, dmu, &sat)) return false;
  if (sat) {
    u = mu * (1.0 - mu);
  } else {
    const double c = mean_complement_from_eta(eta, mean_link);
    u = (mu <= 0.5) ? mu * (1.0 - mu) : (1.0 - c) * c;
  }
  return std::isfinite(mu) && std::isfinite(dmu) && std::isfinite(u) && u > 0.0;
}

// Forward mean link g(mu) on the reporting path, inverse of mean_from_eta_exact.
inline bool eta_from_mu_exact(
    const double mu,
    const int mean_link,
    double& eta) noexcept {

  if (!(mu > 0.0 && mu < 1.0) || !std::isfinite(mu)) return false;
  switch (mean_link) {
    case LOGIT:
      eta = std::log(mu) - std::log1p(-mu);
      return std::isfinite(eta);
    case PROBIT:
      eta = qnorm_logp_cpp(mu <= 0.5 ? std::log(mu) : std::log1p(-mu), mu <= 0.5);
      return std::isfinite(eta);
    case CLOGLOG:
      eta = std::log(-std::log1p(-mu));
      return std::isfinite(eta);
    case NEGLOG:
      eta = -std::log(-std::log(mu));
      return std::isfinite(eta);
    case CAUCHIT:
      if (mu < 0.25) {
        eta = -1.0 / std::tan(PI * mu);
      } else if (mu > 0.75) {
        eta = 1.0 / std::tan(PI * (1.0 - mu));
      } else {
        eta = std::tan(PI * (mu - 0.5));
      }
      return std::isfinite(eta);
    default:
      return false;
  }
}

// Simplex log-density at a single point, assuming mu and phi are validated.
inline double simplex_logpdf(const double y, const double mu, const double phi) noexcept {
  if (!(y > 0.0 && y < 1.0)) return -std::numeric_limits<double>::infinity();
  const double v = y * (1.0 - y);
  const double u = mu * (1.0 - mu);
  const double diff = y - mu;
  const double dev = (diff * diff) / (v * u * u);
  return -0.5 * (LOG_2PI + std::log(phi))
         - 1.5 * std::log(v)
         - 0.5 * dev / phi;
}

// Second-derivative-capable link map on the likelihood path.
inline bool mean_deriv2_from_eta(
    const double eta,
    const int mean_link,
    double& mu,
    double& dmu,
    double& d2mu,
    bool* saturated = nullptr) noexcept {

  switch (mean_link) {
    case LOGIT:   return mean_deriv2_from_eta_t<LOGIT>(eta, mu, dmu, d2mu, saturated);
    case PROBIT:  return mean_deriv2_from_eta_t<PROBIT>(eta, mu, dmu, d2mu, saturated);
    case CLOGLOG: return mean_deriv2_from_eta_t<CLOGLOG>(eta, mu, dmu, d2mu, saturated);
    case NEGLOG:  return mean_deriv2_from_eta_t<NEGLOG>(eta, mu, dmu, d2mu, saturated);
    case CAUCHIT: return mean_deriv2_from_eta_t<CAUCHIT>(eta, mu, dmu, d2mu, saturated);
    default:      return false;
  }
}

// Per-observation simplex log-density and its derivatives with respect to the
// linear predictors, at a given (mu, dmu, d2mu, phi).
struct ObsKernel {
  double logf;          // simplex log-density
  double dl_deta_mu;    // score wrt eta_mu
  double d2l_deta_mu2;  // observed second derivative wrt eta_mu
  double dl_deta_phi;   // score wrt eta_phi
  double dev;           // unit deviance
  bool ok;              // false when any quantity is non-finite / out of support
};

inline ObsKernel simplex_obs_kernel(
    const double y,
    const double mu,
    const double dmu,
    const double d2mu,
    const double phi) noexcept {

  ObsKernel k;
  k.ok = false;
  k.logf = k.dl_deta_mu = k.d2l_deta_mu2 = k.dl_deta_phi = k.dev = 0.0;

  if (!(y > 0.0 && y < 1.0) || !(phi > 0.0) || !std::isfinite(phi)) {
    return k;
  }

  const double v = y * (1.0 - y);
  const double u = mu * (1.0 - mu);
  const double inv_v = 1.0 / v;
  const double inv_u = 1.0 / u;
  const double inv_u2 = inv_u * inv_u;
  const double inv_u3 = inv_u2 * inv_u;
  const double inv_u4 = inv_u2 * inv_u2;
  const double inv_phi = 1.0 / phi;
  const double diff = y - mu;

  k.dev = diff * diff * inv_v * inv_u2;
  k.logf = -0.5 * (LOG_2PI + std::log(phi))
           - 1.5 * std::log(v)
           - 0.5 * k.dev * inv_phi;

  const double P = diff * (mu * mu - 2.0 * mu * y + y);
  const double dl_dmu = P * inv_v * inv_phi * inv_u3;
  k.dl_deta_mu = dl_dmu * dmu;

  const double Pprime = -3.0 * mu * mu + 6.0 * mu * y - 2.0 * y * y - y;
  const double uprime = 1.0 - 2.0 * mu;
  const double d2l_dmu2 = inv_v * inv_phi * (Pprime * u - 3.0 * P * uprime) * inv_u4;
  k.d2l_deta_mu2 = d2l_dmu2 * dmu * dmu + dl_dmu * d2mu;

  k.dl_deta_phi = -0.5 + 0.5 * k.dev * inv_phi;

  k.ok = std::isfinite(k.logf) && std::isfinite(k.dl_deta_mu) &&
         std::isfinite(k.d2l_deta_mu2) && std::isfinite(k.dl_deta_phi);
  return k;
}

// Exact expected (Fisher) information for eta_mu:
//   I(eta_mu) = (dmu/deta)^2 * [1 / (phi u^3) + 3 / u],   u = mu (1 - mu).
// Written via dmu_over_u = dmu / u so u^3 is never formed directly.
inline double simplex_fisher_eta_mu(const double mu, const double dmu, const double phi) noexcept {
  const double inv_u = 1.0 / (mu * (1.0 - mu));
  const double dmu_over_u = dmu * inv_u;
  return (dmu_over_u * dmu_over_u) * (inv_u / phi) + 3.0 * dmu * dmu_over_u;
}

// Same Fisher weight taking precomputed inv_u = 1 / (mu (1 - mu)) and
// inv_phi = 1 / phi.
inline double simplex_fisher_eta_mu_fast(const double dmu, const double inv_u,
                                         const double inv_phi) noexcept {
  const double dmu_over_u = dmu * inv_u;
  return (dmu_over_u * dmu_over_u) * (inv_phi * inv_u) + 3.0 * dmu * dmu_over_u;
}

// Short scientific-notation rendering of a number for messages.
inline std::string fmt_num(const double x) {
  std::ostringstream os;
  os << std::setprecision(3) << x;
  return os.str();
}

// Bundle returned by an objective evaluation.
struct EvalResult {
  double nll;
  arma::vec grad;
  bool valid;
  int n_saturated = 0;
  // Mixed models: clusters whose conditional log-density has several maxima.
  int n_multimodal = 0;
};

// Newton decrement g' H^{-1} g of the gradient g against the Hessian H of the
// minimized objective; NaN when H is not finite or not positive definite. It
// does not depend on the units of the covariates, is proportional to the weights,
// and bounds the distance to a quadratic optimum in standard-error units
// (|theta_j - theta*_j| <= sqrt(dec) SE_j).
inline double spd_newton_decrement(const arma::vec& g, const arma::mat& H) {
  if (g.n_elem == 0) return 0.0;
  if (H.n_rows != g.n_elem || H.n_cols != g.n_elem || !H.is_finite() || !g.is_finite()) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  arma::mat R;
  if (!arma::chol(R, arma::symmatu(0.5 * (H + H.t())))) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  arma::vec v;
  if (!arma::solve(v, arma::trimatl(R.t()), g, arma::solve_opts::no_approx)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double dec = arma::dot(v, v);
  return std::isfinite(dec) ? dec : std::numeric_limits<double>::quiet_NaN();
}

// Final convergence rule. With a positive definite Hessian (finite dec) the
// returned point is stationary when the Newton decrement g' H^{-1} g is at most
// grad_tol; otherwise (dec NaN) when max|g| is at most grad_tol.
inline bool converged_at(const double ginf, const double dec,
                         const double grad_tol) noexcept {
  return std::isfinite(dec) ? dec <= grad_tol : ginf <= grad_tol;
}

// Condition met at a point accepted by converged_at(), for messages. `scaled`
// tells that the gradient tested refers to columns scaled to unit RMS.
inline std::string converged_reason(const double dec, const bool scaled = false) {
  if (std::isfinite(dec)) return "Newton decrement <= grad_tol";
  return scaled ? "max |gradient| of the scaled problem <= grad_tol"
                : "max |gradient| <= grad_tol";
}

// Status message quoting the final gradient (and Newton decrement when the
// Hessian is available) of the returned point.
inline std::string status_message(const int code, const std::string& reason,
                                  const double ginf, const double dec,
                                  const bool have_hessian) {
  std::string out = (code == 0 ? "Converged: " : "") + reason +
                    " (max |gradient| = " + fmt_num(ginf);
  if (have_hessian) {
    out += std::isfinite(dec) ? ", Newton decrement = " + fmt_num(dec)
                              : ", Hessian not positive definite";
  }
  return out + ").";
}

// Native BFGS minimizer with Armijo backtracking line search, initial H0
// scaling (Nocedal & Wright Eq. 6.20), and O(d^2) symmetric rank-2 updates.
// `hess(theta, H)` fills the exact Hessian of the objective and returns false
// when it is unavailable. With `use_hess = true` the iterations also stop when
// the objective stops changing and the Newton decrement is at most grad_tol,
// and the returned code follows converged_at() at the final point: 0 when
// stationary, 1 after maxit, 2 otherwise; `grad_scale`, when given, multiplies
// the gradient quoted in the message. With
// `use_hess = false` only max|g| is tested (grad_tol, or sqrt(grad_tol) once
// the objective stops changing) and `hess` is never called.
template <class Objective, class HessianFn>
inline Rcpp::List bfgs_minimize_hess(
    const arma::vec& start,
    Objective&& eval,
    HessianFn&& hess,
    const bool use_hess,
    const int maxit,
    const double rel_tol,
    const double grad_tol,
    const bool trace,
    const arma::vec* grad_scale = nullptr) {

  using arma::vec;
  using arma::mat;
  using arma::uword;

  vec theta = start;
  const uword d = theta.n_elem;
  mat H = arma::eye<mat>(d, d);
  bool H_is_identity = true;

  EvalResult current = eval(theta);
  if (!current.valid || !std::isfinite(current.nll)) {
    Rcpp::stop("Initial parameter vector produces a non-finite objective or gradient.");
  }

  int convergence = 1;
  int iter_done = 0;
  int fn_evals = 1;
  int grad_evals = 1;
  double last_rel_change = std::numeric_limits<double>::infinity();
  std::string message = "Maximum number of iterations reached.";
  bool stopped = false;
  bool line_search_failed = false;

  // Newton decrement at theta from the exact Hessian (NaN if unavailable).
  auto exact_decrement = [&](const vec& th, const vec& g) -> double {
    if (!use_hess) return std::numeric_limits<double>::quiet_NaN();
    mat Hx;
    if (!hess(th, Hx)) return std::numeric_limits<double>::quiet_NaN();
    return spd_newton_decrement(g, Hx);
  };

  for (int iter = 0; iter < maxit; ++iter) {
    Rcpp::checkUserInterrupt();
    iter_done = iter + 1;
    const double ginf0 = arma::abs(current.grad).max();
    if (ginf0 <= grad_tol &&
        converged_at(ginf0, exact_decrement(theta, current.grad), grad_tol)) {
      convergence = 0;
      message = "Converged: gradient tolerance satisfied.";
      stopped = true;
      break;
    }

    constexpr double c1 = 1e-4;
    constexpr double shrink = 0.5;
    constexpr int max_ls = 40;
    double step = 1.0;
    vec direction;
    double slope = 0.0;
    EvalResult candidate;
    bool accepted = false;
    bool reset_done = false;

    for (int attempt = 0; attempt < 2 && !accepted; ++attempt) {
      if (attempt == 1) {
        if (reset_done) break;
        H.eye();
        H_is_identity = true;
        reset_done = true;
      }
      direction = -H * current.grad;
      slope = arma::dot(current.grad, direction);
      if (!std::isfinite(slope) || slope >= -1e-14) {
        H.eye();
        H_is_identity = true;
        reset_done = true;
        direction = -current.grad;
        slope = -arma::dot(current.grad, current.grad);
      }

      step = 1.0;
      if (H_is_identity) {
        const double dmax = arma::abs(direction).max();
        if (std::isfinite(dmax) && dmax > 1.0) step = 1.0 / dmax;
      }
      for (int ls = 0; ls < max_ls; ++ls) {
        candidate = eval(theta + step * direction);
        ++fn_evals;
        ++grad_evals;
        if (candidate.valid && std::isfinite(candidate.nll) &&
            candidate.nll <= current.nll + c1 * step * slope) {
          accepted = true;
          break;
        }
        step *= shrink;
      }
    }

    if (!accepted) {
      // A line-search stop counts as convergence only when the gradient is also
      // small (the bound used by the relative-tolerance exit below).
      const double ginf = arma::abs(current.grad).max();
      if (iter > 0 && last_rel_change <= std::sqrt(rel_tol) &&
          ginf <= std::sqrt(grad_tol)) {
        convergence = 0;
        message = "Converged: objective stationary (line search reached its floor).";
      } else {
        convergence = 2;
        message = "Line search failed to find a sufficient decrease (max |gradient| = " +
                  fmt_num(ginf) + ").";
      }
      line_search_failed = true;
      stopped = true;
      break;
    }

    const vec theta_new = theta + step * direction;
    const vec s = theta_new - theta;
    const vec yk = candidate.grad - current.grad;
    const double ys = arma::dot(yk, s);

    if (ys > 1e-12 * arma::norm(s, 2) * arma::norm(yk, 2)) {
      const double yy = arma::dot(yk, yk);
      if (H_is_identity && std::isfinite(yy) && yy > 0.0) {
        H.eye();
        H *= (ys / yy);
      }
      const double rho = 1.0 / ys;
      const vec Hy = H * yk;
      const double yHy = arma::dot(yk, Hy);
      const double coeff = (1.0 + rho * yHy) * rho;
      H += coeff * (s * s.t()) - rho * (s * Hy.t() + Hy * s.t());
      H = 0.5 * (H + H.t());
      H_is_identity = false;
    } else {
      H.eye();
      H_is_identity = true;
    }

    const double rel_change = std::abs(current.nll - candidate.nll) /
                              (1.0 + std::abs(current.nll));
    last_rel_change = rel_change;

    theta = theta_new;
    current = std::move(candidate);

    if (trace) {
      Rcpp::Rcout << "iter=" << iter_done
                  << std::setprecision(15)
                  << " nll=" << current.nll
                  << std::setprecision(6)
                  << " grad_inf=" << arma::abs(current.grad).max()
                  << " rel_change=" << rel_change
                  << " step=" << step << '\n';
    }

    if (rel_change <= rel_tol) {
      const double ginf = arma::abs(current.grad).max();
      // With the Hessian, stop only where the final rule holds.
      const bool floor_ok = use_hess
        ? converged_at(ginf, exact_decrement(theta, current.grad), grad_tol)
        : ginf <= std::sqrt(grad_tol);
      if (floor_ok) {
        convergence = 0;
        message = "Converged: relative objective tolerance satisfied.";
        stopped = true;
        break;
      }
    }
  }

  double dec_fin = std::numeric_limits<double>::quiet_NaN();
  if (use_hess) {
    // Final status from the returned point only.
    const double ginf = arma::abs(current.grad).max();
    const double g_msg = grad_scale
        ? arma::abs(current.grad % *grad_scale).max() : ginf;
    dec_fin = exact_decrement(theta, current.grad);
    if (converged_at(ginf, dec_fin, grad_tol)) {
      convergence = 0;
      message = status_message(0, converged_reason(dec_fin, grad_scale != nullptr), g_msg, dec_fin, true);
    } else {
      convergence = stopped ? 2 : 1;
      message = status_message(
          convergence,
          line_search_failed ? "Line search failed to find a sufficient decrease"
          : stopped ? "The optimizer stopped at a point that is not stationary"
                    : "Maximum number of iterations reached",
          g_msg, dec_fin, true);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("par") = theta,
    Rcpp::Named("value") = current.nll,
    Rcpp::Named("gradient") = current.grad,
    Rcpp::Named("inverse_hessian_bfgs") = H,
    Rcpp::Named("convergence") = convergence,
    Rcpp::Named("message") = message,
    Rcpp::Named("iterations") = iter_done,
    Rcpp::Named("function_evaluations") = fn_evals,
    Rcpp::Named("gradient_evaluations") = grad_evals,
    Rcpp::Named("n_saturated") = current.n_saturated,
    Rcpp::Named("newton_decrement") = dec_fin
  );
}

// BFGS minimizer testing max|g| only (see bfgs_minimize_hess()).
template <class Objective>
inline Rcpp::List bfgs_minimize(
    const arma::vec& start,
    Objective&& eval,
    const int maxit,
    const double rel_tol,
    const double grad_tol,
    const bool trace) {
  auto no_hess = [](const arma::vec&, arma::mat&) -> bool { return false; };
  return bfgs_minimize_hess(start, std::forward<Objective>(eval), no_hess, false,
                            maxit, rel_tol, grad_tol, trace);
}

} // namespace simplex_fast

#endif // FASTSIMPLEXREG_SIMPLEX_COMMON_H
