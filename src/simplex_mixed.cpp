// simplex_mixed.cpp
// Native C++17 / OpenMP backend for the two-level simplex mixed model with
// variable dispersion, estimated by adaptive Gauss-Hermite quadrature (AGHQ).
//
// Design conventions:
//   X = mean fixed-effects design (N x p)
//   Z = random-effects design     (N x q)
//   W = dispersion design         (N x r)
// Parameter vector theta = c(beta, gamma, omega), where omega is the
// unconstrained log-Cholesky packing of the lower-triangular factor D of
// Sigma = D D'. Rows are supplied group-contiguous with CSR offsets `starts`.

// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppArmadillo.h>
#include "simplex_common.h"
#include <cmath>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <vector>
#include <string>
#ifdef _OPENMP
  #include <omp.h>
#endif

using arma::mat;
using arma::vec;
using arma::uvec;
using arma::uword;
using Rcpp::List;
using Rcpp::Named;

namespace simplex_fast {

// ---------------------------------------------------------------------------
// Data cache for y-only constants.
// ---------------------------------------------------------------------------
inline void make_mixed_yv_cache(const vec& y, vec& log_yv, vec& inv_yv,
                                const int n_threads = 1) {
  const uword n = y.n_elem;
  log_yv.set_size(n);
  inv_yv.set_size(n);
  const double* yp = y.memptr();
  double* ly = log_yv.memptr();
  double* iy = inv_yv.memptr();
  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(n), 4096);

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    const double yi = yp[i];
    if (yi > 0.0 && yi < 1.0) {
      const double v = yi * (1.0 - yi);
      ly[i] = std::log(v);
      iy[i] = 1.0 / v;
    } else {
      ly[i] = 0.0;
      iy[i] = 0.0;
    }
  }
}

// ---------------------------------------------------------------------------
// Inverse link with derivatives up to third order on the likelihood path.
// All derivatives are zero where mu is clamped, matching the clamped objective.
// ---------------------------------------------------------------------------
template <int Link>
inline bool mean_deriv3_from_eta_t(const double eta, double& mu, double& dmu,
                                   double& d2mu, double& d3mu,
                                   bool* saturated = nullptr) noexcept {
  bool hit = false;
  if (!mean_deriv2_from_eta_t<Link>(eta, mu, dmu, d2mu, &hit)) return false;
  if (saturated) *saturated = hit;
  if (hit) {
    d3mu = 0.0;
    return true;
  }
  if constexpr (Link == LOGIT) {
    d3mu = d2mu * (1.0 - 2.0 * mu) - 2.0 * dmu * dmu;
  } else if constexpr (Link == PROBIT) {
    d3mu = (eta * eta - 1.0) * dmu;
  } else if constexpr (Link == CLOGLOG) {
    const double e = safe_exp(eta);
    d3mu = dmu * ((1.0 - e) * (1.0 - e) - e);
  } else if constexpr (Link == NEGLOG) {
    const double e = safe_exp(-eta);
    d3mu = dmu * ((e - 1.0) * (e - 1.0) - e);
  } else if constexpr (Link == CAUCHIT) {
    const double inv_den = 1.0 / (1.0 + eta * eta);
    d3mu = dmu * (6.0 * eta * eta - 2.0) * inv_den * inv_den;
  } else {
    return false;
  }
  return std::isfinite(d3mu);
}

inline bool mean_deriv3_from_eta(const double eta, const int link, double& mu,
                                 double& dmu, double& d2mu, double& d3mu,
                                 bool* saturated = nullptr) noexcept {
  switch (link) {
    case LOGIT:   return mean_deriv3_from_eta_t<LOGIT>(eta, mu, dmu, d2mu, d3mu, saturated);
    case PROBIT:  return mean_deriv3_from_eta_t<PROBIT>(eta, mu, dmu, d2mu, d3mu, saturated);
    case CLOGLOG: return mean_deriv3_from_eta_t<CLOGLOG>(eta, mu, dmu, d2mu, d3mu, saturated);
    case NEGLOG:  return mean_deriv3_from_eta_t<NEGLOG>(eta, mu, dmu, d2mu, d3mu, saturated);
    case CAUCHIT: return mean_deriv3_from_eta_t<CAUCHIT>(eta, mu, dmu, d2mu, d3mu, saturated);
    default:      return false;
  }
}

// Weighted-free derivatives of the simplex deviance term
// l(eta) = -dev(mu(eta)) / (2 phi) with respect to eta, up to third order.
struct EtaDerivs {
  double l1, l2, l3;
};

inline EtaDerivs simplex_eta_derivs(const double y, const double iyv,
                                    const double inv_phi, const double mu,
                                    const double dmu, const double d2mu,
                                    const double d3mu) noexcept {
  const double u = mu * (1.0 - mu);
  const double inv_u = 1.0 / u;
  const double inv_u2 = inv_u * inv_u;
  const double inv_u3 = inv_u2 * inv_u;
  const double inv_u4 = inv_u2 * inv_u2;
  const double inv_u5 = inv_u4 * inv_u;
  const double diff = y - mu;
  const double P = diff * (mu * mu - 2.0 * mu * y + y);
  const double P1 = -3.0 * mu * mu + 6.0 * mu * y - 2.0 * y * y - y;
  const double P2 = -6.0 * mu + 6.0 * y;
  const double u1 = 1.0 - 2.0 * mu;
  const double c = iyv * inv_phi;
  // d^k l / d mu^k for k = 1, 2, 3 (u'' = -2).
  const double N = P1 * u - 3.0 * P * u1;
  const double N1 = P2 * u - 2.0 * P1 * u1 + 6.0 * P;
  const double lm1 = c * P * inv_u3;
  const double lm2 = c * N * inv_u4;
  const double lm3 = c * (N1 * u - 4.0 * u1 * N) * inv_u5;
  EtaDerivs d;
  d.l1 = lm1 * dmu;
  d.l2 = lm2 * dmu * dmu + lm1 * d2mu;
  d.l3 = lm3 * dmu * dmu * dmu + 3.0 * lm2 * dmu * d2mu + lm1 * d3mu;
  return d;
}

// The simplex log-density l(eta) = -dev(y; mu(eta)) / (2 phi) is concave in eta
// for every eta exactly when y lies in a link-specific interval (independent of
// phi); the bounds below sit slightly inside the numerically computed limits.
// Outside it, the conditional log-density of b_j can have several local maxima.
inline bool concave_eta_response(const double y, const int link) {
  switch (link) {
    case LOGIT:   return y >= 0.0295 && y <= 0.9705;
    case PROBIT:  return y >= 0.0400 && y <= 0.9600;
    case CLOGLOG: return y >= 0.0270 && y <= 0.9465;
    case NEGLOG:  return y >= 0.0535 && y <= 0.9730;
    case CAUCHIT: return true;
    default:      return false;
  }
}

// ---------------------------------------------------------------------------
// Unconstrained <-> Cholesky-factor packing.
// omega packs lower-triangular D column by column: log(D(c, c)) followed by
// sub-diagonal entries D(rr, c) for rr > c.
// ---------------------------------------------------------------------------
inline mat build_D(const vec& omega, const int q) {
  mat D(q, q, arma::fill::zeros);
  int idx = 0;
  for (int c = 0; c < q; ++c) {
    D(c, c) = std::exp(omega[idx++]);
    for (int rr = c + 1; rr < q; ++rr) {
      D(rr, c) = omega[idx++];
    }
  }
  return D;
}

// Number of responses with positive weight outside the range where the
// log-density is concave in eta.
inline int count_nonconcave(const vec& y, const vec& weights, const int link) {
  int k = 0;
  for (uword i = 0; i < y.n_elem; ++i) {
    if ((weights.n_elem == 0 || weights[i] > 0.0) && !concave_eta_response(y[i], link)) ++k;
  }
  return k;
}

inline vec pack_omega(const mat& D, const int q) {
  const int m = q * (q + 1) / 2;
  vec omega(m);
  int idx = 0;
  for (int c = 0; c < q; ++c) {
    omega[idx++] = std::log(D(c, c));
    for (int rr = c + 1; rr < q; ++rr) {
      omega[idx++] = D(rr, c);
    }
  }
  return omega;
}

// ---------------------------------------------------------------------------
// Analytic fixed-size linear algebra for Q in {1, 2, 3} (row-major Q x Q).
// Zero heap allocations and zero BLAS/LAPACK overhead.
// ---------------------------------------------------------------------------

// Upper-triangular Cholesky factor R such that R' R = A (symmetric A).
template <int Q>
inline bool chol_small(const double* A, double* R) noexcept {
  if constexpr (Q == 1) {
    const double a00 = A[0];
    if (!(a00 > 0.0) || !std::isfinite(a00)) return false;
    R[0] = std::sqrt(a00);
    return true;
  } else if constexpr (Q == 2) {
    const double a00 = A[0], a01 = A[1], a11 = A[3];
    if (!(a00 > 0.0) || !std::isfinite(a00)) return false;
    const double r00 = std::sqrt(a00);
    const double r01 = a01 / r00;
    const double d11 = a11 - r01 * r01;
    if (!(d11 > 0.0) || !std::isfinite(d11) || !std::isfinite(r01)) return false;
    R[0] = r00; R[1] = r01;
    R[2] = 0.0; R[3] = std::sqrt(d11);
    return true;
  } else if constexpr (Q == 3) {
    const double a00 = A[0], a01 = A[1], a02 = A[2];
    const double a11 = A[4], a12 = A[5], a22 = A[8];
    if (!(a00 > 0.0) || !std::isfinite(a00)) return false;
    const double r00 = std::sqrt(a00);
    const double r01 = a01 / r00;
    const double r02 = a02 / r00;
    const double d11 = a11 - r01 * r01;
    if (!(d11 > 0.0) || !std::isfinite(d11)) return false;
    const double r11 = std::sqrt(d11);
    const double r12 = (a12 - r01 * r02) / r11;
    const double d22 = a22 - r02 * r02 - r12 * r12;
    if (!(d22 > 0.0) || !std::isfinite(d22) || !std::isfinite(r01) ||
        !std::isfinite(r02) || !std::isfinite(r12)) return false;
    R[0] = r00; R[1] = r01; R[2] = r02;
    R[3] = 0.0; R[4] = r11; R[5] = r12;
    R[6] = 0.0; R[7] = 0.0; R[8] = std::sqrt(d22);
    return true;
  } else {
    return false;
  }
}

// Inverse C = R^{-1} of upper-triangular R (so C C' = (R' R)^{-1}).
template <int Q>
inline bool inv_upper_small(const double* R, double* C) noexcept {
  if constexpr (Q == 1) {
    if (!(R[0] > 0.0)) return false;
    C[0] = 1.0 / R[0];
    return std::isfinite(C[0]);
  } else if constexpr (Q == 2) {
    if (!(R[0] > 0.0) || !(R[3] > 0.0)) return false;
    const double c00 = 1.0 / R[0];
    const double c11 = 1.0 / R[3];
    const double c01 = -R[1] * c00 * c11;
    C[0] = c00; C[1] = c01;
    C[2] = 0.0; C[3] = c11;
    return std::isfinite(c00) && std::isfinite(c01) && std::isfinite(c11);
  } else if constexpr (Q == 3) {
    if (!(R[0] > 0.0) || !(R[4] > 0.0) || !(R[8] > 0.0)) return false;
    const double c00 = 1.0 / R[0];
    const double c11 = 1.0 / R[4];
    const double c22 = 1.0 / R[8];
    const double c01 = -R[1] * c00 * c11;
    const double c12 = -R[5] * c11 * c22;
    const double c02 = -(R[1] * c12 + R[2] * c22) * c00;
    C[0] = c00; C[1] = c01; C[2] = c02;
    C[3] = 0.0; C[4] = c11; C[5] = c12;
    C[6] = 0.0; C[7] = 0.0; C[8] = c22;
    return std::isfinite(c00) && std::isfinite(c01) && std::isfinite(c02) &&
           std::isfinite(c11) && std::isfinite(c12) && std::isfinite(c22);
  } else {
    return false;
  }
}

// Solve SPD system A x = rhs via Cholesky A = R' R.
template <int Q>
inline bool solve_spd_small(const double* A, const double* rhs, double* x) noexcept {
  double R[Q * Q];
  if (!chol_small<Q>(A, R)) return false;
  double y[Q];
  for (int i = 0; i < Q; ++i) {
    double s = rhs[i];
    for (int k = 0; k < i; ++k) s -= R[k * Q + i] * y[k];
    y[i] = s / R[i * Q + i];
  }
  for (int i = Q - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < Q; ++k) s -= R[i * Q + k] * x[k];
    x[i] = s / R[i * Q + i];
    if (!std::isfinite(x[i])) return false;
  }
  return true;
}

// Largest supported number of Gauss-Hermite points per dimension.
constexpr int MAX_GH_POINTS = 200;

// Nodes and log-weights of the M-point Gauss-Hermite rule (weight e^{-t^2}).
// With psi_k the orthonormal Hermite functions, log w = -t^2 - log sum_k psi_k(t)^2,
// which keeps full relative accuracy for weights far below machine epsilon.
inline void gauss_hermite_log(const int nAGQ, vec& nodes, vec& logw) {
  const int M = std::max(1, nAGQ);
  if (M > MAX_GH_POINTS) {
    Rcpp::stop("At most %d Gauss-Hermite points per dimension are supported.", MAX_GH_POINTS);
  }
  mat A(M, M, arma::fill::zeros);
  for (int k = 1; k < M; ++k) {
    A(k - 1, k) = A(k, k - 1) = std::sqrt(k / 2.0);
  }
  if (!arma::eig_sym(nodes, A)) Rcpp::stop("Gauss-Hermite nodes could not be computed.");
  logw.set_size(M);
  const double psi0 = std::pow(arma::datum::pi, -0.25);

  for (int i = 0; i <= (M - 1) / 2; ++i) {
    double t = (2 * i + 1 == M) ? 0.0 : nodes[i];
    double ssq = 0.0;
    // Newton steps on psi_M, with psi_M' = sqrt(2 M) psi_{M-1} at its roots.
    for (int it = 0; it < 4; ++it) {
      double prev = 0.0;
      double cur = psi0 * std::exp(-0.5 * t * t);
      ssq = cur * cur;
      for (int k = 1; k <= M; ++k) {
        const double next = std::sqrt(2.0 / k) * t * cur - std::sqrt((k - 1.0) / k) * prev;
        prev = cur;
        cur = next;
        if (k < M) ssq += cur * cur;
      }
      const double step = cur / (std::sqrt(2.0 * M) * prev);
      if (2 * i + 1 == M || !(std::abs(step) > 1e-15 * (1.0 + std::abs(t)))) break;
      t -= step;
    }
    // The rule is symmetric about zero.
    nodes[i] = t;
    nodes[M - 1 - i] = -t;
    logw[i] = logw[M - 1 - i] = -t * t - std::log(ssq);
  }
}

// Tensor-product Gauss-Hermite rule for dimension q.
// Stores row-major T_row (K x q), logW (K), and t2 (K), K = M^q.
inline void build_tensor(const int nAGQ, const int q,
                         mat& T, vec& logW, vec& t2) {
  vec nodes, logw;
  gauss_hermite_log(nAGQ, nodes, logw);
  const int M = static_cast<int>(nodes.n_elem);

  uword K = 1;
  for (int d = 0; d < q; ++d) K *= static_cast<uword>(M);

  T.set_size(K, q);
  logW.set_size(K);
  t2.set_size(K);

  std::vector<int> mi(static_cast<std::size_t>(q), 0);
  for (uword k = 0; k < K; ++k) {
    double lw = 0.0, s2 = 0.0;
    for (int d = 0; d < q; ++d) {
      const double t = nodes[mi[static_cast<std::size_t>(d)]];
      T(k, d) = t;
      lw += logw[mi[static_cast<std::size_t>(d)]];
      s2 += t * t;
    }
    logW[k] = lw;
    t2[k] = s2;
    for (int d = 0; d < q; ++d) {
      if (++mi[static_cast<std::size_t>(d)] < M) break;
      mi[static_cast<std::size_t>(d)] = 0;
    }
  }
}

inline std::vector<double> make_T_rowmajor(const mat& T) {
  const uword K = T.n_rows;
  const uword q = T.n_cols;
  std::vector<double> out(static_cast<std::size_t>(K * q));
  for (uword k = 0; k < K; ++k) {
    for (uword d = 0; d < q; ++d) {
      out[static_cast<std::size_t>(k * q + d)] = T(k, d);
    }
  }
  return out;
}

inline double log_sum_exp(const vec& a) {
  const double amax = a.max();
  if (!std::isfinite(amax)) return amax;
  return amax + std::log(arma::sum(arma::exp(a - amax)));
}

// Validate CSR cluster offsets in serial code before entering OpenMP regions.
inline void check_starts(const uvec& starts, const uword N) {
  if (starts.n_elem < 2 || starts[0] != 0 || starts[starts.n_elem - 1] != N) {
    Rcpp::stop("Invalid cluster offsets 'starts': must run 0, ..., nrow(data).");
  }
  for (uword j = 0; j + 1 < starts.n_elem; ++j) {
    if (starts[j + 1] <= starts[j]) {
      Rcpp::stop("Invalid cluster offsets 'starts': must be strictly increasing (no empty clusters).");
    }
  }
}

inline uword max_cluster_size(const uvec& starts) noexcept {
  uword m = 0;
  for (uword j = 0; j + 1 < starts.n_elem; ++j) {
    const uword nj = starts[j + 1] - starts[j];
    if (nj > m) m = nj;
  }
  return m;
}

// ---------------------------------------------------------------------------
// Options of the conditional-mode step.
struct ModeOpts {
  // Track the local maximum next to the warm start instead of searching for the
  // highest one: used in finite-difference stencils around a solved point.
  bool local = false;
  // Output-only passes: a cluster without a verified mode gets NaN modes and
  // covariances and is skipped, instead of making the evaluation invalid.
  bool nan_failed = false;
};

// Specialized zero-allocation AGHQ evaluator for Q in {1, 2, 3} and Link 1..4.
// Xt is p x N, Zt is Q x N, Wt is r x N so observation slices are stride-1.
// Reads warm-start modes from Bhat_in (J x Q) and writes updated modes to
// Bhat_out (J x Q). Optionally fills postvar_out (Q x Q x J).
// ---------------------------------------------------------------------------
template <int Q, int Link>
EvalResult mixed_core_q(
    const vec& theta,
    const vec& y,
    const vec& log_yv,
    const vec& inv_yv,
    const mat& Xt,
    const mat& Zt,
    const mat& Wt,
    const uvec& starts,
    const uword max_nj,
    const std::vector<double>& T_row,
    const vec& logW,
    const vec& t2,
    const int n_threads,
    const int inner_maxit,
    const double inner_tol,
    const bool need_grad,
    const mat& Bhat_in,
    mat& Bhat_out,
    const vec& off_mu,
    const vec& off_phi,
    arma::cube* postvar_out = nullptr,
    const vec& weights = vec(),
    mat* aghq_mean_out = nullptr,
    arma::cube* aghq_cov_out = nullptr,
    const ModeOpts& mode = ModeOpts()) {

  const uword N = y.n_elem;
  const uword p = Xt.n_rows;
  const uword r = Wt.n_rows;
  constexpr int M_OMEGA = Q * (Q + 1) / 2;
  const uword dim = p + r + static_cast<uword>(M_OMEGA);
  const uword J = starts.n_elem - 1;
  const uword K = logW.n_elem;
  const bool need_aghq_moments = (aghq_mean_out != nullptr && aghq_cov_out != nullptr);

  auto fail = [&]() {
    return EvalResult{std::numeric_limits<double>::infinity(),
                      vec(dim, arma::fill::zeros), false, 0};
  };

  if (theta.n_elem != dim || Zt.n_rows != static_cast<uword>(Q) ||
      Xt.n_cols != N || Zt.n_cols != N || Wt.n_cols != N ||
      Bhat_in.n_rows != J || Bhat_in.n_cols != static_cast<uword>(Q) ||
      Bhat_out.n_rows != J || Bhat_out.n_cols != static_cast<uword>(Q)) {
    return fail();
  }

  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const vec omega = theta.tail(static_cast<uword>(M_OMEGA));

  const mat D_mat = build_D(omega, Q);
  if (!D_mat.is_finite()) return fail();
  for (int c = 0; c < Q; ++c) {
    if (!(D_mat(c, c) > 0.0) || !std::isfinite(D_mat(c, c))) return fail();
  }
  mat Dinv;
  if (!arma::inv(Dinv, arma::trimatl(D_mat))) return fail();
  const mat Sigma_inv_m = Dinv.t() * Dinv;
  if (!Sigma_inv_m.is_finite()) return fail();

  double logdetSigma = 0.0;
  {
    int idx = 0;
    for (int c = 0; c < Q; ++c) {
      logdetSigma += 2.0 * omega[idx];
      idx += (Q - c);
    }
  }
  if (!std::isfinite(logdetSigma)) return fail();

  // Copy small Q x Q matrices to row-major arrays.
  double D_arr[Q * Q];
  double Sinv_arr[Q * Q];
  double SinvD[Q * Q];
  for (int rr = 0; rr < Q; ++rr) {
    for (int cc = 0; cc < Q; ++cc) {
      D_arr[rr * Q + cc] = D_mat(rr, cc);
      Sinv_arr[rr * Q + cc] = Sigma_inv_m(rr, cc);
    }
  }
  for (int rr = 0; rr < Q; ++rr) {
    for (int cc = 0; cc < Q; ++cc) {
      double s = 0.0;
      for (int kk = 0; kk < Q; ++kk) s += Sinv_arr[rr * Q + kk] * D_arr[kk * Q + cc];
      SinvD[rr * Q + cc] = s;
    }
  }

  const double sqrt2 = std::sqrt(2.0);
  const double half_q_log2 = 0.5 * Q * LOG_2;
  const double half_q_log2pi = 0.5 * Q * LOG_2PI;

  const double* yp = y.memptr();
  const double* lyp = log_yv.memptr();
  const double* iyp = inv_yv.memptr();
  const double* Xtp = Xt.memptr();
  const double* Ztp = Zt.memptr();
  const double* Wtp = Wt.memptr();
  const uword* sp = starts.memptr();
  const double* logWp = logW.memptr();
  const double* t2p = t2.memptr();
  const double* Trp = T_row.data();
  const double* Bin_p = Bhat_in.memptr();
  double* Bout_p = Bhat_out.memptr();
  const bool use_off_mu = (off_mu.n_elem == N);
  const bool use_off_phi = (off_phi.n_elem == N);
  const bool use_weights = (weights.n_elem == N);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wtp = use_weights ? weights.memptr() : nullptr;

  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(J), 4);
  std::vector<double> nll_local(static_cast<std::size_t>(threads), 0.0);
  std::vector<double> nll_comp(static_cast<std::size_t>(threads), 0.0);
  std::vector<int> sat_local(static_cast<std::size_t>(threads), 0);
  std::vector<int> multi_local(static_cast<std::size_t>(threads), 0);
  std::vector<std::vector<double>> grad_local(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> grad_comp(static_cast<std::size_t>(threads));
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) reduction(|:invalid) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    double local_nll = 0.0, local_nll_c = 0.0;
    int local_sat = 0;
    int local_multi = 0;

    // Per-thread scratch buffers allocated once outside the cluster loop.
    std::vector<double> eta_fix(static_cast<std::size_t>(max_nj));
    std::vector<double> inv_phi(static_cast<std::size_t>(max_nj));
    std::vector<double> eta_b(static_cast<std::size_t>(max_nj));
    std::vector<double> s_mu(static_cast<std::size_t>(max_nj));
    std::vector<double> iinfo(static_cast<std::size_t>(max_nj));
    std::vector<double> zjcs(static_cast<std::size_t>(max_nj * Q));
    std::vector<double> avec(static_cast<std::size_t>(K));
    std::vector<double> smu_buf(need_grad ? static_cast<std::size_t>(max_nj * K) : 0);
    std::vector<double> sphi_buf(need_grad ? static_cast<std::size_t>(max_nj * K) : 0);
    std::vector<double> bnodes((need_grad || need_aghq_moments) ? static_cast<std::size_t>(K * Q) : 0);
    std::vector<double> w_smu(need_grad ? static_cast<std::size_t>(max_nj) : 0);
    std::vector<double> w_sphi(need_grad ? static_cast<std::size_t>(max_nj) : 0);
    std::vector<double> g_acc(need_grad ? static_cast<std::size_t>(dim) : 0, 0.0);
    std::vector<double> g_comp(need_grad ? static_cast<std::size_t>(dim) : 0, 0.0);
    std::vector<double> g_clust(need_grad ? static_cast<std::size_t>(dim) : 0, 0.0);
    std::vector<double> l2_buf(static_cast<std::size_t>(max_nj));
    std::vector<double> l3_buf(static_cast<std::size_t>(max_nj));
    std::vector<double> xi_buf(need_grad ? static_cast<std::size_t>(max_nj) : 0);
    std::vector<double> gkz(need_grad ? static_cast<std::size_t>(K * Q) : 0);
    std::vector<double> grid_h(Q == 1 ? 41 : (Q == 2 ? 21 * 21 : 0));

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword j = 0; j < J; ++j) {
      if (invalid) continue;

      const uword a = sp[j];
      const uword bb = sp[j + 1];
      const uword nj = bb - a;

      double cst = 0.0;
      bool ok_prep = true;
      bool at_risk = false;
      for (uword i = 0; i < nj; ++i) {
        const uword idx = a + i;
        const double yi = yp[idx];
        if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
          ok_prep = false;
          break;
        }
        if (!concave_eta_response(yi, Link)) at_risk = true;
        const double* xi = Xtp + idx * p;
        double em = 0.0;
        for (uword c = 0; c < p; ++c) em += xi[c] * beta[c];
        if (use_off_mu) em += omu[idx];

        const double* wi = Wtp + idx * r;
        double ep = 0.0;
        for (uword c = 0; c < r; ++c) ep += wi[c] * gamma[c];
        if (use_off_phi) ep += ophi[idx];

        if (!std::isfinite(em) || !std::isfinite(ep)) {
          ok_prep = false;
          break;
        }
        const double ep_c = clamp_eta_phi(ep);
        const double iphi = std::exp(-ep_c);
        if (!(iphi > 0.0) || !std::isfinite(iphi)) {
          ok_prep = false;
          break;
        }
        eta_fix[i] = em;
        inv_phi[i] = iphi;
        const double wt_i = use_weights ? wtp[idx] : 1.0;
        cst += wt_i * (-0.5 * (LOG_2PI + ep_c) - 1.5 * lyp[idx]);
      }
      if (!ok_prep) {
        invalid = 1;
        continue;
      }

      // Evaluate inner log-posterior kernel h(bv) up to constants independent of b.
      auto hval = [&](const double* bv, bool& ok) -> double {
        double s = cst;
        ok = true;
        for (uword i = 0; i < nj; ++i) {
          const uword idx = a + i;
          const double* zi = Ztp + idx * Q;
          double et = eta_fix[i];
          for (int c = 0; c < Q; ++c) et += zi[c] * bv[c];
          double mu = 0.0, dmu = 0.0;
          if (!mean_from_eta_t<Link>(et, mu, dmu)) {
            ok = false;
            return 0.0;
          }
          const double inv_u = 1.0 / (mu * (1.0 - mu));
          const double diff = yp[idx] - mu;
          const double dev = diff * diff * iyp[idx] * (inv_u * inv_u);
          const double wt_i = use_weights ? wtp[idx] : 1.0;
          const double term = -0.5 * wt_i * dev * inv_phi[i];
          if (!std::isfinite(term)) {
            ok = false;
            return 0.0;
          }
          s += term;
        }
        double quad = 0.0;
        for (int c = 0; c < Q; ++c) {
          double sq = 0.0;
          for (int d = 0; d < Q; ++d) sq += Sinv_arr[c * Q + d] * bv[d];
          quad += bv[c] * sq;
        }
        s -= 0.5 * quad;
        if (!std::isfinite(s)) {
          ok = false;
          return 0.0;
        }
        return s;
      };

      // Load warm start from Bhat_in (column-major J x Q).
      double b[Q];
      bool b_nonzero = false;
      for (int c = 0; c < Q; ++c) {
        b[c] = Bin_p[static_cast<std::size_t>(c) * J + j];
        if (b[c] != 0.0) b_nonzero = true;
      }

      const double b_zero[Q] = {};
      bool ok_zero = false;
      const double h_zero = hval(b_zero, ok_zero);
      bool ok_cur = false;
      double h0 = hval(b, ok_cur);
      if (b_nonzero && (!ok_cur || (!mode.local && ok_zero && h_zero > h0))) {
        for (int c = 0; c < Q; ++c) b[c] = 0.0;
        h0 = h_zero;
        ok_cur = ok_zero;
      }
      if (!ok_cur) {
        invalid = 1;
        continue;
      }

      // Score, observed curvature Q = -d2 h / db db' and Fisher curvature at b,
      // with per-observation weighted d^k l / d eta^k (k = 1, 2, 3) at the mode.
      double gmode[Q];
      double Qmat[Q * Q];
      double Qfmat[Q * Q];
      int sat_curv = 0;
      auto curv_at = [&]() -> bool {
        sat_curv = 0;
        for (int c = 0; c < Q; ++c) {
          double sb = 0.0;
          for (int d = 0; d < Q; ++d) sb += Sinv_arr[c * Q + d] * b[d];
          gmode[c] = -sb;
        }
        for (int idx_q = 0; idx_q < Q * Q; ++idx_q) {
          Qmat[idx_q] = Sinv_arr[idx_q];
          Qfmat[idx_q] = Sinv_arr[idx_q];
        }
        for (uword i = 0; i < nj; ++i) {
          const uword idx = a + i;
          const double* zi = Ztp + idx * Q;
          double et = eta_fix[i];
          for (int c = 0; c < Q; ++c) et += zi[c] * b[c];
          eta_b[i] = et;

          double mu = 0.0, dmu = 0.0, d2mu = 0.0, d3mu = 0.0;
          bool sat = false;
          if (!mean_deriv3_from_eta_t<Link>(et, mu, dmu, d2mu, d3mu, &sat)) return false;
          if (sat) ++sat_curv;
          const EtaDerivs ld = simplex_eta_derivs(yp[idx], iyp[idx], inv_phi[i],
                                                  mu, dmu, d2mu, d3mu);
          const double ii_i = simplex_fisher_eta_mu_fast(dmu, 1.0 / (mu * (1.0 - mu)),
                                                         inv_phi[i]);
          if (!std::isfinite(ld.l1) || !std::isfinite(ld.l2) ||
              !std::isfinite(ld.l3) || !std::isfinite(ii_i)) return false;

          const double wt_i = use_weights ? wtp[idx] : 1.0;
          s_mu[i] = wt_i * ld.l1;
          l2_buf[i] = wt_i * ld.l2;
          l3_buf[i] = wt_i * ld.l3;
          const double w_obs = -wt_i * ld.l2;
          const double w_fish = wt_i * ii_i;
          for (int c = 0; c < Q; ++c) {
            gmode[c] += zi[c] * s_mu[i];
            const double wo_zc = w_obs * zi[c];
            const double wf_zc = w_fish * zi[c];
            for (int d = c; d < Q; ++d) {
              Qmat[c * Q + d] += wo_zc * zi[d];
              Qfmat[c * Q + d] += wf_zc * zi[d];
            }
          }
        }
        for (int c = 0; c < Q; ++c) {
          for (int d = c + 1; d < Q; ++d) {
            Qmat[d * Q + c] = Qmat[c * Q + d];
            Qfmat[d * Q + c] = Qfmat[c * Q + d];
          }
        }
        return true;
      };

      // Local ascent from b: Fisher scoring, then Newton steps on the observed
      // curvature (on the Fisher curvature where Q is not positive definite).
      // True at a verified local maximum: Q positive definite, score at rounding.
      auto ascend = [&]() -> bool {
        for (int it = 0; it < inner_maxit; ++it) {
          double g[Q];
          for (int c = 0; c < Q; ++c) {
            double sb = 0.0;
            for (int d = 0; d < Q; ++d) sb += Sinv_arr[c * Q + d] * b[d];
            g[c] = -sb;
          }
          double Qf[Q * Q];
          for (int idx_q = 0; idx_q < Q * Q; ++idx_q) Qf[idx_q] = Sinv_arr[idx_q];

          for (uword i = 0; i < nj; ++i) {
            const uword idx = a + i;
            const double* zi = Ztp + idx * Q;
            double et = eta_fix[i];
            for (int c = 0; c < Q; ++c) et += zi[c] * b[c];

            double mu = 0.0, dmu = 0.0;
            if (!mean_from_eta_t<Link>(et, mu, dmu)) return false;
            const double inv_u = 1.0 / (mu * (1.0 - mu));
            const double inv_u3 = inv_u * inv_u * inv_u;
            const double yi = yp[idx];
            const double diff = yi - mu;
            const double P = diff * (mu * mu - 2.0 * mu * yi + yi);
            const double wt_i = use_weights ? wtp[idx] : 1.0;
            const double smu_i = wt_i * P * iyp[idx] * inv_phi[i] * inv_u3 * dmu;
            const double ii_i = wt_i * simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi[i]);

            for (int c = 0; c < Q; ++c) {
              g[c] += zi[c] * smu_i;
              const double w_zc = ii_i * zi[c];
              for (int d = c; d < Q; ++d) {
                Qf[c * Q + d] += w_zc * zi[d];
              }
            }
          }

          double gmax = 0.0;
          for (int c = 0; c < Q; ++c) {
            const double av = std::abs(g[c]);
            if (av > gmax) gmax = av;
          }
          if (!(gmax >= inner_tol)) break;

          for (int c = 0; c < Q; ++c) {
            for (int d = c + 1; d < Q; ++d) Qf[d * Q + c] = Qf[c * Q + d];
          }

          double delta[Q];
          if (!solve_spd_small<Q>(Qf, g, delta)) return false;

          double alpha = 1.0;
          bool accepted = false;
          double btry[Q];
          for (int hs = 0; hs < 30; ++hs) {
            for (int c = 0; c < Q; ++c) btry[c] = b[c] + alpha * delta[c];
            bool okn = false;
            const double h1 = hval(btry, okn);
            if (okn && h1 >= h0 - 1e-12) {
              for (int c = 0; c < Q; ++c) b[c] = btry[c];
              h0 = h1;
              accepted = true;
              break;
            }
            alpha *= 0.5;
          }
          if (!accepted) break;
        }

        // After curv_at(): Q positive definite, and the score relative to the
        // size of its terms (gscale) at or near rounding.
        auto mode_state = [&](bool& small_g, double& gmax, double& gscale) -> bool {
          gmax = 0.0;
          gscale = 1.0;
          for (int c = 0; c < Q; ++c) gmax = std::max(gmax, std::abs(gmode[c]));
          for (uword i = 0; i < nj; ++i) {
            const double* zi = Ztp + (a + i) * Q;
            double zmax = 0.0;
            for (int c = 0; c < Q; ++c) zmax = std::max(zmax, std::abs(zi[c]));
            gscale += std::abs(s_mu[i]) * zmax;
          }
          small_g = gmax <= 1e-7 * gscale;
          double Rtmp[Q * Q];
          return chol_small<Q>(Qmat, Rtmp);
        };
        for (int pol = 0; pol < 100; ++pol) {
          if (!curv_at()) return false;
          bool small_g = false;
          double gmax = 0.0, gscale = 1.0;
          const bool pd = mode_state(small_g, gmax, gscale);
          if (pd && gmax <= 1e-12 * gscale) return true;
          // Where Q is not positive definite, shift it by tau I until it is
          // (modified Newton), which follows directions of negative curvature.
          double Qs[Q * Q];
          for (int idx_q = 0; idx_q < Q * Q; ++idx_q) Qs[idx_q] = Qmat[idx_q];
          if (!pd) {
            double dmx = 0.0;
            for (int c = 0; c < Q; ++c) dmx = std::max(dmx, std::abs(Qmat[c * Q + c]));
            double tau = 1e-3 * dmx + 1e-8;
            bool shifted = false;
            for (int att = 0; att < 40 && !shifted; ++att, tau *= 4.0) {
              for (int c = 0; c < Q; ++c) Qs[c * Q + c] = Qmat[c * Q + c] + tau;
              double Rtmp[Q * Q];
              shifted = chol_small<Q>(Qs, Rtmp);
            }
            if (!shifted) {
              for (int idx_q = 0; idx_q < Q * Q; ++idx_q) Qs[idx_q] = Qfmat[idx_q];
            }
          }
          double delta[Q];
          if (!solve_spd_small<Q>(Qs, gmode, delta)) return pd && small_g;
          double dmax = 0.0, bmax = 0.0;
          for (int c = 0; c < Q; ++c) {
            dmax = std::max(dmax, std::abs(delta[c]));
            bmax = std::max(bmax, std::abs(b[c]));
          }
          // Converged when the Newton step is at the rounding level of b (this
          // is scale free, unlike the score under very small dispersion).
          if (pd && !(dmax > 1e-12 * (1.0 + bmax))) return true;
          const bool near_mode = pd && (small_g || dmax <= 1e-7 * (1.0 + bmax));
          // In the quadratic-convergence region take the full Newton step even
          // if rounding makes h appear to fall slightly.
          const bool tiny_pd = pd && dmax <= 1e-7 * (1.0 + bmax);
          // Newton steps may lose up to rounding in h; Fisher steps must ascend.
          const double h_floor = pd ? h0 - 1e-10 * (1.0 + std::abs(h0)) : h0;
          double alpha = 1.0;
          bool accepted = false;
          double btry[Q];
          for (int hs = 0; hs < 30; ++hs) {
            for (int c = 0; c < Q; ++c) btry[c] = b[c] + alpha * delta[c];
            bool okn = false;
            const double h1 = hval(btry, okn);
            if (okn && (tiny_pd || (pd ? h1 >= h_floor : h1 > h_floor))) {
              for (int c = 0; c < Q; ++c) b[c] = btry[c];
              h0 = h1;
              accepted = true;
              break;
            }
            alpha *= 0.5;
          }
          if (!accepted) {
            if (!curv_at()) return false;
            return near_mode;
          }
        }
        if (!curv_at()) return false;
        bool small_g = false;
        double gmax = 0.0, gscale = 1.0;
        return mode_state(small_g, gmax, gscale) && small_g;
      };

      bool have_mode = ascend();
      double h_mode = h0;
      double b_mode[Q];
      for (int c = 0; c < Q; ++c) b_mode[c] = b[c];
      // h0 always holds h at a valid point, a lower bound for the maximum.
      const double h_seen = h0;
      bool multi = false;

      // Where the conditional log-density may be multimodal (a response outside
      // the range where l is concave in eta) or the ascent failed, search for
      // the highest local maximum. Since dev >= 0, h(b) <= cst - |D^{-1} b|^2 / 2,
      // so every b with h(b) >= h_ref lies in the ball |t| <= R, b = D t,
      // R^2 = 2 (cst - h_ref).
      if ((at_risk && !mode.local) || !have_mode) {
        double h_ref = std::isfinite(h_seen) ? h_seen : -std::numeric_limits<double>::infinity();
        if (ok_zero) h_ref = std::max(h_ref, h_zero);
        const double R = std::sqrt(2.0 * std::max(cst - h_ref, 0.0));
        auto try_start = [&](const double* t) {
          for (int c = 0; c < Q; ++c) {
            double s = 0.0;
            for (int d = 0; d <= c; ++d) s += D_arr[c * Q + d] * t[d];
            b[c] = s;
          }
          bool okb = false;
          h0 = hval(b, okb);
          if (!okb) return;
          if (!ascend()) return;
          if (have_mode) {
            double dist = 0.0, bmx = 0.0;
            for (int c = 0; c < Q; ++c) {
              dist = std::max(dist, std::abs(b[c] - b_mode[c]));
              bmx = std::max(bmx, std::abs(b_mode[c]));
            }
            if (dist > 1e-4 * (1.0 + bmx)) multi = true;
          }
          if (!have_mode || h0 > h_mode + 1e-10 * (1.0 + std::abs(h_mode))) {
            have_mode = true;
            h_mode = h0;
            for (int c = 0; c < Q; ++c) b_mode[c] = b[c];
          }
        };
        if (std::isfinite(R)) {
          if constexpr (Q <= 2) {
            // Grid in t over the ball; ascents start from the best grid local maxima.
            const double ng_d = (Q == 1) ? std::min(41.0, 2.0 * std::ceil(R / 0.25) + 1.0)
                                         : std::min(21.0, 2.0 * std::ceil(R / 0.4) + 1.0);
            const int ng = std::max(1, static_cast<int>(ng_d));
            const double step = (ng > 1) ? 2.0 * R / (ng - 1) : 0.0;
            const int npts = (Q == 1) ? ng : ng * ng;
            const double ninf = -std::numeric_limits<double>::infinity();
            for (int k = 0; k < npts; ++k) {
              double t[Q];
              t[0] = -R + step * (k % ng);
              if constexpr (Q == 2) t[1] = -R + step * (k / ng);
              double tt = 0.0;
              for (int c = 0; c < Q; ++c) tt += t[c] * t[c];
              grid_h[static_cast<std::size_t>(k)] = ninf;
              if (tt > R * R * (1.0 + 1e-12)) continue;
              double bv[Q];
              for (int c = 0; c < Q; ++c) {
                double s = 0.0;
                for (int d = 0; d <= c; ++d) s += D_arr[c * Q + d] * t[d];
                bv[c] = s;
              }
              bool okg = false;
              const double hg = hval(bv, okg);
              if (okg) grid_h[static_cast<std::size_t>(k)] = hg;
            }
            // Up to three grid local maxima, highest first.
            int best_k[3] = {-1, -1, -1};
            for (int k = 0; k < npts; ++k) {
              const double hk = grid_h[static_cast<std::size_t>(k)];
              if (!std::isfinite(hk)) continue;
              const int kx = k % ng, ky = k / ng;
              bool is_max = true;
              for (int dy = (Q == 2 ? -1 : 0); dy <= (Q == 2 ? 1 : 0) && is_max; ++dy) {
                for (int dx = -1; dx <= 1 && is_max; ++dx) {
                  if (dx == 0 && dy == 0) continue;
                  const int nx = kx + dx, ny = ky + dy;
                  if (nx < 0 || nx >= ng || ny < 0 || (Q == 2 && ny >= ng)) continue;
                  if (grid_h[static_cast<std::size_t>(ny * ng + nx)] > hk) is_max = false;
                }
              }
              if (!is_max) continue;
              for (int slot = 0; slot < 3; ++slot) {
                if (best_k[slot] < 0 ||
                    hk > grid_h[static_cast<std::size_t>(best_k[slot])]) {
                  for (int mv = 2; mv > slot; --mv) best_k[mv] = best_k[mv - 1];
                  best_k[slot] = k;
                  break;
                }
              }
            }
            for (int slot = 0; slot < 3; ++slot) {
              if (best_k[slot] < 0) break;
              double t[Q];
              t[0] = -R + step * (best_k[slot] % ng);
              if constexpr (Q == 2) t[1] = -R + step * (best_k[slot] / ng);
              try_start(t);
            }
          } else {
            // Starts at the origin and at +-R/2 along each axis of t.
            double t[Q] = {};
            try_start(t);
            for (int c = 0; c < Q; ++c) {
              for (int sgn = -1; sgn <= 1; sgn += 2) {
                for (int d = 0; d < Q; ++d) t[d] = 0.0;
                t[c] = 0.5 * sgn * R;
                try_start(t);
              }
            }
          }
        }
      }

      if (multi) ++local_multi;
      bool ok_curv = false;
      if (have_mode) {
        for (int c = 0; c < Q; ++c) b[c] = b_mode[c];
        h0 = h_mode;
        ok_curv = curv_at();
      }
      double Rmat[Q * Q];
      ok_curv = ok_curv && chol_small<Q>(Qmat, Rmat);
      if (!ok_curv && mode.nan_failed) {
        const double nan_v = std::numeric_limits<double>::quiet_NaN();
        for (int c = 0; c < Q; ++c) {
          Bout_p[static_cast<std::size_t>(c) * J + j] = nan_v;
          if (aghq_mean_out != nullptr) (*aghq_mean_out)(j, c) = nan_v;
        }
        if (postvar_out != nullptr) postvar_out->slice(j).fill(nan_v);
        if (aghq_cov_out != nullptr) aghq_cov_out->slice(j).fill(nan_v);
        continue;
      }
      if (!ok_curv) {
        invalid = 1;
        continue;
      }
      local_sat += sat_curv;

      for (int c = 0; c < Q; ++c) {
        Bout_p[static_cast<std::size_t>(c) * J + j] = b[c];
      }

      // Cholesky factor R'R = Q of the observed curvature, formed above.
      double logdetQ = 0.0;
      for (int c = 0; c < Q; ++c) logdetQ += 2.0 * std::log(Rmat[c * Q + c]);

      double Cmat[Q * Q];
      if (!inv_upper_small<Q>(Rmat, Cmat)) {
        invalid = 1;
        continue;
      }

      if (postvar_out != nullptr) {
        for (int rr = 0; rr < Q; ++rr) {
          for (int cc = rr; cc < Q; ++cc) {
            double s = 0.0;
            for (int kk = cc; kk < Q; ++kk) s += Cmat[rr * Q + kk] * Cmat[cc * Q + kk];
            (*postvar_out)(rr, cc, j) = s;
            (*postvar_out)(cc, rr, j) = s;
          }
        }
      }

      // Scaled node basis Cs = sqrt(2) * C and ZjCs = Z_j * Cs.
      double Cs[Q * Q];
      for (int idx_q = 0; idx_q < Q * Q; ++idx_q) Cs[idx_q] = sqrt2 * Cmat[idx_q];
      for (uword i = 0; i < nj; ++i) {
        const double* zi = Ztp + (a + i) * Q;
        double* row_i = zjcs.data() + i * Q;
        for (int d = 0; d < Q; ++d) {
          double s = 0.0;
          for (int c = 0; c <= d; ++c) s += zi[c] * Cs[c * Q + d];
          row_i[d] = s;
        }
      }

      // Single AGHQ pass over K quadrature nodes.
      bool ok_nodes = true;
      double amax = -std::numeric_limits<double>::infinity();
      for (uword k = 0; k < K; ++k) {
        const double* tk = Trp + k * Q;
        double bk[Q];
        for (int c = 0; c < Q; ++c) {
          double s = b[c];
          for (int d = c; d < Q; ++d) s += Cs[c * Q + d] * tk[d];
          bk[c] = s;
        }
        if (need_grad || need_aghq_moments) {
          double* bdst = bnodes.data() + k * Q;
          for (int c = 0; c < Q; ++c) bdst[c] = bk[c];
        }

        double devsum = 0.0;
        double* smu_k = need_grad ? (smu_buf.data() + k * nj) : nullptr;
        double* sphi_k = need_grad ? (sphi_buf.data() + k * nj) : nullptr;
        double* gz_k = need_grad ? (gkz.data() + k * Q) : nullptr;
        if (need_grad) {
          for (int c = 0; c < Q; ++c) gz_k[c] = 0.0;
        }

        for (uword i = 0; i < nj; ++i) {
          const uword idx = a + i;
          const double* zci = zjcs.data() + i * Q;
          double et = eta_b[i];
          for (int d = 0; d < Q; ++d) et += zci[d] * tk[d];

          double mu = 0.0, dmu = 0.0;
          if (!mean_from_eta_t<Link>(et, mu, dmu)) {
            ok_nodes = false;
            break;
          }
          const double inv_u = 1.0 / (mu * (1.0 - mu));
          const double inv_u2 = inv_u * inv_u;
          const double yi = yp[idx];
          const double diff = yi - mu;
          const double dev = diff * diff * iyp[idx] * inv_u2;
          const double dev_iphi = dev * inv_phi[i];
          const double wt_i = use_weights ? wtp[idx] : 1.0;
          devsum += wt_i * dev_iphi;

          if (need_grad) {
            const double P = diff * (mu * mu - 2.0 * mu * yi + yi);
            const double sm = wt_i * P * iyp[idx] * inv_phi[i] * (inv_u2 * inv_u) * dmu;
            smu_k[i] = sm;
            sphi_k[i] = wt_i * (-0.5 + 0.5 * dev_iphi);
            const double* zi = Ztp + idx * Q;
            for (int c = 0; c < Q; ++c) gz_k[c] += sm * zi[c];
          }
        }
        if (!ok_nodes) break;

        double quad = 0.0;
        for (int c = 0; c < Q; ++c) {
          double sq = 0.0;
          for (int d = 0; d < Q; ++d) sq += Sinv_arr[c * Q + d] * bk[d];
          quad += bk[c] * sq;
        }
        const double ak = logWp[k] + t2p[k] + cst - 0.5 * devsum - 0.5 * quad;
        avec[k] = ak;
        if (ak > amax) amax = ak;
      }
      if (!ok_nodes || !std::isfinite(amax)) {
        invalid = 1;
        continue;
      }

      double sum_exp = 0.0;
      for (uword k = 0; k < K; ++k) sum_exp += std::exp(avec[k] - amax);
      const double lse = amax + std::log(sum_exp);
      const double loglik_j = half_q_log2 - 0.5 * logdetQ
                              - half_q_log2pi - 0.5 * logdetSigma + lse;
      if (!std::isfinite(loglik_j)) {
        invalid = 1;
        continue;
      }
      two_sum_acc(local_nll, local_nll_c, -loglik_j);

      if (need_aghq_moments) {
        double bmean[Q];
        for (int c = 0; c < Q; ++c) bmean[c] = 0.0;
        for (uword k = 0; k < K; ++k) {
          const double wk = std::exp(avec[k] - lse);
          if (wk <= 0.0) continue;
          const double* bk = bnodes.data() + k * Q;
          for (int c = 0; c < Q; ++c) bmean[c] += wk * bk[c];
        }
        double bcov[Q * Q];
        for (int idx_q = 0; idx_q < Q * Q; ++idx_q) bcov[idx_q] = 0.0;
        for (uword k = 0; k < K; ++k) {
          const double wk = std::exp(avec[k] - lse);
          if (wk <= 0.0) continue;
          const double* bk = bnodes.data() + k * Q;
          for (int c = 0; c < Q; ++c) {
            const double dc = bk[c] - bmean[c];
            const double wdc = wk * dc;
            for (int d = c; d < Q; ++d) bcov[c * Q + d] += wdc * (bk[d] - bmean[d]);
          }
        }
        for (int c = 0; c < Q; ++c) {
          (*aghq_mean_out)(j, static_cast<uword>(c)) = bmean[c];
          for (int d = c; d < Q; ++d) {
            (*aghq_cov_out)(static_cast<uword>(c), static_cast<uword>(d), j) = bcov[c * Q + d];
            (*aghq_cov_out)(static_cast<uword>(d), static_cast<uword>(c), j) = bcov[c * Q + d];
          }
        }
      }

      if (need_grad) {
        // Exact gradient of loglik_j = log|C| + log sum_k W_k e^{t_k't_k} e^{h(b_k)}
        // with nodes b_k = b_hat(theta) + sqrt(2) C(theta) t_k:
        //   sum_k w_k [d_theta h(b_k) + g_k' (d b_hat + sqrt(2) dC t_k)] - 0.5 d log|Q|.
        std::fill(w_smu.begin(), w_smu.begin() + static_cast<std::ptrdiff_t>(nj), 0.0);
        std::fill(w_sphi.begin(), w_sphi.begin() + static_cast<std::ptrdiff_t>(nj), 0.0);
        double Sbb[Q * Q];
        double bbar[Q], gbar[Q];
        double Gt[Q * Q], TB[Q * Q];
        for (int idx_q = 0; idx_q < Q * Q; ++idx_q) {
          Sbb[idx_q] = 0.0;
          Gt[idx_q] = 0.0;
          TB[idx_q] = 0.0;
        }
        for (int c = 0; c < Q; ++c) {
          bbar[c] = 0.0;
          gbar[c] = 0.0;
        }

        for (uword k = 0; k < K; ++k) {
          const double wk = std::exp(avec[k] - lse);
          if (wk <= 0.0) continue;
          const double* smu_k = smu_buf.data() + k * nj;
          const double* sphi_k = sphi_buf.data() + k * nj;
          for (uword i = 0; i < nj; ++i) {
            w_smu[i] += wk * smu_k[i];
            w_sphi[i] += wk * sphi_k[i];
          }
          const double* bk = bnodes.data() + k * Q;
          const double* gz_k = gkz.data() + k * Q;
          const double* tk = Trp + k * Q;
          for (int c = 0; c < Q; ++c) {
            const double wbc = wk * bk[c];
            for (int d = c; d < Q; ++d) Sbb[c * Q + d] += wbc * bk[d];
            bbar[c] += wbc;
            gbar[c] += wk * gz_k[c];
            const double wtc = wk * tk[c];
            for (int d = 0; d < Q; ++d) {
              Gt[c * Q + d] += wtc * gz_k[d];
              TB[c * Q + d] += wtc * bk[d];
            }
          }
        }
        for (int c = 0; c < Q; ++c) {
          for (int d = c + 1; d < Q; ++d) Sbb[d * Q + c] = Sbb[c * Q + d];
        }

        // gbar = sum_k w_k g_k and G = sqrt(2) sum_k w_k t_k g_k', where
        // g_k = Z_j' l'(eta_k) - Sigma^{-1} b_k is the b-score at node k.
        double Gm[Q * Q];
        for (int c = 0; c < Q; ++c) {
          double sb = 0.0;
          for (int d = 0; d < Q; ++d) sb += Sinv_arr[c * Q + d] * bbar[d];
          gbar[c] -= sb;
          for (int d = 0; d < Q; ++d) {
            double s = 0.0;
            for (int e = 0; e < Q; ++e) s += TB[c * Q + e] * Sinv_arr[e * Q + d];
            Gm[c * Q + d] = sqrt2 * (Gt[c * Q + d] - s);
          }
        }

        // With dC = -C Phi(C' dQ C)' (Cholesky derivative), the scale and
        // log|Q| terms equal <dQ, Xi>, Xi = -C (S + I/2) C', S = sym(low(G C)).
        double Am[Q * Q];
        for (int c = 0; c < Q; ++c) {
          for (int d = 0; d < Q; ++d) {
            double s = 0.0;
            for (int e = 0; e <= d; ++e) s += Gm[c * Q + e] * Cmat[e * Q + d];
            Am[c * Q + d] = s;
          }
        }
        double Em[Q * Q];
        for (int c = 0; c < Q; ++c) {
          Em[c * Q + c] = 0.5 * Am[c * Q + c] + 0.5;
          for (int d = 0; d < c; ++d) {
            Em[c * Q + d] = 0.5 * Am[c * Q + d];
            Em[d * Q + c] = 0.5 * Am[c * Q + d];
          }
        }
        double CE[Q * Q], Xi[Q * Q];
        for (int c = 0; c < Q; ++c) {
          for (int d = 0; d < Q; ++d) {
            double s = 0.0;
            for (int e = c; e < Q; ++e) s += Cmat[c * Q + e] * Em[e * Q + d];
            CE[c * Q + d] = s;
          }
        }
        for (int c = 0; c < Q; ++c) {
          for (int d = 0; d < Q; ++d) {
            double s = 0.0;
            for (int e = d; e < Q; ++e) s += CE[c * Q + e] * Cmat[d * Q + e];
            Xi[c * Q + d] = -s;
          }
        }

        // First pass: xi_i = z_i' Xi z_i, a_i = -l'''_i xi_i, v = sum_i a_i z_i.
        double vv[Q];
        for (int c = 0; c < Q; ++c) vv[c] = 0.0;
        for (uword i = 0; i < nj; ++i) {
          const double* zi = Ztp + (a + i) * Q;
          double xi = 0.0;
          for (int c = 0; c < Q; ++c) {
            double s = 0.0;
            for (int d = 0; d < Q; ++d) s += Xi[c * Q + d] * zi[d];
            xi += zi[c] * s;
          }
          xi_buf[i] = xi;
          const double ai = -l3_buf[i] * xi;
          for (int c = 0; c < Q; ++c) vv[c] += ai * zi[c];
        }

        // Adjoint of the implicit mode derivative d b_hat = Q^{-1} d2h/db dtheta:
        // u = Q^{-1} (gbar + v) = C C' (gbar + v).
        double rhs[Q], ct[Q], uu[Q];
        for (int c = 0; c < Q; ++c) rhs[c] = gbar[c] + vv[c];
        for (int c = 0; c < Q; ++c) {
          double s = 0.0;
          for (int e = 0; e <= c; ++e) s += Cmat[e * Q + c] * rhs[e];
          ct[c] = s;
        }
        for (int c = 0; c < Q; ++c) {
          double s = 0.0;
          for (int e = c; e < Q; ++e) s += Cmat[c * Q + e] * ct[e];
          uu[c] = s;
        }

        // Accumulate per-cluster negative gradient into g_clust, then two-sum.
        std::fill(g_clust.begin(), g_clust.end(), 0.0);
        for (uword i = 0; i < nj; ++i) {
          const uword idx = a + i;
          const double* zi = Ztp + idx * Q;
          double si = 0.0;
          for (int c = 0; c < Q; ++c) si += zi[c] * uu[c];
          const double ai = -l3_buf[i] * xi_buf[i];
          const double cb = w_smu[i] + ai + l2_buf[i] * si;
          const double cg = w_sphi[i] + l2_buf[i] * xi_buf[i] - s_mu[i] * si;
          const double* xi = Xtp + idx * p;
          const double* wi = Wtp + idx * r;
          for (uword c = 0; c < p; ++c) g_clust[c] -= xi[c] * cb;
          for (uword c = 0; c < r; ++c) g_clust[p + c] -= wi[c] * cg;
        }

        // Omega gradient: fixed-node part (Sigma^{-1} S_bb - I) Sigma^{-1} D plus
        // <d Sigma^{-1}, Xw> = -2 <dD, Sigma^{-1} Xw Sigma^{-1} D>, Xw = Xi - sym(u b').
        double Xw[Q * Q];
        for (int c = 0; c < Q; ++c) {
          for (int d = 0; d < Q; ++d) {
            Xw[c * Q + d] = Xi[c * Q + d] - 0.5 * (uu[c] * b[d] + uu[d] * b[c]);
          }
        }
        double T1[Q * Q];
        for (int rr = 0; rr < Q; ++rr) {
          for (int cc = 0; cc < Q; ++cc) {
            double s = 0.0;
            for (int kk = 0; kk < Q; ++kk) s += Sinv_arr[rr * Q + kk] * Xw[kk * Q + cc];
            T1[rr * Q + cc] = s;
          }
        }
        double A_mat[Q * Q];
        for (int rr = 0; rr < Q; ++rr) {
          for (int cc = 0; cc < Q; ++cc) {
            double s = ((rr == cc) ? -1.0 : 0.0) - 2.0 * T1[rr * Q + cc];
            for (int kk = 0; kk < Q; ++kk) s += Sinv_arr[rr * Q + kk] * Sbb[kk * Q + cc];
            A_mat[rr * Q + cc] = s;
          }
        }
        double M_mat[Q * Q];
        for (int rr = 0; rr < Q; ++rr) {
          for (int cc = 0; cc < Q; ++cc) {
            double s = 0.0;
            for (int kk = 0; kk < Q; ++kk) s += A_mat[rr * Q + kk] * SinvD[kk * Q + cc];
            M_mat[rr * Q + cc] = s;
          }
        }
        uword oidx = p + r;
        for (int cc = 0; cc < Q; ++cc) {
          g_clust[oidx++] = -(D_arr[cc * Q + cc] * M_mat[cc * Q + cc]);
          for (int rr = cc + 1; rr < Q; ++rr) {
            g_clust[oidx++] = -M_mat[rr * Q + cc];
          }
        }

        for (uword c = 0; c < dim; ++c) {
          two_sum_acc(g_acc[c], g_comp[c], g_clust[c]);
        }
      }
    }

    const std::size_t utid = static_cast<std::size_t>(tid);
    nll_local[utid] = local_nll;
    nll_comp[utid] = local_nll_c;
    sat_local[utid] = local_sat;
    multi_local[utid] = local_multi;
    if (need_grad) {
      grad_local[utid] = std::move(g_acc);
      grad_comp[utid] = std::move(g_comp);
    }
  }

  if (invalid != 0) return fail();

  double nll = 0.0, nll_c = 0.0;
  for (std::size_t t = 0; t < nll_local.size(); ++t) {
    two_sum_acc(nll, nll_c, nll_local[t]);
    nll_c += nll_comp[t];
  }
  nll += nll_c;

  int n_saturated = 0;
  for (const int v : sat_local) n_saturated += v;
  int n_multi = 0;
  for (const int v : multi_local) n_multi += v;

  vec grad(dim, arma::fill::zeros);
  if (need_grad) {
    vec grad_c(dim, arma::fill::zeros);
    for (std::size_t t = 0; t < grad_local.size(); ++t) {
      if (grad_local[t].empty()) continue;
      for (uword c = 0; c < dim; ++c) {
        two_sum_acc(grad[c], grad_c[c], grad_local[t][c]);
        grad_c[c] += grad_comp[t][c];
      }
    }
    grad += grad_c;
  }

  if (!std::isfinite(nll) || (need_grad && !grad.is_finite())) return fail();
  return EvalResult{nll, std::move(grad), true, n_saturated, n_multi};
}

// ---------------------------------------------------------------------------
// Generic fallback AGHQ evaluator for q > 3.
// ---------------------------------------------------------------------------
EvalResult mixed_core_generic(
    const vec& theta, const vec& y, const vec& log_yv, const vec& inv_yv,
    const mat& X, const mat& Z, const mat& W,
    const uvec& starts, const int q, const int mean_link,
    const mat& T, const vec& logW, const vec& t2,
    const int n_threads, const int inner_maxit, const double inner_tol,
    const bool need_grad, const mat& Bhat_in, mat& Bhat_out,
    const vec& off_mu, const vec& off_phi,
    arma::cube* postvar_out = nullptr,
    const vec& weights = vec(),
    mat* aghq_mean_out = nullptr,
    arma::cube* aghq_cov_out = nullptr,
    const ModeOpts& mode = ModeOpts()) {

  const uword N = y.n_elem;
  const uword p = X.n_cols;
  const uword r = W.n_cols;
  const uword m = static_cast<uword>(q) * (q + 1) / 2;
  const uword dim = p + r + m;
  const uword J = starts.n_elem - 1;
  const uword K = T.n_rows;
  const bool use_off_mu = (off_mu.n_elem == N);
  const bool use_off_phi = (off_phi.n_elem == N);
  const bool use_weights = (weights.n_elem == N);
  const bool need_aghq_moments = (aghq_mean_out != nullptr && aghq_cov_out != nullptr);

  auto fail = [&]() {
    return EvalResult{std::numeric_limits<double>::infinity(),
                      vec(dim, arma::fill::zeros), false, 0};
  };

  if (theta.n_elem != dim) return fail();

  const vec beta = theta.head(p);
  const vec gamma = theta.subvec(p, p + r - 1);
  const vec omega = theta.tail(m);

  const mat D = build_D(omega, q);
  if (!D.is_finite()) return fail();
  for (int c = 0; c < q; ++c) {
    if (!(D(c, c) > 0.0) || !std::isfinite(D(c, c))) return fail();
  }
  mat Dinv;
  if (!arma::inv(Dinv, arma::trimatl(D))) return fail();
  const mat Sigma_inv = Dinv.t() * Dinv;
  if (!Sigma_inv.is_finite()) return fail();
  const mat SinvD = Sigma_inv * D;

  double logdetSigma = 0.0;
  for (int c = 0; c < q; ++c) logdetSigma += 2.0 * std::log(D(c, c));
  if (!std::isfinite(logdetSigma)) return fail();

  const double sqrt2 = std::sqrt(2.0);
  const double half_q_log2 = 0.5 * q * LOG_2;
  const double half_q_log2pi = 0.5 * q * LOG_2PI;

  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(J), 4);
  std::vector<double> nll_local(static_cast<std::size_t>(threads), 0.0);
  std::vector<double> nll_comp(static_cast<std::size_t>(threads), 0.0);
  std::vector<int> sat_local(static_cast<std::size_t>(threads), 0);
  std::vector<int> multi_local(static_cast<std::size_t>(threads), 0);
  std::vector<vec> grad_local, grad_comp;
  if (need_grad) {
    grad_local.resize(static_cast<std::size_t>(threads));
    grad_comp.resize(static_cast<std::size_t>(threads));
  }
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) reduction(|:invalid) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    double local_nll = 0.0, local_nll_c = 0.0;
    int local_sat = 0;
    int local_multi = 0;
    vec lg(need_grad ? dim : 0, arma::fill::zeros);
    vec lg_c(need_grad ? dim : 0, arma::fill::zeros);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword j = 0; j < J; ++j) {
      if (invalid) continue;
      try {
        const uword a = starts[j];
        const uword bb = starts[j + 1];
        const uword nj = bb - a;

        const auto Xj = X.rows(a, bb - 1);
        const mat Zj = Z.rows(a, bb - 1);
        const auto Wj = W.rows(a, bb - 1);
        const auto yj = y.subvec(a, bb - 1);
        const auto lyj = log_yv.subvec(a, bb - 1);
        const auto iyj = inv_yv.subvec(a, bb - 1);

        vec eta_mu_fixed = Xj * beta;
        vec eta_phi = Wj * gamma;
        if (use_off_mu) eta_mu_fixed += off_mu.subvec(a, bb - 1);
        if (use_off_phi) eta_phi += off_phi.subvec(a, bb - 1);

        vec inv_phi(nj);
        double cst = 0.0;
        bool ok_prep = true;
        bool at_risk = false;
        for (uword i = 0; i < nj; ++i) {
          if (!(yj[i] > 0.0 && yj[i] < 1.0) || !std::isfinite(eta_mu_fixed[i]) ||
              !std::isfinite(eta_phi[i])) {
            ok_prep = false;
            break;
          }
          if (!concave_eta_response(yj[i], mean_link)) at_risk = true;
          const double ep_c = clamp_eta_phi(eta_phi[i]);
          inv_phi[i] = std::exp(-ep_c);
          const double wt_i = use_weights ? weights[a + i] : 1.0;
          cst += wt_i * (-0.5 * (LOG_2PI + ep_c) - 1.5 * lyj[i]);
        }
        if (!ok_prep) { invalid = 1; continue; }

        vec b = Bhat_in.row(j).t();
        auto hval = [&](const vec& bv, bool& ok) -> double {
          const vec eta = eta_mu_fixed + Zj * bv;
          double s = cst;
          ok = true;
          for (uword i = 0; i < nj; ++i) {
            double mu = 0.0, dmu = 0.0;
            if (!mean_from_eta(eta[i], mean_link, mu, dmu)) { ok = false; return 0.0; }
            const double inv_u = 1.0 / (mu * (1.0 - mu));
            const double diff = yj[i] - mu;
            const double dev = diff * diff * iyj[i] * (inv_u * inv_u);
            const double wt_i = use_weights ? weights[a + i] : 1.0;
            const double term = -0.5 * wt_i * dev * inv_phi[i];
            if (!std::isfinite(term)) { ok = false; return 0.0; }
            s += term;
          }
          s -= 0.5 * arma::dot(bv, Sigma_inv * bv);
          if (!std::isfinite(s)) { ok = false; return 0.0; }
          return s;
        };

        const vec b_zero(static_cast<uword>(q), arma::fill::zeros);
        bool ok_zero = false;
        const double h_zero = hval(b_zero, ok_zero);
        bool ok_cur = false;
        double h0 = hval(b, ok_cur);
        if (arma::abs(b).max() > 0.0 &&
            (!ok_cur || (!mode.local && ok_zero && h_zero > h0))) {
          b = b_zero;
          h0 = h_zero;
          ok_cur = ok_zero;
        }
        if (!ok_cur) { invalid = 1; continue; }

        // Score, observed and Fisher curvature at b, with weighted d^k l / d eta^k.
        vec eta_b(nj), l1(nj), l2(nj), l3(nj), Iinfo(nj);
        vec gmode(static_cast<uword>(q));
        mat Q(static_cast<uword>(q), static_cast<uword>(q));
        int sat_curv = 0;
        auto curv_at = [&]() -> bool {
          sat_curv = 0;
          eta_b = eta_mu_fixed + Zj * b;
          for (uword i = 0; i < nj; ++i) {
            double mu = 0.0, dmu = 0.0, d2mu = 0.0, d3mu = 0.0;
            bool sat = false;
            if (!mean_deriv3_from_eta(eta_b[i], mean_link, mu, dmu, d2mu, d3mu, &sat)) return false;
            if (sat) ++sat_curv;
            const EtaDerivs ld = simplex_eta_derivs(yj[i], iyj[i], inv_phi[i],
                                                    mu, dmu, d2mu, d3mu);
            const double ii = simplex_fisher_eta_mu_fast(dmu, 1.0 / (mu * (1.0 - mu)), inv_phi[i]);
            if (!std::isfinite(ld.l1) || !std::isfinite(ld.l2) ||
                !std::isfinite(ld.l3) || !std::isfinite(ii)) return false;
            const double wt_i = use_weights ? weights[a + i] : 1.0;
            l1[i] = wt_i * ld.l1;
            l2[i] = wt_i * ld.l2;
            l3[i] = wt_i * ld.l3;
            Iinfo[i] = wt_i * ii;
          }
          gmode = Zj.t() * l1 - Sigma_inv * b;
          Q = arma::symmatu(Sigma_inv - Zj.t() * (Zj.each_col() % l2));
          return gmode.is_finite() && Q.is_finite();
        };

        // After curv_at(): Q positive definite, and the score relative to the
        // size of its terms at or near rounding.
        auto mode_state = [&](bool& small_g, double& gmax) -> bool {
          gmax = arma::abs(gmode).max();
          const double gscale = 1.0 + arma::dot(arma::abs(l1), arma::max(arma::abs(Zj), 1));
          small_g = gmax <= 1e-7 * gscale;
          mat Rtmp;
          return arma::chol(Rtmp, Q);
        };

        // Local ascent from b: Fisher scoring, then Newton steps on the observed
        // curvature (Fisher curvature where Q is not positive definite).
        auto ascend = [&]() -> bool {
          for (int it = 0; it < inner_maxit; ++it) {
            const vec eta = eta_mu_fixed + Zj * b;
            vec s_mu(nj), Iinfo_f(nj);
            for (uword i = 0; i < nj; ++i) {
              double mu = 0.0, dmu = 0.0;
              if (!mean_from_eta(eta[i], mean_link, mu, dmu)) return false;
              const double inv_u = 1.0 / (mu * (1.0 - mu));
              const double diff = yj[i] - mu;
              const double Pterm = diff * (mu * mu - 2.0 * mu * yj[i] + yj[i]);
              const double wt_i = use_weights ? weights[a + i] : 1.0;
              s_mu[i] = wt_i * Pterm * iyj[i] * inv_phi[i] * (inv_u * inv_u * inv_u) * dmu;
              Iinfo_f[i] = wt_i * simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi[i]);
            }
            const vec g = Zj.t() * s_mu - Sigma_inv * b;
            if (!(arma::abs(g).max() >= inner_tol)) break;

            mat Qf = arma::symmatu(Sigma_inv + Zj.t() * (Zj.each_col() % Iinfo_f));
            vec delta;
            if (!arma::solve(delta, Qf, g, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) {
              return false;
            }
            double alpha = 1.0;
            bool accepted = false;
            for (int hs = 0; hs < 30; ++hs) {
              const vec btry = b + alpha * delta;
              bool okn = false;
              const double h1 = hval(btry, okn);
              if (okn && h1 >= h0 - 1e-12) {
                b = btry;
                h0 = h1;
                accepted = true;
                break;
              }
              alpha *= 0.5;
            }
            if (!accepted) break;
          }

          for (int pol = 0; pol < 100; ++pol) {
            if (!curv_at()) return false;
            bool small_g = false;
            double gmax = 0.0;
            const bool pd = mode_state(small_g, gmax);
            const double gscale = 1.0 + arma::dot(arma::abs(l1), arma::max(arma::abs(Zj), 1));
            if (pd && gmax <= 1e-12 * gscale) return true;
            // Modified Newton: shift Q by tau I where it is not positive definite.
            mat Qs = Q;
            if (!pd) {
              double tau = 1e-3 * arma::abs(Q.diag()).max() + 1e-8;
              bool shifted = false;
              mat Rtmp;
              for (int att = 0; att < 40 && !shifted; ++att, tau *= 4.0) {
                Qs = Q;
                Qs.diag() += tau;
                shifted = arma::chol(Rtmp, Qs);
              }
              if (!shifted) Qs = arma::symmatu(Sigma_inv + Zj.t() * (Zj.each_col() % Iinfo));
            }
            vec delta;
            if (!arma::solve(delta, Qs, gmode,
                             arma::solve_opts::likely_sympd + arma::solve_opts::no_approx) ||
                !delta.is_finite()) {
              return pd && small_g;
            }
            // Converged when the Newton step is at the rounding level of b.
            const double dmax = arma::abs(delta).max();
            const double bmax = arma::abs(b).max();
            if (pd && !(dmax > 1e-12 * (1.0 + bmax))) return true;
            const bool near_mode = pd && (small_g || dmax <= 1e-7 * (1.0 + bmax));
            // In the quadratic-convergence region take the full Newton step even
            // if rounding makes h appear to fall slightly.
            const bool tiny_pd = pd && dmax <= 1e-7 * (1.0 + bmax);
            // Newton steps may lose up to rounding in h; Fisher steps must ascend.
            const double h_floor = pd ? h0 - 1e-10 * (1.0 + std::abs(h0)) : h0;
            double alpha = 1.0;
            bool accepted = false;
            for (int hs = 0; hs < 30; ++hs) {
              const vec btry = b + alpha * delta;
              bool okn = false;
              const double h1 = hval(btry, okn);
              if (okn && (tiny_pd || (pd ? h1 >= h_floor : h1 > h_floor))) {
                b = btry;
                h0 = h1;
                accepted = true;
                break;
              }
              alpha *= 0.5;
            }
            if (!accepted) {
              if (!curv_at()) return false;
              return near_mode;
            }
          }
          if (!curv_at()) return false;
          bool small_g = false;
          double gmax = 0.0;
          return mode_state(small_g, gmax) && small_g;
        };

        bool have_mode = ascend();
        double h_mode = h0;
        vec b_mode = b;
        const double h_seen = h0;
        bool multi = false;

        // Possible multimodality (see mixed_core_q): ascents from the origin and
        // from +-R/2 along each axis of t, b = D t, keeping the highest maximum.
        if ((at_risk && !mode.local) || !have_mode) {
          double h_ref = std::isfinite(h_seen) ? h_seen : -std::numeric_limits<double>::infinity();
          if (ok_zero) h_ref = std::max(h_ref, h_zero);
          const double R = std::sqrt(2.0 * std::max(cst - h_ref, 0.0));
          auto try_start = [&](const vec& t) {
            b = D * t;
            bool okb = false;
            h0 = hval(b, okb);
            if (!okb) return;
            if (!ascend()) return;
            if (have_mode &&
                arma::abs(b - b_mode).max() > 1e-4 * (1.0 + arma::abs(b_mode).max())) {
              multi = true;
            }
            if (!have_mode || h0 > h_mode + 1e-10 * (1.0 + std::abs(h_mode))) {
              have_mode = true;
              h_mode = h0;
              b_mode = b;
            }
          };
          if (std::isfinite(R)) {
            vec t(static_cast<uword>(q), arma::fill::zeros);
            try_start(t);
            for (int c = 0; c < q; ++c) {
              for (int sgn = -1; sgn <= 1; sgn += 2) {
                t.zeros();
                t[c] = 0.5 * sgn * R;
                try_start(t);
              }
            }
          }
        }

        if (multi) ++local_multi;
        bool ok_curv = false;
        if (have_mode) {
          b = b_mode;
          h0 = h_mode;
          ok_curv = curv_at();
        }
        // Cholesky factor R'R = Q of the observed curvature at the mode.
        mat R;
        ok_curv = ok_curv && arma::chol(R, Q);
        if (!ok_curv && mode.nan_failed) {
          Bhat_out.row(j).fill(arma::datum::nan);
          if (aghq_mean_out != nullptr) aghq_mean_out->row(j).fill(arma::datum::nan);
          if (postvar_out != nullptr) postvar_out->slice(j).fill(arma::datum::nan);
          if (aghq_cov_out != nullptr) aghq_cov_out->slice(j).fill(arma::datum::nan);
          continue;
        }
        if (!ok_curv) { invalid = 1; continue; }
        local_sat += sat_curv;
        Bhat_out.row(j) = b.t();

        double logdetQ = 0.0;
        for (int d = 0; d < q; ++d) logdetQ += 2.0 * std::log(R(d, d));
        mat C;
        if (!arma::inv(C, arma::trimatu(R))) { invalid = 1; continue; }
        C = arma::trimatu(C);
        if (postvar_out != nullptr) {
          postvar_out->slice(j) = C * C.t();
        }

        const mat Cs = sqrt2 * C;
        const mat ZjCs = Zj * Cs;

        vec avec(K);
        mat Bnodes(q, K);
        mat Smu, Sphi;
        if (need_grad) { Smu.set_size(nj, K); Sphi.set_size(nj, K); }
        bool ok_nodes = true;
        for (uword k = 0; k < K; ++k) {
          const vec tk = T.row(k).t();
          const vec bk = b + Cs * tk;
          Bnodes.col(k) = bk;
          const vec eta = eta_b + ZjCs * tk;
          double devsum = 0.0;
          for (uword i = 0; i < nj; ++i) {
            double mu = 0.0, dmu = 0.0;
            if (!mean_from_eta(eta[i], mean_link, mu, dmu)) { ok_nodes = false; break; }
            const double inv_u = 1.0 / (mu * (1.0 - mu));
            const double inv_u2 = inv_u * inv_u;
            const double diff = yj[i] - mu;
            const double dev = diff * diff * iyj[i] * inv_u2;
            const double dev_iphi = dev * inv_phi[i];
            const double wt_i = use_weights ? weights[a + i] : 1.0;
            devsum += wt_i * dev_iphi;
            if (need_grad) {
              const double Pterm = diff * (mu * mu - 2.0 * mu * yj[i] + yj[i]);
              Smu(i, k) = wt_i * Pterm * iyj[i] * inv_phi[i] * (inv_u2 * inv_u) * dmu;
              Sphi(i, k) = wt_i * (-0.5 + 0.5 * dev_iphi);
            }
          }
          if (!ok_nodes) break;
          const double quad = 0.5 * arma::dot(bk, Sigma_inv * bk);
          avec[k] = logW[k] + t2[k] + cst - 0.5 * devsum - quad;
        }
        if (!ok_nodes) { invalid = 1; continue; }

        const double lse = log_sum_exp(avec);
        const double loglik_j = half_q_log2 - 0.5 * logdetQ
                                - half_q_log2pi - 0.5 * logdetSigma + lse;
        if (!std::isfinite(loglik_j)) { invalid = 1; continue; }
        two_sum_acc(local_nll, local_nll_c, -loglik_j);

        if (need_aghq_moments) {
          const vec Wjk = arma::exp(avec - lse);
          vec bmean = Bnodes * Wjk;
          mat bcov(static_cast<uword>(q), static_cast<uword>(q), arma::fill::zeros);
          for (uword k = 0; k < K; ++k) {
            const double wk = Wjk[k];
            if (wk <= 0.0) continue;
            const vec diff_b = Bnodes.col(k) - bmean;
            bcov += wk * (diff_b * diff_b.t());
          }
          aghq_mean_out->row(j) = bmean.t();
          aghq_cov_out->slice(j) = 0.5 * (bcov + bcov.t());
        }

        if (need_grad) {
          // Exact gradient of the K-point AGHQ term (see mixed_core_q).
          const vec Wjk = arma::exp(avec - lse);
          const vec wsmu = Smu * Wjk;
          const vec wsphi = Sphi * Wjk;
          mat Sbb(q, q, arma::fill::zeros);
          for (uword k = 0; k < K; ++k) {
            const double wk = Wjk[k];
            if (wk <= 0.0) continue;
            Sbb += wk * (Bnodes.col(k) * Bnodes.col(k).t());
          }
          // Node scores g_k = Z_j' l'(eta_k) - Sigma^{-1} b_k (q x K).
          const mat Gk = Zj.t() * Smu - Sigma_inv * Bnodes;
          const vec gbar = Gk * Wjk;
          const mat Gm = sqrt2 * (T.t() * (Gk.each_row() % Wjk.t()).t());
          const mat Am = Gm * C;
          mat Em = 0.5 * arma::trimatl(Am, -1);
          Em = Em + Em.t();
          Em.diag() = 0.5 * Am.diag() + 0.5;
          const mat Xi = -(C * Em * C.t());
          const vec xi = arma::sum((Zj * Xi) % Zj, 1);
          const vec av = -(l3 % xi);
          const vec uu = C * (C.t() * (gbar + Zj.t() * av));
          const vec su = Zj * uu;
          const vec gbeta = Xj.t() * (wsmu + av + l2 % su);
          const vec ggamma = Wj.t() * (wsphi + l2 % xi - l1 % su);
          const mat Xw = Xi - 0.5 * (uu * b.t() + b * uu.t());
          const mat Mmat = (Sigma_inv * Sbb - arma::eye<mat>(q, q) - 2.0 * Sigma_inv * Xw) * SinvD;
          vec gomega(m);
          int oidx = 0;
          for (int c = 0; c < q; ++c) {
            gomega[oidx++] = D(c, c) * Mmat(c, c);
            for (int rr = c + 1; rr < q; ++rr) gomega[oidx++] = Mmat(rr, c);
          }

          for (uword c = 0; c < p; ++c) two_sum_acc(lg[c], lg_c[c], -gbeta[c]);
          for (uword c = 0; c < r; ++c) two_sum_acc(lg[p + c], lg_c[p + c], -ggamma[c]);
          for (uword c = 0; c < m; ++c) two_sum_acc(lg[p + r + c], lg_c[p + r + c], -gomega[c]);
        }
      } catch (...) {
        invalid = 1;
      }
    }

    const std::size_t utid = static_cast<std::size_t>(tid);
    nll_local[utid] = local_nll;
    nll_comp[utid] = local_nll_c;
    sat_local[utid] = local_sat;
    multi_local[utid] = local_multi;
    if (need_grad) {
      grad_local[utid] = std::move(lg);
      grad_comp[utid] = std::move(lg_c);
    }
  }

  if (invalid != 0) return fail();

  double nll = 0.0, nll_c = 0.0;
  for (std::size_t t = 0; t < nll_local.size(); ++t) {
    two_sum_acc(nll, nll_c, nll_local[t]);
    nll_c += nll_comp[t];
  }
  nll += nll_c;

  int n_saturated = 0;
  for (const int v : sat_local) n_saturated += v;
  int n_multi = 0;
  for (const int v : multi_local) n_multi += v;

  vec grad(dim, arma::fill::zeros);
  if (need_grad) {
    vec grad_c(dim, arma::fill::zeros);
    for (std::size_t t = 0; t < grad_local.size(); ++t) {
      if (grad_local[t].n_elem != dim) continue;
      for (uword c = 0; c < dim; ++c) {
        two_sum_acc(grad[c], grad_c[c], grad_local[t][c]);
        grad_c[c] += grad_comp[t][c];
      }
    }
    grad += grad_c;
  }

  if (!std::isfinite(nll) || (need_grad && !grad.is_finite())) return fail();
  return EvalResult{nll, std::move(grad), true, n_saturated, n_multi};
}

// Precomputed workspace shared across evaluations in a fit / Hessian call.
struct MixedCache {
  vec log_yv;
  vec inv_yv;
  mat Xt;
  mat Zt;
  mat Wt;
  mat T;
  std::vector<double> T_row;
  vec logW;
  vec t2;
  uword max_nj = 0;
  bool use_fast = false;
};

inline MixedCache build_mixed_cache(
    const vec& y, const mat& X, const mat& Z, const mat& W,
    const uvec& starts, const int q, const int nAGQ, const int n_threads) {

  MixedCache mc;
  make_mixed_yv_cache(y, mc.log_yv, mc.inv_yv, n_threads);
  build_tensor(nAGQ, q, mc.T, mc.logW, mc.t2);
  mc.max_nj = max_cluster_size(starts);
  mc.use_fast = (q >= 1 && q <= 3);
  if (mc.use_fast) {
    mc.Xt = X.t();
    mc.Zt = Z.t();
    mc.Wt = W.t();
    mc.T_row = make_T_rowmajor(mc.T);
  }
  return mc;
}

template <int Q>
inline EvalResult dispatch_link_q(
    const vec& theta, const vec& y, const MixedCache& mc,
    const uvec& starts, const int mean_link,
    const int n_threads, const int inner_maxit, const double inner_tol,
    const bool need_grad, const mat& Bhat_in, mat& Bhat_out,
    const vec& off_mu, const vec& off_phi, arma::cube* postvar_out,
    const vec& weights, mat* aghq_mean_out, arma::cube* aghq_cov_out,
    const ModeOpts& mode) {

  switch (mean_link) {
    case LOGIT:
      return mixed_core_q<Q, LOGIT>(theta, y, mc.log_yv, mc.inv_yv,
                                    mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                    mc.T_row, mc.logW, mc.t2, n_threads,
                                    inner_maxit, inner_tol, need_grad,
                                    Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                    weights, aghq_mean_out, aghq_cov_out, mode);
    case PROBIT:
      return mixed_core_q<Q, PROBIT>(theta, y, mc.log_yv, mc.inv_yv,
                                     mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                     mc.T_row, mc.logW, mc.t2, n_threads,
                                     inner_maxit, inner_tol, need_grad,
                                     Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                     weights, aghq_mean_out, aghq_cov_out, mode);
    case CLOGLOG:
      return mixed_core_q<Q, CLOGLOG>(theta, y, mc.log_yv, mc.inv_yv,
                                      mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                      mc.T_row, mc.logW, mc.t2, n_threads,
                                      inner_maxit, inner_tol, need_grad,
                                      Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                      weights, aghq_mean_out, aghq_cov_out, mode);
    case NEGLOG:
      return mixed_core_q<Q, NEGLOG>(theta, y, mc.log_yv, mc.inv_yv,
                                     mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                     mc.T_row, mc.logW, mc.t2, n_threads,
                                     inner_maxit, inner_tol, need_grad,
                                     Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                     weights, aghq_mean_out, aghq_cov_out, mode);
    case CAUCHIT:
      return mixed_core_q<Q, CAUCHIT>(theta, y, mc.log_yv, mc.inv_yv,
                                      mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                      mc.T_row, mc.logW, mc.t2, n_threads,
                                      inner_maxit, inner_tol, need_grad,
                                      Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                      weights, aghq_mean_out, aghq_cov_out, mode);
    default:
      return EvalResult{std::numeric_limits<double>::infinity(),
                        vec(theta.n_elem, arma::fill::zeros), false, 0};
  }
}

inline EvalResult mixed_core_dispatch(
    const vec& theta, const vec& y,
    const mat& X, const mat& Z, const mat& W,
    const MixedCache& mc,
    const uvec& starts, const int q, const int mean_link,
    const int n_threads, const int inner_maxit, const double inner_tol,
    const bool need_grad, const mat& Bhat_in, mat& Bhat_out,
    const vec& off_mu, const vec& off_phi,
    arma::cube* postvar_out = nullptr,
    const vec& weights = vec(),
    mat* aghq_mean_out = nullptr,
    arma::cube* aghq_cov_out = nullptr,
    const ModeOpts& mode = ModeOpts()) {

  if ((off_mu.n_elem != 0 && off_mu.n_elem != y.n_elem) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != y.n_elem)) {
    Rcpp::stop("Offset length does not match the number of observations.");
  }

  if (q == 1) {
    return dispatch_link_q<1>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out, mode);
  }
  if (q == 2) {
    return dispatch_link_q<2>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out, mode);
  }
  if (q == 3) {
    return dispatch_link_q<3>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out, mode);
  }
  return mixed_core_generic(theta, y, mc.log_yv, mc.inv_yv, X, Z, W, starts, q,
                            mean_link, mc.T, mc.logW, mc.t2, n_threads,
                            inner_maxit, inner_tol, need_grad,
                            Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                            weights, aghq_mean_out, aghq_cov_out, mode);
}

} // namespace simplex_fast


namespace simplex_fast {
// Next to a singular Sigma the derivatives in log D(c, c) vanish with D(c, c),
// while their differences are dominated by rounding in Sigma^{-1}: rows of H for
// D(c, c) < exp(-6) without clear curvature are set to the limit, zero.
inline void zero_flat_rows(mat& H, const vec& theta, const int q) {
  uword i = theta.n_elem - static_cast<uword>(q * (q + 1) / 2);
  for (int c = 0; c < q; i += static_cast<uword>(q - c), ++c) {
    if (theta[i] < -6.0 && std::abs(H(i, i)) <= 0.5) {
      H.row(i).zeros();
      H.col(i).zeros();
    }
  }
}

// Newton decrement g'H^{-1}g and step -H^{-1}g. A singular Sigma makes H flat in
// the last n_omega (log-Cholesky) entries: where H is singular up to the rounding of
// its differences, directions within them with |slope| <= sqrt(grad_tol) are excluded.
// dec is NaN when H has negative curvature or any other flat direction.
inline double mixed_decrement(const vec& g, const mat& H, const double grad_tol,
                              const uword n_omega, vec* dir = nullptr) {
  const double nan_v = arma::datum::nan;
  const double full = spd_newton_decrement(g, H);
  vec d;
  if (std::isfinite(full) && arma::solve(d, H, -g, arma::solve_opts::no_approx)) {
    if (dir) *dir = d;
    return full;
  }
  vec lam;
  mat V;
  if (!H.is_finite() || !g.is_finite() || H.n_rows != g.n_elem ||
      !arma::eig_sym(lam, V, H)) return nan_v;
  const double flat = std::max(1e-4, 1e-6 * arma::abs(lam).max());
  const vec a = V.t() * g;
  double dec = 0.0;
  d.zeros(g.n_elem);
  for (uword i = 0; i < lam.n_elem; ++i) {
    if (lam[i] > flat) {
      dec += a[i] * a[i] / lam[i];
      d -= V.col(i) * (a[i] / lam[i]);
    } else {
      const double in_omega = arma::accu(arma::square(V.col(i).tail(n_omega)));
      if (lam[i] < -flat || in_omega < 0.99 ||
          std::abs(a[i]) > std::sqrt(grad_tol)) return nan_v;
    }
  }
  if (dir) *dir = d;
  return std::isfinite(dec) ? dec : nan_v;
}

// Final status of a mixed fit from the returned gradient g and, when given, the
// Hessian H of the minimized objective there (rule in converged_at()).
// `reason` replaces the default explanation of a stop that is not stationary.
inline void mixed_set_convergence(Rcpp::List& opt, const vec& g, const mat* H,
                                  const double grad_tol, const uword n_omega,
                                  const std::string& reason = std::string()) {
  const bool at_maxit = Rcpp::as<int>(opt["convergence"]) == 1;
  const double gmax = g.n_elem ? arma::abs(g).max() : 0.0;
  const double dec = H ? mixed_decrement(g, *H, grad_tol, n_omega) : arma::datum::nan;
  int code = 0;
  std::string why = converged_reason(dec, true);
  if (!converged_at(gmax, dec, grad_tol)) {
    code = at_maxit ? 1 : 2;
    why = at_maxit ? "Maximum number of iterations reached"
                   : "The optimizer stopped at a point that is not stationary";
    if (!reason.empty()) why = reason;
  }
  opt["convergence"] = code;
  opt["message"] = status_message(code, why, gmax, dec, H != nullptr);
}

// Hessian of the marginal NLL as central differences of its exact gradient,
// with modes warm-started read-only from B_base; false if a column fails.
// Rounding in Sigma^{-1} dominates the differences when a log D(c, c) is very
// negative; with `raise` it is moved to -7 if that leaves the objective unchanged.
inline bool mixed_fd_hessian(
    const vec& theta_in, const vec& y, const mat& X, const mat& Z, const mat& W,
    const MixedCache& mc, const uvec& starts, const int q, const int mean_link,
    const int n_threads, const int inner_maxit, const double inner_tol,
    const vec& off_mu, const vec& off_phi, const vec& weights,
    const mat& B_base, const double rel_step, mat& H,
    const bool raise = false) {
  const uword d = theta_in.n_elem;
  mat B_tmp(B_base.n_rows, B_base.n_cols, arma::fill::zeros);
  vec theta = theta_in;
  uword io = d - static_cast<uword>(q * (q + 1) / 2);
  for (int c = 0; raise && c < q; io += static_cast<uword>(q - c), ++c) {
    theta[io] = std::max(theta[io], -7.0);
  }
  if (arma::any(theta != theta_in)) {
    auto value_at = [&](const vec& th) {
      const auto res = mixed_core_dispatch(
          th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
          inner_maxit, inner_tol, false, B_base, B_tmp,
          off_mu, off_phi, nullptr, weights, nullptr, nullptr, ModeOpts{true, false});
      return res.valid ? res.nll : arma::datum::nan;
    };
    const double f_up = value_at(theta);
    const double f_in = value_at(theta_in);
    // The evaluation itself can fail at theta_in through the same rounding.
    if (!std::isfinite(f_up) ||
        (std::isfinite(f_in) && std::abs(f_up - f_in) > 1e-3)) theta = theta_in;
  }
  auto grad_at = [&](const vec& th, bool& ok) {
    const auto res = mixed_core_dispatch(
        th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol, true, B_base, B_tmp,
        off_mu, off_phi, nullptr, weights, nullptr, nullptr, ModeOpts{true, false});
    ok = res.valid && res.grad.is_finite();
    return res.grad;
  };
  H.zeros(d, d);
  for (uword jcol = 0; jcol < d; ++jcol) {
    Rcpp::checkUserInterrupt();
    double h = rel_step * std::max(1.0, std::abs(theta[jcol]));
    bool success = false;
    for (int attempt = 0; attempt < 12 && !success; ++attempt) {
      vec plus = theta, minus = theta;
      plus[jcol] += h;
      minus[jcol] -= h;
      bool okp = false, okm = false;
      const vec gp = grad_at(plus, okp);
      const vec gm = grad_at(minus, okm);
      if (okp && okm) {
        H.col(jcol) = (gp - gm) / (2.0 * h);
        success = true;
      } else {
        h *= 0.25;
      }
    }
    if (!success) return false;
  }
  H = 0.5 * (H + H.t());
  zero_flat_rows(H, theta, q);
  return true;
}
} // namespace simplex_fast

// Marginal negative log-likelihood and its exact gradient at theta (AGHQ).
// [[Rcpp::export]]
Rcpp::List simplex_mixed_eval_cpp(
    const arma::vec& theta, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const int n_threads = 1, const int inner_maxit = 50,
    const double inner_tol = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  simplex_fast::check_starts(starts, y.n_elem);
  const auto mc = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, nAGQ, n_threads);
  mat Bhat(starts.n_elem - 1, q, arma::fill::zeros);
  const auto res = simplex_fast::mixed_core_dispatch(
      theta, y, X, Z, W, mc, starts, q, mean_link, n_threads,
      inner_maxit, inner_tol, true, Bhat, Bhat, off_mu, off_phi, nullptr, weights);
  return List::create(
      Named("value") = res.nll,
      Named("gradient") = res.grad,
      Named("valid") = res.valid,
      Named("n_saturated") = res.n_saturated,
      Named("n_multimodal") = res.n_multimodal);
}


// Native BFGS on the marginal NLL with warm-started per-cluster modes that
// are never corrupted by rejected line-search trials.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_bfgs_cpp(
    const arma::vec& start, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const int maxit = 300, const double rel_tol = 1e-9,
    const double grad_tol = 1e-6, const int n_threads = 1,
    const int inner_maxit = 50, const double inner_tol = 1e-8,
    const bool trace = false,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  simplex_fast::check_starts(starts, y.n_elem);
  const auto mc = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, nAGQ, n_threads);
  const uword J = starts.n_elem - 1;

  mat Bhat_best(J, q, arma::fill::zeros);
  mat Bhat_cand(J, q, arma::fill::zeros);
  arma::cube postvar_best(q, q, J, arma::fill::zeros);
  arma::cube postvar_cand(q, q, J, arma::fill::zeros);
  double best_nll = std::numeric_limits<double>::infinity();
  int best_multi = 0;

  auto objective = [&](const vec& th) {
    auto res = simplex_fast::mixed_core_dispatch(
        th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol, true, Bhat_best, Bhat_cand,
        off_mu, off_phi, &postvar_cand, weights);
    if (res.valid && std::isfinite(res.nll) && res.nll <= best_nll) {
      best_nll = res.nll;
      best_multi = res.n_multimodal;
      Bhat_best.swap(Bhat_cand);
      postvar_best.swap(postvar_cand);
    }
    return res;
  };

  Rcpp::List out = simplex_fast::bfgs_minimize(
      start, objective, maxit, rel_tol, grad_tol, trace);

  // Everything reported is recomputed at the returned estimate, so the modes,
  // posterior covariances, gradient and objective belong to the same theta.
  vec par = Rcpp::as<vec>(out["par"]);
  vec g_fin = Rcpp::as<vec>(out["gradient"]);
  auto at_theta = [&](const vec& th, mat& B, arma::cube& pv) {
    return simplex_fast::mixed_core_dispatch(
        th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol, true, Bhat_best, B, off_mu, off_phi, &pv, weights);
  };
  auto adopt = [&](const vec& th, const simplex_fast::EvalResult& r,
                   const mat& B, const arma::cube& pv) {
    par = th;
    g_fin = r.grad;
    best_nll = r.nll;
    best_multi = r.n_multimodal;
    Bhat_best = B;
    postvar_best = pv;
    out["par"] = th;
    out["value"] = r.nll;
    out["gradient"] = r.grad;
    out["n_saturated"] = r.n_saturated;
  };
  mat B_th(J, q, arma::fill::zeros);
  arma::cube pv_th(q, q, J, arma::fill::zeros);
  const auto r_fin = at_theta(par, B_th, pv_th);
  if (!r_fin.valid || !std::isfinite(r_fin.nll)) {
    Rcpp::stop("The marginal likelihood could not be evaluated at the final estimate.");
  }
  adopt(par, r_fin, B_th, pv_th);

  // Hessian at the returned point, for the stationarity test of converged_at(),
  // and Newton refinement while max|g| or the decrement is above grad_tol.
  const uword n_omega = static_cast<uword>(q * (q + 1) / 2);
  mat H_fin;
  bool have_H = false;
  for (int it = 0; it < 4; ++it) {
    have_H = simplex_fast::mixed_fd_hessian(
        par, y, X, Z, W, mc, starts, q, mean_link, n_threads, inner_maxit,
        std::min(inner_tol, 1e-10), off_mu, off_phi, weights, Bhat_best, 1e-5, H_fin);
    vec dir;
    const double dec = have_H ? simplex_fast::mixed_decrement(g_fin, H_fin, grad_tol, n_omega, &dir)
                              : arma::datum::nan;
    if (it == 3 || !(dec > grad_tol * grad_tol) ||
        (arma::abs(g_fin).max() <= grad_tol && dec <= grad_tol)) break;
    bool accepted = false;
    for (double step = 1.0; step > 1e-3 && !accepted; step *= 0.5) {
      const vec cand = par + step * dir;
      const auto r = at_theta(cand, B_th, pv_th);
      // Near the optimum rounding hides the decrease, so the gradient decides.
      if (r.valid && r.nll <= best_nll + 1e-12 * (1.0 + std::abs(best_nll)) &&
          (r.nll < best_nll - 0.1 * step * dec ||
           arma::abs(r.grad).max() < arma::abs(g_fin).max())) {
        adopt(cand, r, B_th, pv_th);
        have_H = false;
        accepted = true;
      }
    }
    if (!accepted) break;
  }
  simplex_fast::mixed_set_convergence(out, g_fin, have_H ? &H_fin : nullptr, grad_tol, n_omega);
  // With a log D(c, c) below -7 the caller forms the Hessian for the standard
  // errors by simplex_mixed_hessian_fd_cpp(), which limits the rounding error.
  bool tiny_sd = false;
  uword io = par.n_elem - n_omega;
  for (int c = 0; c < q; io += static_cast<uword>(q - c), ++c) {
    tiny_sd = tiny_sd || par[io] < -7.0;
  }
  if (have_H && !tiny_sd) out["hessian"] = H_fin;
  out["b"] = Bhat_best;
  out["postvar"] = postvar_best;
  out["n_multimodal"] = best_multi;
  out["n_nonconcave"] = simplex_fast::count_nonconcave(y, weights, mean_link);
  return out;
}


// Hessian as central differences of the exact gradient of the AGHQ objective
// using a read-only baseline warm start and tightened inner tolerance.
// [[Rcpp::export]]
arma::mat simplex_mixed_hessian_fd_cpp(
    const arma::vec& theta, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const double rel_step = 1e-5, const int n_threads = 1,
    const int inner_maxit = 50, const double inner_tol = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> b_init_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  simplex_fast::check_starts(starts, y.n_elem);
  const auto mc = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, nAGQ, n_threads);
  const uword J = starts.n_elem - 1;
  const double inner_tol_h = std::min(inner_tol, 1e-10);

  mat Bhat_base(J, q, arma::fill::zeros);
  if (b_init_.isNotNull()) {
    Bhat_base = Rcpp::as<mat>(b_init_.get());
    if (Bhat_base.n_rows != J || Bhat_base.n_cols != static_cast<uword>(q)) {
      Rcpp::stop("'b_init_' dimensions do not match (J x q).");
    }
  } else {
    // Compute baseline modes once at theta (using nAGQ = 1 for speed).
    const auto mc1 = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, 1, n_threads);
    const auto base_res = simplex_fast::mixed_core_dispatch(
        theta, y, X, Z, W, mc1, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol_h, false, Bhat_base, Bhat_base,
        off_mu, off_phi, nullptr, weights);
    if (!base_res.valid) Bhat_base.zeros();
  }

  mat H;
  if (!simplex_fast::mixed_fd_hessian(
          theta, y, X, Z, W, mc, starts, q, mean_link, n_threads, inner_maxit,
          inner_tol_h, off_mu, off_phi, weights, Bhat_base, rel_step, H, true)) {
    Rcpp::stop("Non-finite gradient while forming the mixed-model Hessian.");
  }
  return H;
}


// Empirical-Bayes modes b_hat_j (J x q) and posterior covariances Q_j^{-1}
// (q x q x J) in a single OpenMP pass.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_ranef_cpp(
    const arma::vec& theta, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int n_threads = 1,
    const int inner_maxit = 50, const double inner_tol = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  simplex_fast::check_starts(starts, y.n_elem);
  const auto mc = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, 1, n_threads);
  const uword J = starts.n_elem - 1;
  mat Bhat(J, q, arma::fill::zeros);
  arma::cube postvar(q, q, J, arma::fill::zeros);

  const auto res = simplex_fast::mixed_core_dispatch(
      theta, y, X, Z, W, mc, starts, q, mean_link, n_threads,
      inner_maxit, inner_tol, false, Bhat, Bhat, off_mu, off_phi, &postvar, weights,
      nullptr, nullptr, simplex_fast::ModeOpts{false, true});
  if (!res.valid) {
    Rcpp::stop("Random-effects prediction produced a non-finite value.");
  }

  return List::create(Named("b") = Bhat, Named("postvar") = postvar);
}


// Exact AGHQ posterior means (J x q) and posterior covariances (q x q x J)
// computed in parallel across clusters.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_ranef_aghq_cpp(
    const arma::vec& theta, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const int n_threads = 1, const int inner_maxit = 50,
    const double inner_tol = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  simplex_fast::check_starts(starts, y.n_elem);
  const int nAGQ_eff = std::max(1, nAGQ);
  const auto mc = simplex_fast::build_mixed_cache(y, X, Z, W, starts, q, nAGQ_eff, n_threads);
  const uword J = starts.n_elem - 1;
  mat Bhat(J, q, arma::fill::zeros);
  arma::cube laplace_var(q, q, J, arma::fill::zeros);
  mat Bmean(J, q, arma::fill::zeros);
  arma::cube postcov(q, q, J, arma::fill::zeros);

  const bool use_aghq = (nAGQ_eff >= 2);
  const auto res = simplex_fast::mixed_core_dispatch(
      theta, y, X, Z, W, mc, starts, q, mean_link, n_threads,
      inner_maxit, inner_tol, false, Bhat, Bhat, off_mu, off_phi,
      &laplace_var, weights,
      use_aghq ? &Bmean : nullptr,
      use_aghq ? &postcov : nullptr, simplex_fast::ModeOpts{false, true});
  if (!res.valid) {
    Rcpp::stop("AGHQ random-effects prediction produced a non-finite value.");
  }

  return List::create(
      Named("b") = use_aghq ? Bmean : Bhat,
      Named("postvar") = use_aghq ? postcov : laplace_var,
      Named("mode") = Bhat);
}


// Population-averaged (marginal) mean predictions E[Y_i] via exact 1D
// Gauss-Hermite integration over z_i' b ~ N(0, ||D' z_i||_2^2).
// [[Rcpp::export]]
Rcpp::NumericVector simplex_mixed_marginal_predict_cpp(
    const arma::vec& beta,
    const arma::mat& X,
    const arma::mat& Z,
    const arma::mat& D,
    const int mean_link = 1,
    const int nGH = 21,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    const int n_threads = 1) {

  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (nGH < 1) {
    Rcpp::stop("'nGH' must be a positive integer.");
  }

  const uword N = X.n_rows;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  if (beta.n_elem != p || Z.n_rows != N || D.n_rows != q || D.n_cols != q) {
    Rcpp::stop("Non-conformable inputs to simplex_mixed_marginal_predict_cpp().");
  }

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  if (off_mu.n_elem != 0 && off_mu.n_elem != N) {
    Rcpp::stop("Offset length does not match the number of rows.");
  }

  vec nodes, logw;
  simplex_fast::gauss_hermite_log(nGH, nodes, logw);
  const int M = static_cast<int>(nodes.n_elem);
  const double sqrt2 = std::sqrt(2.0);
  std::vector<double> s2t(static_cast<std::size_t>(M));
  std::vector<double> nw(static_cast<std::size_t>(M));
  for (int k = 0; k < M; ++k) {
    s2t[static_cast<std::size_t>(k)] = sqrt2 * nodes[k];
    nw[static_cast<std::size_t>(k)] = std::exp(logw[k]) / simplex_fast::SQRT_PI;
  }

  Rcpp::NumericVector out(N);
  double* outp = out.begin();
  const double* bp = beta.memptr();
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const double* Dp = D.memptr();
  const bool use_off_mu = (off_mu.n_elem == N);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(N), 512);
  int bad = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad) if(threads > 1)
#endif
  for (uword i = 0; i < N; ++i) {
    double eta_fix = 0.0;
    for (uword c = 0; c < p; ++c) eta_fix += Xp[c * N + i] * bp[c];
    if (use_off_mu) eta_fix += omu[i];
    if (!std::isfinite(eta_fix)) {
      bad = 1;
      continue;
    }

    double var_i = 0.0;
    for (uword c = 0; c < q; ++c) {
      double vc = 0.0;
      for (uword r = 0; r < q; ++r) {
        vc += Zp[r * N + i] * Dp[c * q + r];
      }
      var_i += vc * vc;
    }
    const double sigma_i = std::sqrt(var_i);

    if (sigma_i == 0.0) {
      double m_ = 0.0;
      if (!simplex_fast::mean_from_eta_exact(eta_fix, mean_link, m_)) {
        bad = 1;
        continue;
      }
      outp[i] = m_;
    } else {
      double acc = 0.0;
      for (int k = 0; k < M; ++k) {
        double m_ = 0.0;
        const double et = eta_fix + sigma_i * s2t[static_cast<std::size_t>(k)];
        if (!simplex_fast::mean_from_eta_exact(et, mean_link, m_)) {
          bad = 1;
          break;
        }
        acc += nw[static_cast<std::size_t>(k)] * m_;
      }
      outp[i] = acc;
    }
  }

  if (bad != 0) {
    Rcpp::stop("Non-finite evaluation during marginal mean prediction.");
  }
  return out;
}


// Fitted mu/phi and linear predictors for cluster-ordered training data.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_predict_cpp(
    const arma::vec& theta,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const arma::mat& b,
    const int mean_link = 1, const bool include_re = true,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int n_threads = 1) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();

  const uword p = X.n_cols, r = W.n_cols, N = X.n_rows;
  simplex_fast::check_starts(starts, N);
  if ((off_mu.n_elem != 0 && off_mu.n_elem != N) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != N)) {
    Rcpp::stop("Offset length does not match the number of rows.");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Linear predictor outside the valid domain of the selected mean link.");
  }
  const uword J = starts.n_elem - 1;
  if (include_re && (b.n_rows != J || b.n_cols != static_cast<uword>(q) ||
                     Z.n_rows != N || Z.n_cols != static_cast<uword>(q))) {
    Rcpp::stop("Non-conformable random-effects matrix or design.");
  }

  Rcpp::NumericVector mu(N), phi(N), eta_mu(N), eta_phi(N);
  double* mup = mu.begin();
  double* phip = phi.begin();
  double* emp = eta_mu.begin();
  double* epp = eta_phi.begin();

  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const double* Wp = W.memptr();
  const double* bp = b.memptr();
  const uword* sp = starts.memptr();
  const bool use_off_mu = (off_mu.n_elem == N);
  const bool use_off_phi = (off_phi.n_elem == N);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(N), 4096);
  const uword qu = static_cast<uword>(q);
  int bad = 0;

  auto eval_row = [&](const uword i, const uword j) {
    double em = 0.0;
    for (uword c = 0; c < p; ++c) em += Xp[c * N + i] * beta[c];
    if (include_re) {
      for (uword c = 0; c < qu; ++c) em += Zp[c * N + i] * bp[c * J + j];
    }
    if (use_off_mu) em += omu[i];

    double ep = 0.0;
    for (uword c = 0; c < r; ++c) ep += Wp[c * N + i] * gamma[c];
    if (use_off_phi) ep += ophi[i];

    emp[i] = em;
    epp[i] = ep;
    double m_ = 0.0;
    if (!simplex_fast::mean_from_eta_exact(em, mean_link, m_)) {
      bad = 1;
      return;
    }
    mup[i] = m_;
    phip[i] = simplex_fast::safe_exp(ep);
  };

  if (threads > 1 && J >= static_cast<uword>(2 * threads)) {
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad)
#endif
    for (uword j = 0; j < J; ++j) {
      const uword a = sp[j], bb = sp[j + 1];
      for (uword i = a; i < bb; ++i) eval_row(i, j);
    }
  } else {
    for (uword j = 0; j < J; ++j) {
      const uword a = sp[j], bb = sp[j + 1];
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad) if(threads > 1 && (bb - a) >= 4096)
#endif
      for (uword i = a; i < bb; ++i) eval_row(i, j);
    }
  }

  if (bad != 0) {
    Rcpp::stop("Linear predictor outside the valid domain of the selected mean link.");
  }

  return List::create(
      Named("mu") = mu,
      Named("phi") = phi,
      Named("eta_mu") = eta_mu,
      Named("eta_phi") = eta_phi);
}


// Fast OpenMP prediction for arbitrary (unsorted) new observations with
// known or unseen group levels (grp_idx in 0..J-1, or -1 / NA for unseen).
// which: 0 = all (mu, phi, eta_mu, eta_phi), 1 = mean only, 2 = dispersion only.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_predict_new_cpp(
    const arma::vec& theta,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::mat& b,
    const Rcpp::IntegerVector& grp_idx,
    const int mean_link = 1, const bool include_re = true,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int n_threads = 1,
    const int which = 0) {

  if (which < 0 || which > 2) {
    Rcpp::stop("'which' must be 0 (all), 1 (mean), or 2 (dispersion).");
  }
  const bool do_mean = (which != 2);
  const bool do_disp = (which != 1);

  if (do_mean && (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT)) {
    Rcpp::stop("Unsupported mean_link code.");
  }

  const uword N = do_mean ? X.n_rows : W.n_rows;
  const uword p = X.n_cols;
  const uword r = W.n_cols;
  const uword q = Z.n_cols;
  const uword J = b.n_rows;

  if (theta.n_elem < p + r) {
    Rcpp::stop("Parameter vector 'theta' is shorter than ncol(X) + ncol(W).");
  }
  if (do_disp && W.n_rows != N) {
    Rcpp::stop("Row count of 'W' does not match 'X'.");
  }
  if (do_mean && include_re) {
    if (Z.n_rows != N || b.n_cols != q || static_cast<uword>(grp_idx.size()) != N) {
      Rcpp::stop("Non-conformable random-effects design, modes, or 'grp_idx'.");
    }
  }

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  if ((off_mu.n_elem != 0 && off_mu.n_elem != N) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != N)) {
    Rcpp::stop("Offset length does not match the number of rows.");
  }

  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const double* Xp = do_mean ? X.memptr() : nullptr;
  const double* Zp = (do_mean && include_re) ? Z.memptr() : nullptr;
  const double* Wp = do_disp ? W.memptr() : nullptr;
  const double* bp = (do_mean && include_re) ? b.memptr() : nullptr;
  const int* gp = (do_mean && include_re) ? grp_idx.begin() : nullptr;
  const bool use_off_mu = do_mean && (off_mu.n_elem == N);
  const bool use_off_phi = do_disp && (off_phi.n_elem == N);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;

  Rcpp::NumericVector mu(do_mean ? N : 0);
  Rcpp::NumericVector eta_mu(do_mean ? N : 0);
  Rcpp::NumericVector phi(do_disp ? N : 0);
  Rcpp::NumericVector eta_phi(do_disp ? N : 0);

  double* mup = do_mean ? mu.begin() : nullptr;
  double* emp = do_mean ? eta_mu.begin() : nullptr;
  double* phip = do_disp ? phi.begin() : nullptr;
  double* epp = do_disp ? eta_phi.begin() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(N), 4096);
  int bad_link = 0;
  int bad_grp = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad_link,bad_grp) if(threads > 1)
#endif
  for (uword i = 0; i < N; ++i) {
    if (do_mean) {
      double em = 0.0;
      for (uword c = 0; c < p; ++c) em += Xp[c * N + i] * beta[c];
      if (include_re) {
        const int g = gp[i];
        if (g != NA_INTEGER && g >= 0) {
          if (static_cast<uword>(g) >= J) {
            bad_grp = 1;
            continue;
          }
          const uword gu = static_cast<uword>(g);
          for (uword c = 0; c < q; ++c) em += Zp[c * N + i] * bp[c * J + gu];
        }
      }
      if (use_off_mu) em += omu[i];
      emp[i] = em;
      double m_ = 0.0;
      if (!simplex_fast::mean_from_eta_exact(em, mean_link, m_)) {
        bad_link = 1;
        continue;
      }
      mup[i] = m_;
    }
    if (do_disp) {
      double ep = 0.0;
      for (uword c = 0; c < r; ++c) ep += Wp[c * N + i] * gamma[c];
      if (use_off_phi) ep += ophi[i];
      epp[i] = ep;
      phip[i] = simplex_fast::safe_exp(ep);
    }
  }

  if (bad_grp != 0) {
    Rcpp::stop("Group index out of range in 'grp_idx'.");
  }
  if (bad_link != 0) {
    Rcpp::stop("Linear predictor outside the valid domain of the selected mean link.");
  }

  if (which == 1) {
    return List::create(Named("mu") = mu, Named("eta_mu") = eta_mu);
  }
  if (which == 2) {
    return List::create(Named("phi") = phi, Named("eta_phi") = eta_phi);
  }
  return List::create(
      Named("mu") = mu,
      Named("phi") = phi,
      Named("eta_mu") = eta_mu,
      Named("eta_phi") = eta_phi);
}


// Build the Cholesky factor D from the unconstrained omega packing.
// [[Rcpp::export]]
arma::mat simplex_mixed_D_from_omega_cpp(const arma::vec& omega, const int q) {
  return simplex_fast::build_D(omega, q);
}

// Recover the unconstrained omega packing from a lower-triangular D.
// [[Rcpp::export]]
arma::vec simplex_mixed_omega_from_D_cpp(const arma::mat& D) {
  return simplex_fast::pack_omega(D, static_cast<int>(D.n_rows));
}


// ---------------------------------------------------------------------------
// Restricted maximum likelihood (REML) for the simplex mixed model.
//
// With psi = (gamma, omega) and the AGHQ marginal log-likelihood l_m(beta, psi),
//   l_R(psi) = l_m(beta_hat(psi), psi) - 0.5 log det H_bb(beta_hat(psi), psi),
// where beta_hat(psi) maximizes l_m over beta and H_bb = -d2 l_m / d beta^2.
// This is the Laplace approximation (flat prior) of the integral of L_m over
// beta, without the constant (p/2) log(2 pi).
// ---------------------------------------------------------------------------
namespace simplex_fast {

// Beta solve at a fixed psi: beta_hat, -l_m, the full score of -l_m, H_bb and
// its log-determinant, and the cluster modes at the solution.
struct RemlBetaSol {
  vec beta;
  double nll = std::numeric_limits<double>::infinity();
  vec grad;
  mat H;
  double logdet = 0.0;
  mat B;
  int n_saturated = 0;
};

// Profiled REML objective -l_R at psi and, optionally, its total gradient.
struct RemlProfile {
  RemlBetaSol sol;
  double value = std::numeric_limits<double>::infinity();
  vec grad;
  mat dbeta;
};

class MixedRemlProblem {
 public:
  MixedRemlProblem(const vec& y, const mat& X, const mat& Z, const mat& W,
                   const uvec& starts, const int q, const int mean_link,
                   const int nAGQ, const int n_threads, const int inner_maxit,
                   const double inner_tol, const vec& off_mu, const vec& off_phi,
                   const vec& weights, const double rel_step, const double psi_step)
      : B_ref(starts.n_elem - 1, q, arma::fill::zeros),
        y_(y), X_(X), Z_(Z), W_(W), starts_(starts), q_(q), link_(mean_link),
        n_threads_(n_threads), inner_maxit_(inner_maxit),
        // Tight mode tolerance keeps l_R smooth enough for finite differences.
        inner_tol_(std::min(inner_tol, 1e-10)),
        off_mu_(off_mu), off_phi_(off_phi), weights_(weights),
        rel_step_(rel_step), psi_step_(psi_step),
        mc_(build_mixed_cache(y, X, Z, W, starts, q, nAGQ, n_threads)),
        p_(X.n_cols), J_(starts.n_elem - 1),
        B_tmp_(starts.n_elem - 1, q, arma::fill::zeros) {}

  uword p() const { return p_; }
  uword J() const { return J_; }
  int evaluations() const { return n_evals_; }
  const std::string& error() const { return err_; }

  // Read-only warm start for the cluster modes in every evaluation.
  mat B_ref;

  // -l_m (and optionally its score) at theta = c(beta, psi).
  // With B_near (the modes at a nearby point) the modes are tracked locally from it.
  bool eval(const vec& th, const bool need_grad, EvalResult& out, mat* B_out,
            arma::cube* postvar = nullptr, const mat* B_near = nullptr) {
    mat& Bo = B_out ? *B_out : B_tmp_;
    if (Bo.n_rows != J_ || Bo.n_cols != static_cast<uword>(q_)) Bo = B_ref;
    out = mixed_core_dispatch(th, y_, X_, Z_, W_, mc_, starts_, q_, link_,
                              n_threads_, inner_maxit_, inner_tol_, need_grad,
                              B_near ? *B_near : B_ref, Bo, off_mu_, off_phi_,
                              postvar, weights_, nullptr, nullptr,
                              ModeOpts{B_near != nullptr, false});
    ++n_evals_;
    return out.valid && std::isfinite(out.nll) &&
           (!need_grad || out.grad.is_finite());
  }

  // True when the cluster modes at two points 2h apart differ by more than a
  // smooth change: some mode switched between local maxima of h_j, where the
  // AGHQ objective is not differentiable, so a difference quotient is invalid.
  static bool mode_jump(const mat& Bp, const mat& Bm, const double h) {
    return Bp.n_elem != Bm.n_elem ||
           !(arma::abs(Bp - Bm).max() <= std::max(1e-2, 1e3 * h));
  }

  // H_bb by central differences of the exact beta-gradient (symmetrized).
  // B_th holds the modes at (or next to) th; B_near (if given) receives the
  // cluster modes at a point within h of th.
  bool hess_bb(const vec& th, const mat& B_th, mat& H, mat* B_near = nullptr) {
    H.set_size(p_, p_);
    for (uword j = 0; j < p_; ++j) {
      double h = rel_step_ * std::max(1.0, std::abs(th[j]));
      bool done = false;
      for (int attempt = 0; attempt < 12 && !done; ++attempt) {
        vec tp = th, tm = th;
        tp[j] += h;
        tm[j] -= h;
        EvalResult rp, rm;
        mat Bp, Bm;
        if (eval(tp, true, rp, &Bp, nullptr, &B_th) &&
            eval(tm, true, rm, &Bm, nullptr, &B_th) && !mode_jump(Bp, Bm, h)) {
          H.col(j) = (rp.grad.head(p_) - rm.grad.head(p_)) / (2.0 * h);
          if (j == 0 && B_near) *B_near = Bp;
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) {
        err_ = "the marginal score is not smooth or not finite near beta_hat (H_bb)";
        return false;
      }
    }
    H = 0.5 * (H + H.t());
    return H.is_finite();
  }

  // K_b,psi = d2(-l_m) / d beta d psi' by central differences of the exact
  // beta-gradient in psi (p x k).
  bool cross_bpsi(const vec& th, const mat& B_th, mat& K) {
    const uword k = th.n_elem - p_;
    K.set_size(p_, k);
    for (uword j = 0; j < k; ++j) {
      const uword c = p_ + j;
      double h = rel_step_ * std::max(1.0, std::abs(th[c]));
      bool done = false;
      for (int attempt = 0; attempt < 12 && !done; ++attempt) {
        vec tp = th, tm = th;
        tp[c] += h;
        tm[c] -= h;
        EvalResult rp, rm;
        mat Bp, Bm;
        if (eval(tp, true, rp, &Bp, nullptr, &B_th) &&
            eval(tm, true, rm, &Bm, nullptr, &B_th) && !mode_jump(Bp, Bm, h)) {
          K.col(j) = (rp.grad.head(p_) - rm.grad.head(p_)) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) {
        err_ = "the marginal score is not smooth or not finite near beta_hat (beta-psi derivative)";
        return false;
      }
    }
    return K.is_finite();
  }

  // Warm-started damped (quasi-)Newton solve of the beta block at fixed psi.
  // H_guess (when given) is used as a chord matrix until progress stalls.
  bool solve_beta(const vec& psi, const vec& beta0, const mat* H_guess,
                  RemlBetaSol& s) {
    vec th = arma::join_cols(beta0, psi);
    EvalResult ev;
    if (p_ == 0) {
      if (!eval(th, true, ev, &s.B)) return fail("non-finite marginal likelihood");
      s.beta.reset();
      s.nll = ev.nll;
      s.grad = ev.grad;
      s.H.reset();
      s.logdet = 0.0;
      s.n_saturated = ev.n_saturated;
      return true;
    }

    mat Hc;
    bool have_H = false;
    bool fresh = false;
    if (H_guess && H_guess->n_rows == p_ && H_guess->n_cols == p_) {
      Hc = *H_guess;
      have_H = true;
    }
    bool final_point = false;
    double prev_dir = std::numeric_limits<double>::infinity();
    if (!eval(th, true, ev, &s.B)) return fail("non-finite marginal likelihood in the beta solve");

    // Solves warm-started by a curvature guess are near the solution; a long
    // run there means that psi has no usable beta_hat.
    const int maxit_beta = H_guess ? 25 : 100;
    const int max_halvings = H_guess ? 15 : 30;
    for (int it = 0; it < maxit_beta; ++it) {
      const vec g = ev.grad.head(p_);
      const double scale = 1.0 + arma::abs(th.head(p_)).max();
      if (arma::abs(g).max() <= 1e-10 * (1.0 + std::abs(ev.nll))) final_point = true;

      if (final_point) {
        // beta_hat(psi) must solve the score equation: a stop on step size alone
        // (e.g. where the objective jumps) is not a solution.
        if (!(arma::abs(g).max() <= 1e-6 * (1.0 + std::abs(ev.nll)))) {
          return fail("the beta solve stopped at a point where the beta-gradient is not small");
        }
        if (!hess_bb(th, s.B, s.H)) return false;
        mat R;
        if (!arma::chol(R, s.H)) {
          return fail("H_bb = -d2 l_m / d beta d beta' is not positive definite");
        }
        double ld = 0.0;
        for (uword j = 0; j < p_; ++j) ld += 2.0 * std::log(R(j, j));
        if (!std::isfinite(ld)) return fail("non-finite log det H_bb");
        s.beta = th.head(p_);
        s.nll = ev.nll;
        s.grad = ev.grad;
        s.logdet = ld;
        s.n_saturated = ev.n_saturated;
        return true;
      }

      if (!have_H) {
        if (!hess_bb(th, s.B, Hc)) return false;
        have_H = true;
        fresh = true;
      }
      vec dir;
      if (!newton_dir(Hc, g, dir)) {
        if (fresh) return fail("no Newton direction in the beta solve");
        have_H = false;
        continue;
      }
      const double dir_inf = arma::abs(dir).max();
      const double slope = arma::dot(g, dir);
      const double gnorm = arma::norm(g, 2);

      // Backtracking that accepts a sufficient decrease of either -l_m or the
      // norm of its exact beta-gradient, whose root maximizes l_m in beta.
      double step = 1.0;
      bool accepted = false;
      EvalResult cand;
      mat Bc;
      for (int ls = 0; ls < max_halvings; ++ls) {
        vec tt = th;
        tt.head(p_) += step * dir;
        if (eval(tt, true, cand, &Bc) &&
            (cand.nll <= ev.nll + 1e-4 * step * slope ||
             arma::norm(cand.grad.head(p_), 2) <= (1.0 - 1e-4 * step) * gnorm)) {
          accepted = true;
          break;
        }
        step *= 0.5;
      }
      if (!accepted) {
        // At the noise floor the current point is final; otherwise retry once
        // with a freshly computed curvature.
        if (dir_inf <= 1e-6 * scale) {
          final_point = true;
          continue;
        }
        if (fresh) return fail("line search failed in the beta solve");
        have_H = false;
        continue;
      }
      th.head(p_) += step * dir;
      ev = std::move(cand);
      s.B = std::move(Bc);
      fresh = false;
      // Converged after a full small step, or when steps stagnate at the noise floor.
      final_point = (step == 1.0 && dir_inf <= 1e-8 * scale) ||
                    (dir_inf <= 1e-6 * scale && dir_inf > 0.5 * prev_dir);
      // Recompute the curvature after damped or slowly contracting steps.
      if (step < 1.0 || dir_inf > 0.1 * prev_dir) have_H = false;
      prev_dir = dir_inf;
    }
    return fail("the beta solve did not converge");
  }

  // log det H_bb at theta = c(beta, psi) (H_bb by differences of the exact score).
  bool logdet_at(const vec& th, const mat& B_th, double& ld, mat* B_near = nullptr) {
    mat H, R;
    if (!hess_bb(th, B_th, H, B_near)) return false;
    if (!arma::chol(R, H)) return fail("H_bb is not positive definite along the REML profile");
    ld = 0.0;
    for (uword j = 0; j < p_; ++j) ld += 2.0 * std::log(R(j, j));
    return std::isfinite(ld);
  }

  // -l_R at psi and, if requested, its total derivative along beta_hat(psi):
  //   d(-l_R)/dpsi = g_psi + B' g_beta + 0.5 d log det H_bb / dpsi,
  // with g the exact gradient of -l_m, B = d beta_hat / d psi' = -H_bb^{-1} H_b,psi
  // (implicit function theorem) and the last term by central differences of
  // log det H_bb along the tangent (beta_hat + h B e_j, psi + h e_j).
  bool profile(const vec& psi, const vec& beta0, const mat* H_guess,
               const bool need_grad, RemlProfile& out) {
    if (!solve_beta(psi, beta0, H_guess, out.sol)) return false;
    out.value = out.sol.nll + 0.5 * out.sol.logdet;
    if (!std::isfinite(out.value)) return fail("non-finite REML objective");
    return need_grad ? profile_gradient(psi, out) : true;
  }

  // Total derivative of -l_R at psi, given the beta solve stored in `out`.
  bool profile_gradient(const vec& psi, RemlProfile& out) {
    const uword k = psi.n_elem;
    out.grad = out.sol.grad.tail(k);
    if (p_ == 0) return out.grad.is_finite() ? true : fail("non-finite REML gradient");

    const vec th = arma::join_cols(out.sol.beta, psi);
    mat K, Bj;
    if (!cross_bpsi(th, out.sol.B, K)) return false;
    if (!arma::solve(Bj, out.sol.H, -K, arma::solve_opts::no_approx) || !Bj.is_finite()) {
      return fail("d beta_hat / d psi could not be formed");
    }
    out.dbeta = Bj;
    vec dlogdet(k, arma::fill::zeros);
    for (uword j = 0; j < k; ++j) {
      double h = psi_step_ * std::max(1.0, std::abs(psi[j]));
      bool done = false;
      for (int attempt = 0; attempt < 6 && !done; ++attempt) {
        vec tp = th, tm = th;
        tp.head(p_) += h * Bj.col(j);
        tm.head(p_) -= h * Bj.col(j);
        tp[p_ + j] += h;
        tm[p_ + j] -= h;
        double lp = 0.0, lm = 0.0;
        mat Bp, Bm;
        if (logdet_at(tp, out.sol.B, lp, &Bp) && logdet_at(tm, out.sol.B, lm, &Bm) &&
            !mode_jump(Bp, Bm, h * (1.0 + arma::abs(Bj.col(j)).max()))) {
          dlogdet[j] = (lp - lm) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) return fail("the REML gradient could not be formed: log det H_bb is not smooth here");
    }
    out.grad += Bj.t() * out.sol.grad.head(p_) + 0.5 * dlogdet;
    if (!out.grad.is_finite()) return fail("non-finite REML gradient");
    return true;
  }

  // Diagnostic of the Laplace step over beta: along each eigenvector v of H_bb
  // (eigenvalue lam), the mean rise of -l_m at beta_hat +- v / sqrt(lam); it is
  // exactly 1/2 when -l_m is quadratic in beta. NaN where it cannot be formed.
  vec laplace_rise(const vec& th, const double nll0, const mat& H) {
    vec rise(p_);
    rise.fill(arma::datum::nan);
    vec lam;
    mat V;
    if (p_ == 0 || !arma::eig_sym(lam, V, H)) return rise;
    for (uword i = 0; i < p_; ++i) {
      if (!(lam[i] > 0.0)) continue;
      const vec dlt = V.col(i) / std::sqrt(lam[i]);
      vec tp = th, tm = th;
      tp.head(p_) += dlt;
      tm.head(p_) -= dlt;
      EvalResult rp, rm;
      if (!eval(tp, false, rp, nullptr) || !eval(tm, false, rm, nullptr)) continue;
      rise[i] = 0.5 * ((rp.nll - nll0) + (rm.nll - nll0));
    }
    return rise;
  }

 private:
  bool fail(const char* msg) {
    err_ = msg;
    return false;
  }

  // Newton direction -H^{-1} g, shifting H by tau I when it is not PD.
  bool newton_dir(const mat& H, const vec& g, vec& dir) const {
    mat R;
    double tau = 0.0;
    const double base = std::max(1e-8, 1e-8 * arma::abs(H.diag()).max());
    for (int attempt = 0; attempt < 12; ++attempt) {
      mat Hs = H;
      if (tau > 0.0) Hs.diag() += tau;
      if (arma::chol(R, Hs)) {
        const vec tmp = arma::solve(arma::trimatl(R.t()), -g);
        dir = arma::solve(arma::trimatu(R), tmp);
        return dir.is_finite();
      }
      tau = (tau == 0.0) ? base : 10.0 * tau;
    }
    return false;
  }

  const vec& y_;
  const mat& X_;
  const mat& Z_;
  const mat& W_;
  const uvec& starts_;
  const int q_;
  const int link_;
  const int n_threads_;
  const int inner_maxit_;
  const double inner_tol_;
  const vec& off_mu_;
  const vec& off_phi_;
  const vec& weights_;
  const double rel_step_;
  const double psi_step_;
  const MixedCache mc_;
  const uword p_;
  const uword J_;
  mat B_tmp_;
  int n_evals_ = 0;
  std::string err_;
};

} // namespace simplex_fast


// REML fit of the simplex mixed model: BFGS over psi = c(gamma, omega) on the
// profiled objective -l_R(psi), with beta = beta_hat(psi) solved at each psi.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_reml_cpp(
    const arma::vec& start, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const int maxit = 300, const double rel_tol = 1e-9,
    const double grad_tol = 1e-6, const int n_threads = 1,
    const int inner_maxit = 50, const double inner_tol = 1e-8,
    const bool trace = false,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue,
    const double rel_step = 1e-5, const double psi_step = 1e-4,
    const bool hessian = true, const double psi_hess_step = 1e-3) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);
  simplex_fast::check_starts(starts, y.n_elem);

  const uword p = X.n_cols;
  const uword k = W.n_cols + static_cast<uword>(q * (q + 1) / 2);
  if (start.n_elem != p + k) {
    Rcpp::stop("'start' must have length ncol(X) + ncol(W) + q(q+1)/2.");
  }
  if (!(rel_step > 0.0) || !(psi_step > 0.0) || !(psi_hess_step > 0.0)) {
    Rcpp::stop("Finite-difference steps must be positive.");
  }

  simplex_fast::MixedRemlProblem prob(
      y, X, Z, W, starts, q, mean_link, nAGQ, n_threads, inner_maxit,
      inner_tol, off_mu, off_phi, weights, rel_step, psi_step);

  // Cluster modes at the starting values seed the read-only warm start.
  {
    mat B0(prob.J(), q, arma::fill::zeros);
    simplex_fast::EvalResult e0;
    if (prob.eval(start, false, e0, &B0)) prob.B_ref = B0;
  }

  vec beta_ref = start.head(p);
  mat H_ref;
  {
    simplex_fast::RemlProfile pr0;
    if (!prob.profile(start.tail(k), beta_ref, nullptr, false, pr0)) {
      Rcpp::stop("REML evaluation failed at the starting values: %s. Try a larger nAGQ or type = \"ML\".", prob.error());
    }
    beta_ref = pr0.sol.beta;
    H_ref = pr0.sol.H;
    prob.B_ref = pr0.sol.B;
  }

  // Warm starts move only when the objective improves, so the line search
  // never corrupts them.
  double best = std::numeric_limits<double>::infinity();
  std::string last_err;
  // Best accepted point, kept in case its re-evaluation from another warm
  // start fails at the end.
  simplex_fast::RemlProfile best_pr;
  vec best_psi;
  // Trial points without progress (l_R undefined or not smaller -l_R) are
  // capped, in a row and in total; the search then ends at the best point.
  constexpr int max_failed_run = 12;
  constexpr int max_failed_total = 40;
  int failed_run = 0;
  int failed_total = 0;
  int n_undefined = 0;
  int n_obj = 0;
  int n_improved = 0;
  struct FailedRunStop {};
  auto no_progress = [&]() {
    ++failed_run;
    ++failed_total;
    if ((failed_run >= max_failed_run || failed_total >= max_failed_total) &&
        best_psi.n_elem == k) throw FailedRunStop{};
  };
  auto objective = [&](const vec& psi) {
    ++n_obj;
    simplex_fast::RemlProfile pr;
    // The gradient is formed only at points that improve -l_R, since the line
    // search rejects the others on their value alone.
    const bool defined = prob.profile(psi, beta_ref, &H_ref, false, pr);
    if (!defined || (pr.value < best && !prob.profile_gradient(psi, pr))) {
      last_err = prob.error();
      ++n_undefined;
      no_progress();
      return simplex_fast::EvalResult{std::numeric_limits<double>::infinity(),
                                      vec(k, arma::fill::zeros), false, 0};
    }
    n_undefined = 0;
    if (pr.value < best) {
      failed_run = 0;
      best = pr.value;
      beta_ref = pr.sol.beta;
      H_ref = pr.sol.H;
      prob.B_ref = pr.sol.B;
      best_pr = pr;
      best_psi = psi;
      ++n_improved;
    } else {
      no_progress();
    }
    if (pr.grad.n_elem != k) pr.grad.zeros(k);
    return simplex_fast::EvalResult{pr.value, pr.grad, true, pr.sol.n_saturated};
  };

  Rcpp::List opt;
  try {
    opt = simplex_fast::bfgs_minimize(
        start.tail(k), objective, maxit, rel_tol, grad_tol, trace);
  } catch (const FailedRunStop&) {
    opt = List::create(
        Named("par") = best_psi,
        Named("value") = best,
        Named("gradient") = best_pr.grad,
        Named("convergence") = 2,
        Named("message") = "",
        Named("iterations") = std::max(0, n_improved - 1),
        Named("function_evaluations") = n_obj,
        Named("gradient_evaluations") = n_improved);
  }
  vec psi_hat = Rcpp::as<vec>(opt["par"]);

  simplex_fast::RemlProfile fin;
  if (!prob.profile(psi_hat, beta_ref, &H_ref, true, fin)) {
    if (best_psi.n_elem != k || !std::isfinite(best_pr.value)) {
      Rcpp::stop("REML evaluation failed at the final estimate: %s. Try a larger nAGQ or type = \"ML\".", prob.error());
    }
    psi_hat = best_psi;
    fin = best_pr;
  }
  prob.B_ref = fin.sol.B;

  // Hessian of -l_R in psi by central differences of its exact total gradient.
  auto hess_psi_at = [&](const vec& psi0, const simplex_fast::RemlProfile& base,
                         mat& Hp) -> bool {
    Hp.zeros(k, k);
    for (uword j = 0; j < k; ++j) {
      Rcpp::checkUserInterrupt();
      double h = psi_hess_step * std::max(1.0, std::abs(psi0[j]));
      bool done = false;
      for (int attempt = 0; attempt < 6 && !done; ++attempt) {
        vec pp = psi0, pm = psi0;
        pp[j] += h;
        pm[j] -= h;
        simplex_fast::RemlProfile rp, rm;
        const mat* Hg = (p > 0) ? &base.sol.H : nullptr;
        if (prob.profile(pp, base.sol.beta, Hg, true, rp) &&
            prob.profile(pm, base.sol.beta, Hg, true, rm)) {
          Hp.col(j) = (rp.grad - rm.grad) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) return false;
    }
    Hp = 0.5 * (Hp + Hp.t());
    if (!Hp.is_finite()) return false;
    simplex_fast::zero_flat_rows(Hp, psi0, q);
    return true;
  };

  const uword n_omega = static_cast<uword>(q * (q + 1) / 2);
  // Hessian of -l_R at the returned point, for standard errors and the test of
  // converged_at(), and Newton refinement while max|g| or the decrement is large.
  mat Hp_fin;
  bool have_Hp = false;
  for (int it = 0; it < 6; ++it) {
    have_Hp = hess_psi_at(psi_hat, fin, Hp_fin);
    vec dir;
    const double dec = have_Hp ? simplex_fast::mixed_decrement(fin.grad, Hp_fin, grad_tol, n_omega, &dir)
                               : arma::datum::nan;
    if (it == 5 || !(dec > grad_tol * grad_tol) ||
        (arma::abs(fin.grad).max() <= grad_tol && dec <= grad_tol)) break;
    bool accepted = false;
    double step = 1.0;
    for (int ls = 0; ls < 10 && !accepted; ++ls, step *= 0.5) {
      const vec cand_psi = psi_hat + step * dir;
      simplex_fast::RemlProfile cand;
      if (prob.profile(cand_psi, fin.sol.beta, (p > 0) ? &fin.sol.H : nullptr, true, cand) &&
          cand.value <= fin.value + 1e-10 * (1.0 + std::abs(fin.value)) &&
          (cand.value < fin.value - 0.1 * step * dec ||
           arma::abs(cand.grad).max() < arma::abs(fin.grad).max())) {
        psi_hat = cand_psi;
        fin = std::move(cand);
        prob.B_ref = fin.sol.B;
        have_Hp = false;
        accepted = true;
      }
    }
    if (!accepted) break;
  }
  opt["par"] = psi_hat;
  vec gradient(p + k);
  if (p > 0) gradient.head(p) = fin.sol.grad.head(p);
  gradient.tail(k) = fin.grad;

  // Diagonal blocks of the Hessian for the convergence test on c(beta, psi).
  mat H_block;
  if (have_Hp) {
    H_block.zeros(p + k, p + k);
    if (p > 0) H_block.submat(0, 0, p - 1, p - 1) = fin.sol.H;
    H_block.submat(p, p, p + k - 1, p + k - 1) = Hp_fin;
  }
  std::string reason;
  if (n_undefined > 0) {
    reason = "The search stopped next to points where l_R is not defined: " + last_err;
  }
  simplex_fast::mixed_set_convergence(opt, gradient, have_Hp ? &H_block : nullptr,
                                      grad_tol, n_omega, reason);
  vec theta = arma::join_cols(fin.sol.beta, psi_hat);

  // Cluster modes and posterior covariances at the REML estimate.
  mat B_fin(prob.J(), q, arma::fill::zeros);
  arma::cube postvar(q, q, prob.J(), arma::fill::zeros);
  simplex_fast::EvalResult ef;
  if (!prob.eval(theta, false, ef, &B_fin, &postvar)) {
    Rcpp::stop("Non-finite marginal likelihood at the REML estimate.");
  }

  // Hessian of -l_R in psi and the profile Jacobian d beta_hat / d psi =
  // -H_bb^{-1} K_b,psi at the final estimate.
  SEXP hess_psi = R_NilValue;
  SEXP dbeta_dpsi = R_NilValue;
  if (hessian && p > 0) {
    if (fin.dbeta.n_rows == p && fin.dbeta.n_cols == k && fin.dbeta.is_finite()) {
      dbeta_dpsi = Rcpp::wrap(fin.dbeta);
    } else {
      mat Jn(p, k);
      Jn.fill(arma::datum::nan);
      dbeta_dpsi = Rcpp::wrap(Jn);
    }
  }
  if (hessian) {
    if (have_Hp) {
      hess_psi = Rcpp::wrap(Hp_fin);
    } else {
      mat Hn(k, k);
      Hn.fill(arma::datum::nan);
      hess_psi = Rcpp::wrap(Hn);
    }
  }

  // Quadratic-rise diagnostic of the Laplace step over beta at the estimate.
  const vec rise = prob.laplace_rise(theta, fin.sol.nll, fin.sol.H);

  return List::create(
      Named("par") = theta,
      Named("value") = fin.sol.nll,
      Named("reml_value") = fin.value,
      Named("laplace_rise") = rise,
      Named("gradient") = gradient,
      Named("H_bb") = fin.sol.H,
      Named("logdet_H_bb") = fin.sol.logdet,
      Named("hessian_psi") = hess_psi,
      Named("dbeta_dpsi") = dbeta_dpsi,
      Named("convergence") = opt["convergence"],
      Named("message") = opt["message"],
      Named("iterations") = opt["iterations"],
      Named("function_evaluations") = opt["function_evaluations"],
      Named("gradient_evaluations") = opt["gradient_evaluations"],
      Named("marginal_evaluations") = prob.evaluations(),
      Named("b") = B_fin,
      Named("postvar") = postvar,
      Named("n_saturated") = ef.n_saturated,
      Named("n_multimodal") = ef.n_multimodal);
}


// REML objective at psi = theta[-(1:p)]: -l_R(psi), beta_hat(psi), H_bb, -l_m
// and (optionally) the total gradient of -l_R in psi. theta[1:p] warm-starts
// the beta solve.
// [[Rcpp::export]]
Rcpp::List simplex_mixed_reml_eval_cpp(
    const arma::vec& theta, const arma::vec& y,
    const arma::mat& X, const arma::mat& Z, const arma::mat& W,
    const arma::uvec& starts, const int q,
    const int mean_link = 1, const int nAGQ = 11,
    const int n_threads = 1, const int inner_maxit = 50,
    const double inner_tol = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue,
    const double rel_step = 1e-5, const double psi_step = 1e-4,
    const bool need_grad = true) {

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);
  simplex_fast::check_starts(starts, y.n_elem);

  const uword p = X.n_cols;
  const uword k = W.n_cols + static_cast<uword>(q * (q + 1) / 2);
  if (theta.n_elem != p + k) {
    Rcpp::stop("'theta' must have length ncol(X) + ncol(W) + q(q+1)/2.");
  }

  simplex_fast::MixedRemlProblem prob(
      y, X, Z, W, starts, q, mean_link, nAGQ, n_threads, inner_maxit,
      inner_tol, off_mu, off_phi, weights, rel_step, psi_step);
  {
    mat B0(prob.J(), q, arma::fill::zeros);
    simplex_fast::EvalResult e0;
    if (prob.eval(theta, false, e0, &B0)) prob.B_ref = B0;
  }

  simplex_fast::RemlProfile pr;
  const bool ok = prob.profile(theta.tail(k), theta.head(p), nullptr, need_grad, pr);
  return List::create(
      Named("value") = ok ? pr.value : NA_REAL,
      Named("valid") = ok,
      Named("message") = ok ? std::string("ok") : prob.error(),
      Named("beta") = pr.sol.beta,
      Named("marginal_value") = ok ? pr.sol.nll : NA_REAL,
      Named("H_bb") = pr.sol.H,
      Named("logdet_H_bb") = ok ? pr.sol.logdet : NA_REAL,
      Named("gradient") = (ok && need_grad) ? Rcpp::wrap(pr.grad) : R_NilValue);
}
