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

// Tensor-product Gauss-Hermite rule for dimension q.
// Stores row-major T_row (K x q), logW (K), and t2 (K), K = M^q.
inline void build_tensor(const int nAGQ, const int q,
                         mat& T, vec& logW, vec& t2) {
  vec nodes, wts;
  gauss_hermite(nAGQ, nodes, wts);
  const int M = static_cast<int>(nodes.n_elem);
  const vec logw = arma::log(wts);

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
    arma::cube* aghq_cov_out = nullptr) {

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
      for (uword i = 0; i < nj; ++i) {
        const uword idx = a + i;
        const double yi = yp[idx];
        if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
          ok_prep = false;
          break;
        }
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

      bool ok_cur = false;
      double h0 = hval(b, ok_cur);
      if (b_nonzero) {
        double b_zero[Q];
        for (int c = 0; c < Q; ++c) b_zero[c] = 0.0;
        bool ok_cold = false;
        const double h_cold = hval(b_zero, ok_cold);
        if (!ok_cur || (ok_cold && h_cold > h0)) {
          for (int c = 0; c < Q; ++c) b[c] = 0.0;
          h0 = h_cold;
          ok_cur = ok_cold;
        }
      }
      if (!ok_cur) {
        invalid = 1;
        continue;
      }

      // Inner Fisher scoring for the posterior mode b_hat_j.
      bool ok_cluster = true;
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
          if (!mean_from_eta_t<Link>(et, mu, dmu)) {
            ok_cluster = false;
            break;
          }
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
        if (!ok_cluster) break;

        double gmax = 0.0;
        for (int c = 0; c < Q; ++c) {
          const double av = std::abs(g[c]);
          if (av > gmax) gmax = av;
        }
        if (gmax < inner_tol) break;

        for (int c = 0; c < Q; ++c) {
          for (int d = c + 1; d < Q; ++d) Qf[d * Q + c] = Qf[c * Q + d];
        }

        double delta[Q];
        if (!solve_spd_small<Q>(Qf, g, delta)) {
          ok_cluster = false;
          break;
        }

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
      if (!ok_cluster) {
        invalid = 1;
        continue;
      }

      for (int c = 0; c < Q; ++c) {
        Bout_p[static_cast<std::size_t>(c) * J + j] = b[c];
      }

      // Observed curvature Q_j at the mode (ridge continuously towards Fisher if needed).
      double Qmat[Q * Q];
      double Qfmat[Q * Q];
      for (int idx_q = 0; idx_q < Q * Q; ++idx_q) {
        Qmat[idx_q] = Sinv_arr[idx_q];
        Qfmat[idx_q] = Sinv_arr[idx_q];
      }

      bool ok_curv = true;
      for (uword i = 0; i < nj; ++i) {
        const uword idx = a + i;
        const double* zi = Ztp + idx * Q;
        double et = eta_fix[i];
        for (int c = 0; c < Q; ++c) et += zi[c] * b[c];
        eta_b[i] = et;

        double mu = 0.0, dmu = 0.0, d2mu = 0.0;
        bool sat = false;
        if (!mean_deriv2_from_eta_t<Link>(et, mu, dmu, d2mu, &sat)) {
          ok_curv = false;
          break;
        }
        if (sat) ++local_sat;

        const double yi = yp[idx];
        const double u = mu * (1.0 - mu);
        const double inv_u = 1.0 / u;
        const double inv_u2 = inv_u * inv_u;
        const double inv_u3 = inv_u2 * inv_u;
        const double inv_u4 = inv_u2 * inv_u2;
        const double diff = yi - mu;
        const double P = diff * (mu * mu - 2.0 * mu * yi + yi);
        const double dl_dmu = P * iyp[idx] * inv_phi[i] * inv_u3;
        const double Pprime = -3.0 * mu * mu + 6.0 * mu * yi - 2.0 * yi * yi - yi;
        const double uprime = 1.0 - 2.0 * mu;
        const double d2l_dmu2 = iyp[idx] * inv_phi[i] * (Pprime * u - 3.0 * P * uprime) * inv_u4;
        const double d2l_deta2 = d2l_dmu2 * dmu * dmu + dl_dmu * d2mu;
        const double ii_i = simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi[i]);

        if (!std::isfinite(d2l_deta2) || !std::isfinite(ii_i)) {
          ok_curv = false;
          break;
        }

        const double wt_i = use_weights ? wtp[idx] : 1.0;
        const double w_obs = wt_i * (-d2l_deta2);
        const double w_fish = wt_i * ii_i;
        for (int c = 0; c < Q; ++c) {
          const double wo_zc = w_obs * zi[c];
          const double wf_zc = w_fish * zi[c];
          for (int d = c; d < Q; ++d) {
            Qmat[c * Q + d] += wo_zc * zi[d];
            Qfmat[c * Q + d] += wf_zc * zi[d];
          }
        }
      }
      if (!ok_curv) {
        invalid = 1;
        continue;
      }
      for (int c = 0; c < Q; ++c) {
        for (int d = c + 1; d < Q; ++d) {
          Qmat[d * Q + c] = Qmat[c * Q + d];
          Qfmat[d * Q + c] = Qfmat[c * Q + d];
        }
      }

      double Rmat[Q * Q];
      if (!chol_small<Q>(Qmat, Rmat)) {
        double lambda = 1e-8;
        bool fixed = false;
        double Qr[Q * Q];
        for (int t = 0; t < 40; ++t) {
          if (lambda >= 1.0) break;
          const double om = 1.0 - lambda;
          for (int idx_q = 0; idx_q < Q * Q; ++idx_q) {
            Qr[idx_q] = om * Qmat[idx_q] + lambda * Qfmat[idx_q];
          }
          if (chol_small<Q>(Qr, Rmat)) {
            fixed = true;
            break;
          }
          lambda *= 4.0;
        }
        if (!fixed && !chol_small<Q>(Qfmat, Rmat)) {
          invalid = 1;
          continue;
        }
      }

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
            smu_k[i] = wt_i * P * iyp[idx] * inv_phi[i] * (inv_u2 * inv_u) * dmu;
            sphi_k[i] = wt_i * (-0.5 + 0.5 * dev_iphi);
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
        std::fill(w_smu.begin(), w_smu.begin() + static_cast<std::ptrdiff_t>(nj), 0.0);
        std::fill(w_sphi.begin(), w_sphi.begin() + static_cast<std::ptrdiff_t>(nj), 0.0);
        double Sbb[Q * Q];
        for (int idx_q = 0; idx_q < Q * Q; ++idx_q) Sbb[idx_q] = 0.0;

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
          for (int c = 0; c < Q; ++c) {
            const double wbc = wk * bk[c];
            for (int d = c; d < Q; ++d) Sbb[c * Q + d] += wbc * bk[d];
          }
        }
        for (int c = 0; c < Q; ++c) {
          for (int d = c + 1; d < Q; ++d) Sbb[d * Q + c] = Sbb[c * Q + d];
        }

        // Accumulate per-cluster negative gradient into g_clust, then two-sum.
        std::fill(g_clust.begin(), g_clust.end(), 0.0);
        for (uword i = 0; i < nj; ++i) {
          const uword idx = a + i;
          const double wmu = w_smu[i];
          const double wph = w_sphi[i];
          const double* xi = Xtp + idx * p;
          const double* wi = Wtp + idx * r;
          for (uword c = 0; c < p; ++c) g_clust[c] -= xi[c] * wmu;
          for (uword c = 0; c < r; ++c) g_clust[p + c] -= wi[c] * wph;
        }

        // Affine omega gradient: M = (Sigma^{-1} S_bb - I) * (Sigma^{-1} D).
        double A_mat[Q * Q];
        for (int rr = 0; rr < Q; ++rr) {
          for (int cc = 0; cc < Q; ++cc) {
            double s = (rr == cc) ? -1.0 : 0.0;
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
  return EvalResult{nll, std::move(grad), true, n_saturated};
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
    arma::cube* aghq_cov_out = nullptr) {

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
        for (uword i = 0; i < nj; ++i) {
          if (!(yj[i] > 0.0 && yj[i] < 1.0) || !std::isfinite(eta_mu_fixed[i]) ||
              !std::isfinite(eta_phi[i])) {
            ok_prep = false;
            break;
          }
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

        bool ok_cur = false;
        double h0 = hval(b, ok_cur);
        if (arma::abs(b).max() > 0.0) {
          vec b_cold(static_cast<uword>(q), arma::fill::zeros);
          bool ok_cold = false;
          const double h_cold = hval(b_cold, ok_cold);
          if (!ok_cur || (ok_cold && h_cold > h0)) {
            b = b_cold;
            h0 = h_cold;
            ok_cur = ok_cold;
          }
        }
        if (!ok_cur) { invalid = 1; continue; }

        bool ok_cluster = true;
        for (int it = 0; it < inner_maxit; ++it) {
          const vec eta = eta_mu_fixed + Zj * b;
          vec s_mu(nj), Iinfo(nj);
          bool ok = true;
          for (uword i = 0; i < nj; ++i) {
            double mu = 0.0, dmu = 0.0;
            if (!mean_from_eta(eta[i], mean_link, mu, dmu)) { ok = false; break; }
            const double inv_u = 1.0 / (mu * (1.0 - mu));
            const double diff = yj[i] - mu;
            const double Pterm = diff * (mu * mu - 2.0 * mu * yj[i] + yj[i]);
            const double wt_i = use_weights ? weights[a + i] : 1.0;
            s_mu[i] = wt_i * Pterm * iyj[i] * inv_phi[i] * (inv_u * inv_u * inv_u) * dmu;
            Iinfo[i] = wt_i * simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi[i]);
          }
          if (!ok) { ok_cluster = false; break; }

          const vec g = Zj.t() * s_mu - Sigma_inv * b;
          if (arma::abs(g).max() < inner_tol) break;

          mat Qf = arma::symmatu(Sigma_inv + Zj.t() * (Zj.each_col() % Iinfo));
          vec delta;
          if (!arma::solve(delta, Qf, g, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) {
            ok_cluster = false;
            break;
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
        if (!ok_cluster) { invalid = 1; continue; }
        Bhat_out.row(j) = b.t();

        const vec eta_b = eta_mu_fixed + Zj * b;
        vec w2(nj), Iinfo(nj);
        bool ok_curv = true;
        for (uword i = 0; i < nj; ++i) {
          double mu = 0.0, dmu = 0.0, d2mu = 0.0;
          bool sat = false;
          if (!mean_deriv2_from_eta(eta_b[i], mean_link, mu, dmu, d2mu, &sat)) {
            ok_curv = false;
            break;
          }
          if (sat) ++local_sat;
          const ObsKernel kk = simplex_obs_kernel(yj[i], mu, dmu, d2mu, 1.0 / inv_phi[i]);
          if (!kk.ok) { ok_curv = false; break; }
          const double wt_i = use_weights ? weights[a + i] : 1.0;
          w2[i] = wt_i * kk.d2l_deta_mu2;
          Iinfo[i] = wt_i * simplex_fisher_eta_mu_fast(dmu, 1.0 / (mu * (1.0 - mu)), inv_phi[i]);
        }
        if (!ok_curv) { invalid = 1; continue; }

        mat Q = arma::symmatu(Sigma_inv - Zj.t() * (Zj.each_col() % w2));
        mat R;
        if (!arma::chol(R, Q)) {
          const mat Qf = arma::symmatu(Sigma_inv + Zj.t() * (Zj.each_col() % Iinfo));
          double lambda = 1e-8;
          bool fixed = false;
          for (int t = 0; t < 40; ++t) {
            const mat Qr = arma::symmatu((1.0 - lambda) * Q + lambda * Qf);
            if (lambda < 1.0 && arma::chol(R, Qr)) { Q = Qr; fixed = true; break; }
            lambda *= 4.0;
          }
          if (!fixed && !arma::chol(R, Qf)) { invalid = 1; continue; }
        }

        double logdetQ = 0.0;
        for (int d = 0; d < q; ++d) logdetQ += 2.0 * std::log(R(d, d));
        mat C;
        if (!arma::inv(C, arma::trimatu(R))) { invalid = 1; continue; }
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
          const vec Wjk = arma::exp(avec - lse);
          const vec gbeta = Xj.t() * (Smu * Wjk);
          const vec ggamma = Wj.t() * (Sphi * Wjk);
          mat Sbb(q, q, arma::fill::zeros);
          for (uword k = 0; k < K; ++k) {
            const double wk = Wjk[k];
            if (wk <= 0.0) continue;
            Sbb += wk * (Bnodes.col(k) * Bnodes.col(k).t());
          }
          const mat Mmat = (Sigma_inv * Sbb - arma::eye<mat>(q, q)) * SinvD;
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
  return EvalResult{nll, std::move(grad), true, n_saturated};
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
    const vec& weights, mat* aghq_mean_out, arma::cube* aghq_cov_out) {

  switch (mean_link) {
    case LOGIT:
      return mixed_core_q<Q, LOGIT>(theta, y, mc.log_yv, mc.inv_yv,
                                    mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                    mc.T_row, mc.logW, mc.t2, n_threads,
                                    inner_maxit, inner_tol, need_grad,
                                    Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                    weights, aghq_mean_out, aghq_cov_out);
    case PROBIT:
      return mixed_core_q<Q, PROBIT>(theta, y, mc.log_yv, mc.inv_yv,
                                     mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                     mc.T_row, mc.logW, mc.t2, n_threads,
                                     inner_maxit, inner_tol, need_grad,
                                     Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                     weights, aghq_mean_out, aghq_cov_out);
    case CLOGLOG:
      return mixed_core_q<Q, CLOGLOG>(theta, y, mc.log_yv, mc.inv_yv,
                                      mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                      mc.T_row, mc.logW, mc.t2, n_threads,
                                      inner_maxit, inner_tol, need_grad,
                                      Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                      weights, aghq_mean_out, aghq_cov_out);
    case NEGLOG:
      return mixed_core_q<Q, NEGLOG>(theta, y, mc.log_yv, mc.inv_yv,
                                     mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                     mc.T_row, mc.logW, mc.t2, n_threads,
                                     inner_maxit, inner_tol, need_grad,
                                     Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                     weights, aghq_mean_out, aghq_cov_out);
    case CAUCHIT:
      return mixed_core_q<Q, CAUCHIT>(theta, y, mc.log_yv, mc.inv_yv,
                                      mc.Xt, mc.Zt, mc.Wt, starts, mc.max_nj,
                                      mc.T_row, mc.logW, mc.t2, n_threads,
                                      inner_maxit, inner_tol, need_grad,
                                      Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                                      weights, aghq_mean_out, aghq_cov_out);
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
    arma::cube* aghq_cov_out = nullptr) {

  if ((off_mu.n_elem != 0 && off_mu.n_elem != y.n_elem) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != y.n_elem)) {
    Rcpp::stop("Offset length does not match the number of observations.");
  }

  if (q == 1) {
    return dispatch_link_q<1>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out);
  }
  if (q == 2) {
    return dispatch_link_q<2>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out);
  }
  if (q == 3) {
    return dispatch_link_q<3>(theta, y, mc, starts, mean_link, n_threads,
                              inner_maxit, inner_tol, need_grad,
                              Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                              weights, aghq_mean_out, aghq_cov_out);
  }
  return mixed_core_generic(theta, y, mc.log_yv, mc.inv_yv, X, Z, W, starts, q,
                            mean_link, mc.T, mc.logW, mc.t2, n_threads,
                            inner_maxit, inner_tol, need_grad,
                            Bhat_in, Bhat_out, off_mu, off_phi, postvar_out,
                            weights, aghq_mean_out, aghq_cov_out);
}

} // namespace simplex_fast


// Marginal negative log-likelihood and analytic gradient at theta (AGHQ).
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
      Named("n_saturated") = res.n_saturated);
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

  auto objective = [&](const vec& th) {
    auto res = simplex_fast::mixed_core_dispatch(
        th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol, true, Bhat_best, Bhat_cand,
        off_mu, off_phi, &postvar_cand, weights);
    if (res.valid && std::isfinite(res.nll) && res.nll <= best_nll) {
      best_nll = res.nll;
      Bhat_best.swap(Bhat_cand);
      postvar_best.swap(postvar_cand);
    }
    return res;
  };

  Rcpp::List out = simplex_fast::bfgs_minimize(
      start, objective, maxit, rel_tol, grad_tol, trace);
  out["b"] = Bhat_best;
  out["postvar"] = postvar_best;
  return out;
}


// Finite-difference Hessian of the analytic marginal gradient (central diff)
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
  const uword d = theta.n_elem;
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

  mat Bhat_tmp(J, q, arma::fill::zeros);
  auto grad_at = [&](const vec& th, bool& ok) {
    const auto res = simplex_fast::mixed_core_dispatch(
        th, y, X, Z, W, mc, starts, q, mean_link, n_threads,
        inner_maxit, inner_tol_h, true, Bhat_base, Bhat_tmp,
        off_mu, off_phi, nullptr, weights);
    ok = res.valid;
    return res.grad;
  };

  mat H(d, d, arma::fill::zeros);
  for (uword jcol = 0; jcol < d; ++jcol) {
    Rcpp::checkUserInterrupt();
    double h = rel_step * std::max(1.0, std::abs(theta[jcol]));
    bool success = false;
    for (int attempt = 0; attempt < 12; ++attempt) {
      vec plus = theta, minus = theta;
      plus[jcol] += h;
      minus[jcol] -= h;
      bool okp = false, okm = false;
      const vec gp = grad_at(plus, okp);
      const vec gm = grad_at(minus, okm);
      if (okp && okm && gp.is_finite() && gm.is_finite()) {
        H.col(jcol) = (gp - gm) / (2.0 * h);
        success = true;
        break;
      }
      h *= 0.25;
    }
    if (!success) {
      Rcpp::stop("Non-finite gradient while forming the mixed-model Hessian.");
    }
  }
  return 0.5 * (H + H.t());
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
      inner_maxit, inner_tol, false, Bhat, Bhat, off_mu, off_phi, &postvar, weights);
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
      use_aghq ? &postcov : nullptr);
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

  vec nodes, wts;
  simplex_fast::gauss_hermite(nGH, nodes, wts);
  const int M = static_cast<int>(nodes.n_elem);
  const double sqrt2 = std::sqrt(2.0);
  std::vector<double> s2t(static_cast<std::size_t>(M));
  std::vector<double> nw(static_cast<std::size_t>(M));
  for (int k = 0; k < M; ++k) {
    s2t[static_cast<std::size_t>(k)] = sqrt2 * nodes[k];
    nw[static_cast<std::size_t>(k)] = wts[k] / simplex_fast::SQRT_PI;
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
// beta, i.e. the Cox-Reid adjusted profile likelihood, without (p/2) log(2 pi).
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
  bool eval(const vec& th, const bool need_grad, EvalResult& out, mat* B_out,
            arma::cube* postvar = nullptr) {
    mat& Bo = B_out ? *B_out : B_tmp_;
    if (Bo.n_rows != J_ || Bo.n_cols != static_cast<uword>(q_)) Bo = B_ref;
    out = mixed_core_dispatch(th, y_, X_, Z_, W_, mc_, starts_, q_, link_,
                              n_threads_, inner_maxit_, inner_tol_, need_grad,
                              B_ref, Bo, off_mu_, off_phi_, postvar, weights_);
    ++n_evals_;
    return out.valid && std::isfinite(out.nll) &&
           (!need_grad || out.grad.is_finite());
  }

  // H_bb by central differences of the analytic beta-score (symmetrized).
  bool hess_bb(const vec& th, mat& H) {
    H.set_size(p_, p_);
    for (uword j = 0; j < p_; ++j) {
      double h = rel_step_ * std::max(1.0, std::abs(th[j]));
      bool done = false;
      for (int attempt = 0; attempt < 12 && !done; ++attempt) {
        vec tp = th, tm = th;
        tp[j] += h;
        tm[j] -= h;
        EvalResult rp, rm;
        if (eval(tp, true, rp, nullptr) && eval(tm, true, rm, nullptr)) {
          H.col(j) = (rp.grad.head(p_) - rm.grad.head(p_)) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) {
        err_ = "non-finite marginal score while forming H_bb";
        return false;
      }
    }
    H = 0.5 * (H + H.t());
    return H.is_finite();
  }

  // K_b,psi = d2(-l_m) / d beta d psi' by central differences of the analytic
  // beta-score in psi (p x k).
  bool cross_bpsi(const vec& th, mat& K) {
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
        if (eval(tp, true, rp, nullptr) && eval(tm, true, rm, nullptr)) {
          K.col(j) = (rp.grad.head(p_) - rm.grad.head(p_)) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) {
        err_ = "non-finite marginal score while forming the beta-psi cross derivative";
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

    for (int it = 0; it < 100; ++it) {
      const vec g = ev.grad.head(p_);
      const double scale = 1.0 + arma::abs(th.head(p_)).max();

      if (final_point) {
        if (!hess_bb(th, s.H)) return false;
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
        if (!hess_bb(th, Hc)) return false;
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
      // beta-score norm: the root of the analytic score is the target.
      double step = 1.0;
      bool accepted = false;
      EvalResult cand;
      mat Bc;
      for (int ls = 0; ls < 30; ++ls) {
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

  // -l_R at psi and, if requested, its total derivative: the analytic psi-score
  // of -l_m at beta_hat (envelope theorem) plus central differences of
  // 0.5 log det H_bb and of beta_hat along the profile path.
  bool profile(const vec& psi, const vec& beta0, const mat* H_guess,
               const bool need_grad, RemlProfile& out) {
    if (!solve_beta(psi, beta0, H_guess, out.sol)) return false;
    out.value = out.sol.nll + 0.5 * out.sol.logdet;
    if (!std::isfinite(out.value)) return fail("non-finite REML objective");
    if (!need_grad) return true;

    const uword k = psi.n_elem;
    vec dlogdet(k, arma::fill::zeros);
    mat dbeta(p_, k, arma::fill::zeros);
    const mat* Hg = (p_ > 0) ? &out.sol.H : nullptr;
    for (uword j = 0; j < k; ++j) {
      double h = psi_step_ * std::max(1.0, std::abs(psi[j]));
      bool done = false;
      for (int attempt = 0; attempt < 6 && !done; ++attempt) {
        vec pp = psi, pm = psi;
        pp[j] += h;
        pm[j] -= h;
        RemlBetaSol sp, sm;
        if (solve_beta(pp, out.sol.beta, Hg, sp) &&
            solve_beta(pm, out.sol.beta, Hg, sm)) {
          dlogdet[j] = (sp.logdet - sm.logdet) / (2.0 * h);
          if (p_ > 0) dbeta.col(j) = (sp.beta - sm.beta) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      if (!done) return fail("REML gradient could not be formed");
    }
    out.grad = out.sol.grad.tail(k) + 0.5 * dlogdet;
    if (p_ > 0) out.grad += dbeta.t() * out.sol.grad.head(p_);
    if (!out.grad.is_finite()) return fail("non-finite REML gradient");
    return true;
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
      Rcpp::stop("REML evaluation failed at the starting values: %s.", prob.error());
    }
    beta_ref = pr0.sol.beta;
    H_ref = pr0.sol.H;
    prob.B_ref = pr0.sol.B;
  }

  // Warm starts move only when the objective improves, so the line search
  // never corrupts them.
  double best = std::numeric_limits<double>::infinity();
  auto objective = [&](const vec& psi) {
    simplex_fast::RemlProfile pr;
    if (!prob.profile(psi, beta_ref, &H_ref, true, pr)) {
      return simplex_fast::EvalResult{std::numeric_limits<double>::infinity(),
                                      vec(k, arma::fill::zeros), false, 0};
    }
    if (pr.value <= best) {
      best = pr.value;
      beta_ref = pr.sol.beta;
      H_ref = pr.sol.H;
      prob.B_ref = pr.sol.B;
    }
    return simplex_fast::EvalResult{pr.value, pr.grad, true, pr.sol.n_saturated};
  };

  Rcpp::List opt = simplex_fast::bfgs_minimize(
      start.tail(k), objective, maxit, rel_tol, grad_tol, trace);
  const vec psi_hat = Rcpp::as<vec>(opt["par"]);

  simplex_fast::RemlProfile fin;
  if (!prob.profile(psi_hat, beta_ref, &H_ref, true, fin)) {
    Rcpp::stop("REML evaluation failed at the final estimate: %s.", prob.error());
  }
  prob.B_ref = fin.sol.B;
  vec theta = arma::join_cols(fin.sol.beta, psi_hat);

  // Cluster modes and posterior covariances at the REML estimate.
  mat B_fin(prob.J(), q, arma::fill::zeros);
  arma::cube postvar(q, q, prob.J(), arma::fill::zeros);
  simplex_fast::EvalResult ef;
  if (!prob.eval(theta, false, ef, &B_fin, &postvar)) {
    Rcpp::stop("Non-finite marginal likelihood at the REML estimate.");
  }

  vec gradient(p + k);
  if (p > 0) gradient.head(p) = fin.sol.grad.head(p);
  gradient.tail(k) = fin.grad;

  // Hessian of -l_R in psi by central differences of its total gradient, and
  // the profile Jacobian d beta_hat / d psi = -H_bb^{-1} K_b,psi.
  SEXP hess_psi = R_NilValue;
  SEXP dbeta_dpsi = R_NilValue;
  if (hessian && p > 0) {
    mat K, Jb;
    if (prob.cross_bpsi(theta, K) &&
        arma::solve(Jb, fin.sol.H, -K, arma::solve_opts::no_approx) &&
        Jb.is_finite()) {
      dbeta_dpsi = Rcpp::wrap(Jb);
    } else {
      mat Jn(p, k);
      Jn.fill(arma::datum::nan);
      dbeta_dpsi = Rcpp::wrap(Jn);
    }
  }
  if (hessian) {
    mat Hp(k, k, arma::fill::zeros);
    bool ok = true;
    for (uword j = 0; j < k && ok; ++j) {
      Rcpp::checkUserInterrupt();
      double h = psi_hess_step * std::max(1.0, std::abs(psi_hat[j]));
      bool done = false;
      for (int attempt = 0; attempt < 6 && !done; ++attempt) {
        vec pp = psi_hat, pm = psi_hat;
        pp[j] += h;
        pm[j] -= h;
        simplex_fast::RemlProfile rp, rm;
        if (prob.profile(pp, fin.sol.beta, &fin.sol.H, true, rp) &&
            prob.profile(pm, fin.sol.beta, &fin.sol.H, true, rm)) {
          Hp.col(j) = (rp.grad - rm.grad) / (2.0 * h);
          done = true;
        } else {
          h *= 0.25;
        }
      }
      ok = done;
    }
    if (ok) {
      Hp = 0.5 * (Hp + Hp.t());
      hess_psi = Rcpp::wrap(Hp);
    } else {
      mat Hn(k, k);
      Hn.fill(arma::datum::nan);
      hess_psi = Rcpp::wrap(Hn);
    }
  }

  return List::create(
      Named("par") = theta,
      Named("value") = fin.sol.nll,
      Named("reml_value") = fin.value,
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
      Named("n_saturated") = ef.n_saturated);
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
