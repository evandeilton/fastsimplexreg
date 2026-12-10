// simplex_gee.cpp
// Native C++17 / OpenMP longitudinal score-based simplex GEE backend
// (Song & Tan, 2000; Song, Qiu & Tan, 2004; Zhang, Qiu & Shi, 2016).
//
// Supports independence (1), exchangeable (2), AR(1) (3), and continuous-time
// AR(1) (4) working correlation structures, all five mean links, all three
// dispersion links, offsets, and observation/cluster weights.

// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppArmadillo.h>
#include "simplex_common.h"
#include <cmath>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <iomanip>
#include <string>
#include <vector>
#ifdef _OPENMP
  #include <omp.h>
#endif

using arma::mat;
using arma::vec;
using arma::uvec;
using arma::uword;
using Rcpp::List;
using Rcpp::Named;

namespace simplex_gee {

using namespace simplex_fast;

enum CorrStruct : int {
  CORR_IND  = 1,
  CORR_EXC  = 2,
  CORR_AR1  = 3,
  CORR_CAR1 = 4
};

inline void check_gee_starts(const uvec& starts, const uword N) {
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

// Solve SPD linear system A x = rhs via Cholesky with safe ridge fallback.
inline bool solve_spd_ridge(const mat& A, const vec& rhs, vec& x) {
  mat R;
  if (arma::chol(R, A)) {
    vec tmp;
    if (arma::solve(tmp, arma::trimatl(R.t()), rhs, arma::solve_opts::no_approx) &&
        arma::solve(x, arma::trimatu(R), tmp, arma::solve_opts::no_approx) &&
        x.is_finite()) {
      return true;
    }
  }
  double ridge = 1e-10;
  for (int t = 0; t < 14; ++t) {
    mat Ar = A;
    Ar.diag() += ridge;
    if (arma::chol(R, Ar)) {
      vec tmp;
      if (arma::solve(tmp, arma::trimatl(R.t()), rhs, arma::solve_opts::no_approx) &&
          arma::solve(x, arma::trimatu(R), tmp, arma::solve_opts::no_approx) &&
          x.is_finite()) {
        return true;
      }
    }
    ridge *= 10.0;
  }
  return false;
}

// Apply R_i(alpha)^{-1} to a matrix B (nj x ncols), writing result into Y.
// Closed-form O(nj * ncols) for Ind, Exc, and AR1; Cholesky with safe ridge
// fallback for CAR1.
inline void apply_Rinv(
    const mat& B,
    mat& Y,
    const uword nj,
    const int corr_id,
    const double alpha,
    const double* t_cluster) {

  const uword ncols = B.n_cols;
  if (corr_id == CORR_IND || nj <= 1) {
    Y = B;
    return;
  }

  Y.set_size(nj, ncols);

  if (corr_id == CORR_EXC) {
    const double c1 = 1.0 / (1.0 - alpha);
    const double c2 = alpha / (1.0 + static_cast<double>(nj - 1) * alpha);
    for (uword col = 0; col < ncols; ++col) {
      const double* bp = B.colptr(col);
      double* yp = Y.colptr(col);
      double s = 0.0;
      for (uword j = 0; j < nj; ++j) s += bp[j];
      const double shift = c2 * s;
      for (uword j = 0; j < nj; ++j) yp[j] = c1 * (bp[j] - shift);
    }
    return;
  }

  if (corr_id == CORR_AR1) {
    const double inv_den = 1.0 / (1.0 - alpha * alpha);
    const double a_end = inv_den;
    const double a_mid = (1.0 + alpha * alpha) * inv_den;
    const double a_off = -alpha * inv_den;
    for (uword col = 0; col < ncols; ++col) {
      const double* bp = B.colptr(col);
      double* yp = Y.colptr(col);
      yp[0] = a_end * bp[0] + a_off * bp[1];
      for (uword j = 1; j + 1 < nj; ++j) {
        yp[j] = a_off * bp[j - 1] + a_mid * bp[j] + a_off * bp[j + 1];
      }
      yp[nj - 1] = a_off * bp[nj - 2] + a_end * bp[nj - 1];
    }
    return;
  }

  // CORR_CAR1: R_{jk} = alpha^{|t_j - t_k|} with Cholesky solve and ridge guard.
  const double a_clamped = std::min(1.0 - 1e-5, std::max(1e-5, alpha));
  const double log_a = std::log(a_clamped);
  mat R(nj, nj);
  for (uword j = 0; j < nj; ++j) {
    R(j, j) = 1.0;
    for (uword k = j + 1; k < nj; ++k) {
      const double val = std::exp(log_a * std::abs(t_cluster[j] - t_cluster[k]));
      R(j, k) = val;
      R(k, j) = val;
    }
  }

  mat U;
  bool chol_ok = arma::chol(U, R);
  if (!chol_ok) {
    double eps = 1e-8;
    for (int t = 0; t < 10 && !chol_ok; ++t) {
      mat Rreg = R;
      Rreg.diag() += eps;
      chol_ok = arma::chol(U, Rreg);
      eps *= 10.0;
    }
  }
  if (!chol_ok) {
    Y = B;
    return;
  }

  mat tmp;
  if (!arma::solve(tmp, arma::trimatl(U.t()), B, arma::solve_opts::no_approx) ||
      !arma::solve(Y, arma::trimatu(U), tmp, arma::solve_opts::no_approx) ||
      !Y.is_finite()) {
    Y = B;
  }
}

struct MarginalState {
  vec mu;
  vec phi;
  vec eta_mu;
  vec eta_phi;
  vec dev;
  vec r0;          // unweighted standardized score residuals (unit variance)
  vec dmu_sqrtI;   // dmu/deta * sqrt(I_mu)
  vec score_phi;   // dl/deta_phi
  vec fisher_phi;  // E[-d2l/deta_phi^2]
  vec loglik_i;    // per-observation marginal log-density
  bool valid = false;
};

inline MarginalState evaluate_marginal(
    const vec& beta,
    const vec& gamma,
    const vec& y,
    const vec& log_yv,
    const vec& inv_yv,
    const mat& X,
    const mat& Z,
    const vec& off_mu,
    const vec& off_phi,
    const int mean_link,
    const int disp_link,
    const int n_threads) {

  const uword N = y.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;

  MarginalState st;
  st.mu.set_size(N);
  st.phi.set_size(N);
  st.eta_mu.set_size(N);
  st.eta_phi.set_size(N);
  st.dev.set_size(N);
  st.r0.set_size(N);
  st.dmu_sqrtI.set_size(N);
  st.score_phi.set_size(N);
  st.fisher_phi.set_size(N);
  st.loglik_i.set_size(N);

  const double* bp = beta.memptr();
  const double* gp = gamma.memptr();
  const double* yp = y.memptr();
  const double* lyp = log_yv.memptr();
  const double* iyp = inv_yv.memptr();
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const bool use_off_mu = (off_mu.n_elem == N);
  const bool use_off_phi = (off_phi.n_elem == N);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;

  double* mup = st.mu.memptr();
  double* phip = st.phi.memptr();
  double* emp = st.eta_mu.memptr();
  double* epp = st.eta_phi.memptr();
  double* devp = st.dev.memptr();
  double* r0p = st.r0.memptr();
  double* dsip = st.dmu_sqrtI.memptr();
  double* sphip = st.score_phi.memptr();
  double* fphip = st.fisher_phi.memptr();
  double* llp = st.loglik_i.memptr();

  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(N), 1024);
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:invalid) if(threads > 1)
#endif
  for (uword i = 0; i < N; ++i) {
    const double yi = yp[i];
    if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
      invalid = 1;
      continue;
    }

    double em = 0.0;
    for (uword c = 0; c < p; ++c) em += Xp[c * N + i] * bp[c];
    if (use_off_mu) em += omu[i];

    double ep = 0.0;
    for (uword c = 0; c < q; ++c) ep += Zp[c * N + i] * gp[c];
    if (use_off_phi) ep += ophi[i];

    double mu = 0.0, dmu = 0.0;
    double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
    double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
    if (!std::isfinite(em) ||
        !mean_from_eta(em, mean_link, mu, dmu) ||
        !disp_from_eta(ep, disp_link, phi, log_phi, inv_phi,
                       dphi_over_phi, dphi, d2phi)) {
      invalid = 1;
      continue;
    }

    const double u = mu * (1.0 - mu);
    const double inv_u = 1.0 / u;
    const double inv_u2 = inv_u * inv_u;
    const double inv_u3 = inv_u2 * inv_u;
    const double diff = yi - mu;
    const double dev = diff * diff * iyp[i] * inv_u2;
    const double P = diff * (mu * mu - 2.0 * mu * yi + yi);
    const double s_mu = P * iyp[i] * inv_phi * inv_u3;
    const double I_mu = inv_phi * inv_u3 + 3.0 * inv_u;
    const double sqrt_I = std::sqrt(I_mu);

    double s_phi = 0.0, neg_d2_phi = 0.0, f_phi = 0.0;
    disp_score_hess(dev, inv_phi, dphi_over_phi, dphi, d2phi, disp_link,
                    s_phi, neg_d2_phi, f_phi);
    const double ll_i = -0.5 * (LOG_2PI + log_phi) - 1.5 * lyp[i] - 0.5 * dev * inv_phi;

    if (!std::isfinite(s_mu) || !(sqrt_I > 0.0) || !std::isfinite(sqrt_I) ||
        !std::isfinite(s_phi) || !std::isfinite(f_phi) || !std::isfinite(ll_i)) {
      invalid = 1;
      continue;
    }

    mup[i] = mu;
    phip[i] = phi;
    emp[i] = em;
    epp[i] = ep;
    devp[i] = dev;
    r0p[i] = s_mu / sqrt_I;
    dsip[i] = dmu * sqrt_I;
    sphip[i] = s_phi;
    fphip[i] = f_phi;
    llp[i] = ll_i;
  }

  st.valid = (invalid == 0);
  return st;
}

// Estimate working correlation parameter alpha from standardized score residuals.
inline double estimate_alpha(
    const vec& r0,
    const uvec& starts,
    const vec& time,
    const vec& weights,
    const int corr_id,
    const uword p,
    const uword max_nj,
    const int n_threads) {

  if (corr_id == CORR_IND || max_nj < 2) return 0.0;

  const uword M = starts.n_elem - 1;
  const uword N = r0.n_elem;
  const bool use_weights = (weights.n_elem == N);
  const double* r0p = r0.memptr();
  const uword* sp = starts.memptr();
  const double* wp = use_weights ? weights.memptr() : nullptr;

  if (corr_id == CORR_EXC) {
    double num = 0.0;
    double den_pairs = 0.0;
    const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 32);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:num,den_pairs) if(threads > 1)
#endif
    for (uword i = 0; i < M; ++i) {
      const uword a = sp[i];
      const uword nj = sp[i + 1] - a;
      if (nj < 2) continue;
      for (uword j = 0; j < nj; ++j) {
        const double rj = r0p[a + j];
        const double wj = use_weights ? wp[a + j] : 1.0;
        for (uword k = j + 1; k < nj; ++k) {
          const double wpair = use_weights ? std::sqrt(wj * wp[a + k]) : 1.0;
          num += wpair * rj * r0p[a + k];
          den_pairs += wpair;
        }
      }
    }
    const double raw = num / std::max(1.0, den_pairs - static_cast<double>(p));
    const double lo = -1.0 / static_cast<double>(max_nj - 1) + 1e-4;
    const double hi = 1.0 - 1e-4;
    return std::min(hi, std::max(lo, raw));
  }

  if (corr_id == CORR_AR1) {
    double num = 0.0;
    double den_pairs = 0.0;
    const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 32);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:num,den_pairs) if(threads > 1)
#endif
    for (uword i = 0; i < M; ++i) {
      const uword a = sp[i];
      const uword nj = sp[i + 1] - a;
      if (nj < 2) continue;
      for (uword j = 0; j + 1 < nj; ++j) {
        const double wpair = use_weights ? std::sqrt(wp[a + j] * wp[a + j + 1]) : 1.0;
        num += wpair * r0p[a + j] * r0p[a + j + 1];
        den_pairs += wpair;
      }
    }
    const double raw = num / std::max(1.0, den_pairs - static_cast<double>(p));
    return std::min(1.0 - 1e-4, std::max(-1.0 + 1e-4, raw));
  }

  // CORR_CAR1: golden-section search minimizing sum w_pair * (r_j r_k - alpha^|dt|)^2.
  const double* tp = time.memptr();
  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 16);

  auto car1_obj = [&](const double a_val) -> double {
    const double log_a = std::log(a_val);
    double sse = 0.0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:sse) if(threads > 1)
#endif
    for (uword i = 0; i < M; ++i) {
      const uword a = sp[i];
      const uword nj = sp[i + 1] - a;
      if (nj < 2) continue;
      for (uword j = 0; j < nj; ++j) {
        const double rj = r0p[a + j];
        const double tj = tp[a + j];
        const double wj = use_weights ? wp[a + j] : 1.0;
        for (uword k = j + 1; k < nj; ++k) {
          const double dt = std::abs(tj - tp[a + k]);
          const double wpair = use_weights ? std::sqrt(wj * wp[a + k]) : 1.0;
          const double diff = rj * r0p[a + k] - std::exp(log_a * dt);
          sse += wpair * diff * diff;
        }
      }
    }
    return sse;
  };

  constexpr double PHI_GR = 0.6180339887498948482;
  double lo = 1e-5;
  double hi = 1.0 - 1e-5;
  double x1 = hi - PHI_GR * (hi - lo);
  double x2 = lo + PHI_GR * (hi - lo);
  double f1 = car1_obj(x1);
  double f2 = car1_obj(x2);

  for (int it = 0; it < 55; ++it) {
    if (f1 < f2) {
      hi = x2;
      x2 = x1;
      f2 = f1;
      x1 = hi - PHI_GR * (hi - lo);
      f1 = car1_obj(x1);
    } else {
      lo = x1;
      x1 = x2;
      f1 = f2;
      x2 = lo + PHI_GR * (hi - lo);
      f2 = car1_obj(x2);
    }
  }
  return 0.5 * (lo + hi);
}

struct GeeAssembly {
  vec psi_beta;
  mat S_bb;
  vec psi_gamma;
  mat S_gg;
  mat meat;
  mat I_bb_ind;
  double logLik_ind = 0.0;
};

// Deterministic OpenMP assembly of GEE estimating equations, bread matrices,
// and (optionally) cluster-robust meat, independence Fisher info, and logLik.
inline GeeAssembly assemble_gee(
    const MarginalState& st,
    const mat& X,
    const mat& Z,
    const uvec& starts,
    const vec& time,
    const vec& weights,
    const int corr_id,
    const double alpha,
    const int n_threads,
    const bool need_gamma,
    const bool need_final) {

  const uword N = st.r0.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword d = p + q;
  const uword M = starts.n_elem - 1;
  const bool use_weights = (weights.n_elem == N);

  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const uword* sp = starts.memptr();
  const double* tp = (corr_id == CORR_CAR1) ? time.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;
  const double* r0p = st.r0.memptr();
  const double* dsip = st.dmu_sqrtI.memptr();
  const double* sphip = st.score_phi.memptr();
  const double* fphip = st.fisher_phi.memptr();
  const double* llp = st.loglik_i.memptr();

  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 16);

  std::vector<std::vector<double>> pb_loc(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> pb_comp(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> sbb_loc(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> pg_loc(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> pg_comp(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> sgg_loc(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> meat_loc(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> ibb_loc(static_cast<std::size_t>(threads));
  std::vector<double> ll_loc(static_cast<std::size_t>(threads), 0.0);
  std::vector<double> ll_comp(static_cast<std::size_t>(threads), 0.0);

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double> pb(p, 0.0), pbc(p, 0.0);
    std::vector<double> sbb(p * p, 0.0);
    std::vector<double> pg(need_gamma ? q : 0, 0.0);
    std::vector<double> pgc(need_gamma ? q : 0, 0.0);
    std::vector<double> sgg(need_gamma ? q * q : 0, 0.0);
    std::vector<double> mt(need_final ? d * d : 0, 0.0);
    std::vector<double> ibb(need_final ? p * p : 0, 0.0);
    double lls = 0.0, llc = 0.0;

    std::vector<double> psi_i(d, 0.0);
    mat B_mat, Y_mat;

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword i = 0; i < M; ++i) {
      const uword a = sp[i];
      const uword nj = sp[i + 1] - a;

      B_mat.set_size(nj, p + 1);
      for (uword j = 0; j < nj; ++j) {
        const uword idx = a + j;
        const double wt = use_weights ? wp[idx] : 1.0;
        const double sw = use_weights ? std::sqrt(wt) : 1.0;
        B_mat(j, 0) = sw * r0p[idx];
        const double sc = sw * dsip[idx];
        for (uword c = 0; c < p; ++c) {
          B_mat(j, 1 + c) = sc * Xp[c * N + idx];
        }
      }

      apply_Rinv(B_mat, Y_mat, nj, corr_id, alpha, tp ? (tp + a) : nullptr);

      const double* yr = Y_mat.colptr(0);
      for (uword c = 0; c < p; ++c) {
        const double* xtc = B_mat.colptr(1 + c);
        double ps = 0.0;
        for (uword j = 0; j < nj; ++j) ps += xtc[j] * yr[j];
        psi_i[c] = ps;
        two_sum_acc(pb[c], pbc[c], ps);

        for (uword k = c; k < p; ++k) {
          const double* ytk = Y_mat.colptr(1 + k);
          double ss = 0.0;
          for (uword j = 0; j < nj; ++j) ss += xtc[j] * ytk[j];
          sbb[c * p + k] += ss;
        }
      }

      if (need_gamma) {
        for (uword c = 0; c < q; ++c) psi_i[p + c] = 0.0;
        for (uword j = 0; j < nj; ++j) {
          const uword idx = a + j;
          const double wt = use_weights ? wp[idx] : 1.0;
          const double ws = wt * sphip[idx];
          const double wf = wt * fphip[idx];
          for (uword c = 0; c < q; ++c) {
            const double zc = Zp[c * N + idx];
            psi_i[p + c] += ws * zc;
            const double wfz = wf * zc;
            for (uword k = c; k < q; ++k) {
              sgg[c * q + k] += wfz * Zp[k * N + idx];
            }
          }
        }
        for (uword c = 0; c < q; ++c) {
          two_sum_acc(pg[c], pgc[c], psi_i[p + c]);
        }
      }

      if (need_final) {
        for (uword c = 0; c < d; ++c) {
          const double pc = psi_i[c];
          for (uword k = c; k < d; ++k) {
            mt[c * d + k] += pc * psi_i[k];
          }
        }
        for (uword j = 0; j < nj; ++j) {
          const uword idx = a + j;
          const double wt = use_weights ? wp[idx] : 1.0;
          two_sum_acc(lls, llc, wt * llp[idx]);
          const double w_mu = wt * dsip[idx] * dsip[idx];
          for (uword c = 0; c < p; ++c) {
            const double wxc = w_mu * Xp[c * N + idx];
            for (uword k = c; k < p; ++k) {
              ibb[c * p + k] += wxc * Xp[k * N + idx];
            }
          }
        }
      }
    }

    const std::size_t utid = static_cast<std::size_t>(tid);
    pb_loc[utid] = std::move(pb);
    pb_comp[utid] = std::move(pbc);
    sbb_loc[utid] = std::move(sbb);
    if (need_gamma) {
      pg_loc[utid] = std::move(pg);
      pg_comp[utid] = std::move(pgc);
      sgg_loc[utid] = std::move(sgg);
    }
    if (need_final) {
      meat_loc[utid] = std::move(mt);
      ibb_loc[utid] = std::move(ibb);
      ll_loc[utid] = lls;
      ll_comp[utid] = llc;
    }
  }

  GeeAssembly out;
  out.psi_beta.zeros(p);
  vec pb_c(p, arma::fill::zeros);
  out.S_bb.zeros(p, p);
  for (std::size_t t = 0; t < pb_loc.size(); ++t) {
    if (pb_loc[t].empty()) continue;
    for (uword c = 0; c < p; ++c) {
      two_sum_acc(out.psi_beta[c], pb_c[c], pb_loc[t][c]);
      pb_c[c] += pb_comp[t][c];
      for (uword k = c; k < p; ++k) out.S_bb(c, k) += sbb_loc[t][c * p + k];
    }
  }
  out.psi_beta += pb_c;
  for (uword c = 0; c < p; ++c) {
    for (uword k = c + 1; k < p; ++k) out.S_bb(k, c) = out.S_bb(c, k);
  }

  if (need_gamma) {
    out.psi_gamma.zeros(q);
    vec pg_c(q, arma::fill::zeros);
    out.S_gg.zeros(q, q);
    for (std::size_t t = 0; t < pg_loc.size(); ++t) {
      if (pg_loc[t].empty()) continue;
      for (uword c = 0; c < q; ++c) {
        two_sum_acc(out.psi_gamma[c], pg_c[c], pg_loc[t][c]);
        pg_c[c] += pg_comp[t][c];
        for (uword k = c; k < q; ++k) out.S_gg(c, k) += sgg_loc[t][c * q + k];
      }
    }
    out.psi_gamma += pg_c;
    for (uword c = 0; c < q; ++c) {
      for (uword k = c + 1; k < q; ++k) out.S_gg(k, c) = out.S_gg(c, k);
    }
  }

  if (need_final) {
    out.meat.zeros(d, d);
    out.I_bb_ind.zeros(p, p);
    double lls = 0.0, llc = 0.0;
    for (std::size_t t = 0; t < meat_loc.size(); ++t) {
      if (meat_loc[t].empty()) continue;
      two_sum_acc(lls, llc, ll_loc[t]);
      llc += ll_comp[t];
      for (uword c = 0; c < d; ++c) {
        for (uword k = c; k < d; ++k) out.meat(c, k) += meat_loc[t][c * d + k];
      }
      for (uword c = 0; c < p; ++c) {
        for (uword k = c; k < p; ++k) out.I_bb_ind(c, k) += ibb_loc[t][c * p + k];
      }
    }
    out.logLik_ind = lls + llc;
    for (uword c = 0; c < d; ++c) {
      for (uword k = c + 1; k < d; ++k) out.meat(k, c) = out.meat(c, k);
    }
    for (uword c = 0; c < p; ++c) {
      for (uword k = c + 1; k < p; ++k) out.I_bb_ind(k, c) = out.I_bb_ind(c, k);
    }
  }

  return out;
}

// Dispersion-only NLL (up to constants) holding deviance vector fixed,
// used for globally convergent Armijo backtracking on gamma.
inline bool eval_disp_nll(
    const vec& gamma,
    const vec& dev,
    const mat& Z,
    const vec& off_phi,
    const vec& weights,
    const int disp_link,
    const int n_threads,
    double& out_nll) {

  const uword N = dev.n_elem;
  const uword q = Z.n_cols;
  const bool use_off_phi = (off_phi.n_elem == N);
  const bool use_weights = (weights.n_elem == N);
  const double* gp = gamma.memptr();
  const double* devp = dev.memptr();
  const double* Zp = Z.memptr();
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(N), 2048);
  double total = 0.0;
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:total) reduction(|:invalid) if(threads > 1)
#endif
  for (uword i = 0; i < N; ++i) {
    double ep = 0.0;
    for (uword c = 0; c < q; ++c) ep += Zp[c * N + i] * gp[c];
    if (use_off_phi) ep += ophi[i];

    double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
    double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
    if (!disp_from_eta(ep, disp_link, phi, log_phi, inv_phi,
                       dphi_over_phi, dphi, d2phi)) {
      invalid = 1;
      continue;
    }
    const double wt = use_weights ? wp[i] : 1.0;
    const double term = wt * (0.5 * log_phi + 0.5 * devp[i] * inv_phi);
    if (!std::isfinite(term)) {
      invalid = 1;
      continue;
    }
    total += term;
  }

  out_nll = total;
  return (invalid == 0) && std::isfinite(total);
}

} // namespace simplex_gee


// Fit longitudinal score-based simplex GEE model.
// [[Rcpp::export]]
Rcpp::List simplex_gee_fit_cpp(
    const arma::vec& start,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const arma::uvec& starts,
    const arma::vec& time,
    const int corr_id = 1,
    const int mean_link = 1,
    const int disp_link = 1,
    const int maxit = 100,
    const double tol = 1e-7,
    const int n_threads = 1,
    const bool trace = false,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword N = y.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword d = p + q;

  if (start.n_elem != d || X.n_rows != N || Z.n_rows != N) {
    Rcpp::stop("Non-conformable inputs to simplex_gee_fit_cpp().");
  }
  if (corr_id < simplex_gee::CORR_IND || corr_id > simplex_gee::CORR_CAR1) {
    Rcpp::stop("Unsupported corr_id: must be 1 (Ind), 2 (Exc), 3 (AR1), or 4 (CAR1).");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }

  simplex_gee::check_gee_starts(starts, N);
  if (corr_id == simplex_gee::CORR_CAR1) {
    if (time.n_elem != N || !time.is_finite()) {
      Rcpp::stop("Finite 'time' vector of length N is required for CAR1 correlation.");
    }
  }

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  if ((off_mu.n_elem != 0 && off_mu.n_elem != N) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != N)) {
    Rcpp::stop("Offset length does not match the number of observations.");
  }
  simplex_fast::validate_weights(weights, N);

  vec log_yv(N), inv_yv(N);
  for (uword i = 0; i < N; ++i) {
    const double yi = y[i];
    if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
      Rcpp::stop("Response values 'y' must lie strictly inside (0, 1).");
    }
    const double v = yi * (1.0 - yi);
    log_yv[i] = std::log(v);
    inv_yv[i] = 1.0 / v;
  }

  const uword max_nj = simplex_gee::max_cluster_size(starts);
  vec beta = start.head(p);
  vec gamma = start.tail(q);
  double alpha = 0.0;

  auto st = simplex_gee::evaluate_marginal(
      beta, gamma, y, log_yv, inv_yv, X, Z, off_mu, off_phi,
      mean_link, disp_link, n_threads);
  if (!st.valid) {
    Rcpp::stop("Initial parameter vector produces a non-finite GEE evaluation.");
  }

  int convergence = 1;
  int iter_done = 0;
  std::string message = "Maximum number of iterations reached.";

  for (int iter = 0; iter < maxit; ++iter) {
    Rcpp::checkUserInterrupt();
    iter_done = iter + 1;

    const vec beta_prev = beta;
    const vec gamma_prev = gamma;
    const double alpha_prev = alpha;

    // 1. Estimate working correlation parameter alpha from current residuals.
    alpha = simplex_gee::estimate_alpha(
        st.r0, starts, time, weights, corr_id, p, max_nj, n_threads);

    // 2. Assemble beta estimating equation and sensitivity matrix.
    auto assem = simplex_gee::assemble_gee(
        st, X, Z, starts, time, weights, corr_id, alpha, n_threads,
        /*need_gamma=*/false, /*need_final=*/false);

    // 3. Damped Gauss-Newton / Fisher-scoring update for beta.
    if (p > 0) {
      vec delta_beta;
      if (!simplex_gee::solve_spd_ridge(assem.S_bb, assem.psi_beta, delta_beta)) {
        convergence = 2;
        message = "Singular sensitivity matrix during mean parameter update.";
        break;
      }
      const double psi0_norm = arma::norm(assem.psi_beta, 2);
      double lam = 1.0;
      bool beta_ok = false;
      vec best_beta = beta;
      simplex_gee::MarginalState best_st;
      double best_norm = std::numeric_limits<double>::infinity();

      for (int ls = 0; ls < 25; ++ls) {
        const vec b_try = beta + lam * delta_beta;
        auto st_try = simplex_gee::evaluate_marginal(
            b_try, gamma, y, log_yv, inv_yv, X, Z, off_mu, off_phi,
            mean_link, disp_link, n_threads);
        if (st_try.valid) {
          auto a_try = simplex_gee::assemble_gee(
              st_try, X, Z, starts, time, weights, corr_id, alpha, n_threads,
              /*need_gamma=*/false, /*need_final=*/false);
          const double n_try = arma::norm(a_try.psi_beta, 2);
          if (std::isfinite(n_try) && n_try < best_norm) {
            best_norm = n_try;
            best_beta = b_try;
            best_st = st_try;
          }
          if (std::isfinite(n_try) &&
              (n_try <= psi0_norm * (1.0 - 1e-4 * lam) ||
               n_try <= std::max(tol * 0.1, 1e-11))) {
            beta = b_try;
            st = std::move(st_try);
            beta_ok = true;
            break;
          }
        }
        lam *= 0.5;
      }
      if (!beta_ok && std::isfinite(best_norm)) {
        beta = best_beta;
        st = std::move(best_st);
      }
    }

    // 4. Damped Fisher-scoring update for gamma with Armijo backtracking on
    //    the marginal dispersion NLL (safeguards sqrt/identity domain phi > 0).
    if (q > 0) {
      auto assem_g = simplex_gee::assemble_gee(
          st, X, Z, starts, time, weights, corr_id, alpha, n_threads,
          /*need_gamma=*/true, /*need_final=*/false);

      vec delta_gamma;
      if (!simplex_gee::solve_spd_ridge(assem_g.S_gg, assem_g.psi_gamma, delta_gamma)) {
        convergence = 2;
        message = "Singular sensitivity matrix during dispersion parameter update.";
        break;
      }

      double dnll0 = 0.0;
      simplex_gee::eval_disp_nll(
          gamma, st.dev, Z, off_phi, weights, disp_link, n_threads, dnll0);
      const double slope = -arma::dot(assem_g.psi_gamma, delta_gamma);

      double lam = 1.0;
      bool gamma_ok = false;
      for (int ls = 0; ls < 35; ++ls) {
        const vec g_try = gamma + lam * delta_gamma;
        double dnll_try = 0.0;
        if (simplex_gee::eval_disp_nll(
                g_try, st.dev, Z, off_phi, weights, disp_link, n_threads, dnll_try)) {
          if (dnll_try <= dnll0 + 1e-4 * lam * std::min(0.0, slope) + 1e-12) {
            gamma = g_try;
            gamma_ok = true;
            break;
          }
        }
        lam *= 0.5;
      }
      if (gamma_ok) {
        auto st_new = simplex_gee::evaluate_marginal(
            beta, gamma, y, log_yv, inv_yv, X, Z, off_mu, off_phi,
            mean_link, disp_link, n_threads);
        if (st_new.valid) {
          st = std::move(st_new);
        }
      }
    }

    const double step_b = (p > 0) ? arma::abs(beta - beta_prev).max() : 0.0;
    const double step_g = (q > 0) ? arma::abs(gamma - gamma_prev).max() : 0.0;
    const double step_th = std::max(step_b, step_g);
    const double max_th = std::max(
        (p > 0) ? arma::abs(beta).max() : 0.0,
        (q > 0) ? arma::abs(gamma).max() : 0.0);
    const double rel_step = step_th / (1.0 + max_th);
    const double d_alpha = std::abs(alpha - alpha_prev);

    if (trace) {
      Rcpp::Rcout << "gee_iter=" << iter_done
                  << std::setprecision(8)
                  << " alpha=" << alpha
                  << " rel_step=" << rel_step
                  << " d_alpha=" << d_alpha << '\n';
    }

    const bool alpha_done = (corr_id == simplex_gee::CORR_IND) || (iter >= 1 && d_alpha <= tol);
    if (alpha_done && rel_step <= tol) {
      // Confirm estimating equation residuals are also small.
      const double alpha_chk = simplex_gee::estimate_alpha(
          st.r0, starts, time, weights, corr_id, p, max_nj, n_threads);
      auto chk = simplex_gee::assemble_gee(
          st, X, Z, starts, time, weights, corr_id, alpha_chk, n_threads,
          /*need_gamma=*/true, /*need_final=*/false);
      const double psi_inf = std::max(
          (p > 0) ? arma::abs(chk.psi_beta).max() : 0.0,
          (q > 0) ? arma::abs(chk.psi_gamma).max() : 0.0);
      if (psi_inf <= std::max(tol * 10.0, 1e-8) || rel_step <= tol * 1e-2) {
        alpha = alpha_chk;
        convergence = 0;
        message = "Converged: parameter and correlation tolerances satisfied.";
        break;
      }
    }
  }

  // Final pass at converged (beta, gamma, alpha): bread, meat, sandwich vcov,
  // independence logLik & expected info, QIC, QICu, and empirical lag ACF.
  alpha = simplex_gee::estimate_alpha(
      st.r0, starts, time, weights, corr_id, p, max_nj, n_threads);
  auto fin = simplex_gee::assemble_gee(
      st, X, Z, starts, time, weights, corr_id, alpha, n_threads,
      /*need_gamma=*/true, /*need_final=*/true);

  mat S(d, d, arma::fill::zeros);
  if (p > 0) S.submat(0, 0, p - 1, p - 1) = fin.S_bb;
  if (q > 0) S.submat(p, p, d - 1, d - 1) = fin.S_gg;

  mat S_inv;
  if (!arma::inv_sympd(S_inv, S)) {
    S_inv = arma::pinv(S);
  }
  S_inv = 0.5 * (S_inv + S_inv.t());

  mat vcov_robust = S_inv * fin.meat * S_inv;
  vcov_robust = 0.5 * (vcov_robust + vcov_robust.t());

  mat info_ind(d, d, arma::fill::zeros);
  if (p > 0) info_ind.submat(0, 0, p - 1, p - 1) = fin.I_bb_ind;
  if (q > 0) info_ind.submat(p, p, d - 1, d - 1) = fin.S_gg;

  const double trace_term = arma::trace(info_ind * vcov_robust);
  const double qic = -2.0 * fin.logLik_ind + 2.0 * trace_term;
  const double qicu = -2.0 * fin.logLik_ind + 2.0 * static_cast<double>(d);

  // Empirical standardized-score lag autocorrelations for lags 1..min(10, max_nj-1).
  const uword max_lag = (max_nj > 1) ? std::min<uword>(10, max_nj - 1) : 0;
  vec acf(max_lag, arma::fill::zeros);
  if (max_lag > 0) {
    const double mean_r2 = std::max(1e-12, arma::mean(arma::square(st.r0)));
    const uword M = starts.n_elem - 1;
    const uword* sp = starts.memptr();
    const double* r0p = st.r0.memptr();
    for (uword lag = 1; lag <= max_lag; ++lag) {
      double num = 0.0;
      double cnt = 0.0;
      for (uword i = 0; i < M; ++i) {
        const uword a = sp[i];
        const uword nj = sp[i + 1] - a;
        if (nj <= lag) continue;
        for (uword j = 0; j + lag < nj; ++j) {
          num += r0p[a + j] * r0p[a + j + lag];
          cnt += 1.0;
        }
      }
      acf[lag - 1] = (cnt > 0.0) ? ((num / cnt) / mean_r2) : 0.0;
    }
  }

  vec par(d);
  if (p > 0) par.head(p) = beta;
  if (q > 0) par.tail(q) = gamma;

  return List::create(
    Named("par") = par,
    Named("beta") = beta,
    Named("gamma") = gamma,
    Named("alpha") = alpha,
    Named("vcov_robust") = vcov_robust,
    Named("vcov_naive") = S_inv,
    Named("bread") = S,
    Named("meat") = fin.meat,
    Named("logLik_ind") = fin.logLik_ind,
    Named("info_ind") = info_ind,
    Named("QIC") = qic,
    Named("QICu") = qicu,
    Named("acf") = acf,
    Named("fitted_mu") = st.mu,
    Named("fitted_phi") = st.phi,
    Named("eta_mu") = st.eta_mu,
    Named("eta_phi") = st.eta_phi,
    Named("residuals_std") = st.r0,
    Named("convergence") = convergence,
    Named("message") = message,
    Named("iterations") = iter_done
  );
}
