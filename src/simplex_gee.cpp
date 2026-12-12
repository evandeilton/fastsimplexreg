// simplex_gee.cpp
// Native C++17 / OpenMP longitudinal score-based simplex GEE backend
// (Song & Tan, 2000; Song, Qiu & Tan, 2004; Zhang, Qiu & Shi, 2016).
//
// Supports independence (1), exchangeable (2), AR(1) in integer time lags (3),
// and continuous-time AR(1) (4) working correlation structures, all mean links,
// all three dispersion links, offsets, and observation weights.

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

// Solve SPD linear system A x = rhs via Cholesky; if A is not numerically
// positive definite, retry with ridge 1e-10, ..., 1e3 and report it in `ridge`.
inline bool solve_spd_ridge(const mat& A, const vec& rhs, vec& x, double& ridge) {
  ridge = 0.0;
  mat R;
  if (arma::chol(R, A)) {
    vec tmp;
    if (arma::solve(tmp, arma::trimatl(R.t()), rhs, arma::solve_opts::no_approx) &&
        arma::solve(x, arma::trimatu(R), tmp, arma::solve_opts::no_approx) &&
        x.is_finite()) {
      return true;
    }
  }
  double rdg = 1e-10;
  for (int t = 0; t < 14; ++t) {
    mat Ar = A;
    Ar.diag() += rdg;
    if (arma::chol(R, Ar)) {
      vec tmp;
      if (arma::solve(tmp, arma::trimatl(R.t()), rhs, arma::solve_opts::no_approx) &&
          arma::solve(x, arma::trimatu(R), tmp, arma::solve_opts::no_approx) &&
          x.is_finite()) {
        ridge = rdg;
        return true;
      }
    }
    rdg *= 10.0;
  }
  return false;
}

// Working correlation state. Exc: corr = alpha. AR1 and CAR1:
// corr(lag) = sign^lag * exp(-rate * lag), with rate = -log|alpha| per time unit
// (infinite at alpha = 0), so that R_i does not lose precision near |alpha| = 1
// or when alpha underflows. boundary: -1 lower limit, 1 upper limit, 0 interior.
struct WorkCorr {
  double alpha = 0.0;
  double rate = std::numeric_limits<double>::infinity();
  bool negative = false;
  int boundary = 0;

  // Correlation at a positive lag; the sign matters only for integer lags.
  double at(const double lag) const noexcept {
    const double c = std::exp(-rate * lag);
    return (negative && std::fmod(lag, 2.0) == 1.0) ? -c : c;
  }
};

// Apply R_i(alpha)^{-1} to a matrix B (nj x ncols), writing result into Y.
// All structures have closed forms; AR1 and CAR1 need increasing times.
inline void apply_Rinv(
    const mat& B,
    mat& Y,
    const uword nj,
    const int corr_id,
    const WorkCorr& wc,
    const double* t_cluster) {

  const uword ncols = B.n_cols;
  if (corr_id == CORR_IND || nj <= 1) {
    Y = B;
    return;
  }

  Y.set_size(nj, ncols);

  if (corr_id == CORR_EXC) {
    const double c1 = 1.0 / (1.0 - wc.alpha);
    const double c2 = wc.alpha / (1.0 + static_cast<double>(nj - 1) * wc.alpha);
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

  // AR1 and CAR1 are Markov, so R^{-1} is tridiagonal with c_j the correlation
  // of consecutive visits; expm1 keeps 1 - c_j^2 accurate for short gaps.
  std::vector<double> off(nj - 1), dg(nj, 1.0);
  for (uword j = 0; j + 1 < nj; ++j) {
    const double gap = t_cluster[j + 1] - t_cluster[j];
    const double c = wc.at(gap);
    const double inv_den = -1.0 / std::expm1(-2.0 * wc.rate * gap);
    off[j] = -c * inv_den;
    dg[j] += c * c * inv_den;
    dg[j + 1] += c * c * inv_den;
  }
  for (uword col = 0; col < ncols; ++col) {
    const double* bp = B.colptr(col);
    double* yp = Y.colptr(col);
    for (uword j = 0; j < nj; ++j) {
      double v = dg[j] * bp[j];
      if (j > 0) v += off[j - 1] * bp[j - 1];
      if (j + 1 < nj) v += off[j] * bp[j + 1];
      yp[j] = v;
    }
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
  vec score_phi;   // dispersion estimating function at dev_scale * dev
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
    const double dev_scale,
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
    disp_score_hess(dev_scale * dev, inv_phi, dphi_over_phi, dphi, d2phi,
                    disp_link, s_phi, neg_d2_phi, f_phi);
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

// Distinct within-cluster lags of the AR1 and CAR1 structures with the summed
// pair weights w_jk = sqrt(w_j w_k). Integer times map a lag to its slot through
// a dense table; other times store the slot of every pair.
struct LagTable {
  std::vector<double> lag;       // distinct lags, increasing
  std::vector<double> sw;        // sum of w_jk at each lag
  std::vector<uword> slot;       // dense: lag / unit -> slot; else pair -> slot
  std::vector<uword> pair_from;  // first pair of each cluster (non-dense)
  bool dense = false;
  double unit = 1.0;             // greatest common divisor of integer lags
  double gap_med = 1.0;          // median gap between consecutive visits
  bool has_odd = false;          // odd integer lags identify the sign of alpha
};

inline bool is_whole(const double v) noexcept {
  return std::abs(v) < 4503599627370496.0 && std::floor(v) == v;
}

inline LagTable build_lags(const uvec& starts, const vec& time, const vec& weights) {
  LagTable L;
  const uword M = starts.n_elem - 1;
  const uword N = time.n_elem;
  const double* tp = time.memptr();
  const double* wp = (weights.n_elem == N) ? weights.memptr() : nullptr;

  std::vector<double> gaps;
  gaps.reserve(N);
  bool whole = true;
  double span = 0.0, g = 0.0;
  for (uword i = 0; i < M; ++i) {
    for (uword j = starts[i]; j + 1 < starts[i + 1]; ++j) {
      const double d = tp[j + 1] - tp[j];
      gaps.push_back(d);
      whole = whole && is_whole(tp[j]) && is_whole(tp[j + 1]);
      // Euclid's algorithm on whole numbers held in doubles.
      double b = d;
      while (whole && b > 0.0) {
        const double r = std::fmod(g, b);
        g = b;
        b = r;
      }
    }
    span = std::max(span, tp[starts[i + 1] - 1] - tp[starts[i]]);
  }
  if (gaps.empty()) return L;
  auto mid = gaps.begin() + static_cast<std::ptrdiff_t>(gaps.size() / 2);
  std::nth_element(gaps.begin(), mid, gaps.end());
  L.gap_med = *mid;

  L.dense = whole && span / g <= 1e6;
  if (L.dense) {
    L.unit = g;
    const uword n_slot = static_cast<uword>(span / g) + 1;
    std::vector<double> sw(n_slot, 0.0);
    for (uword i = 0; i < M; ++i) {
      for (uword j = starts[i]; j < starts[i + 1]; ++j) {
        for (uword k = j + 1; k < starts[i + 1]; ++k) {
          sw[static_cast<uword>((tp[k] - tp[j]) / g)] +=
              wp ? std::sqrt(wp[j] * wp[k]) : 1.0;
        }
      }
    }
    L.slot.assign(n_slot, 0);
    for (uword s = 1; s < n_slot; ++s) {
      if (!(sw[s] > 0.0)) continue;
      L.slot[s] = L.lag.size();
      L.lag.push_back(static_cast<double>(s) * g);
      L.sw.push_back(sw[s]);
    }
  } else {
    std::vector<double> all;
    for (uword i = 0; i < M; ++i) {
      L.pair_from.push_back(all.size());
      for (uword j = starts[i]; j < starts[i + 1]; ++j) {
        for (uword k = j + 1; k < starts[i + 1]; ++k) all.push_back(tp[k] - tp[j]);
      }
    }
    L.lag = all;
    std::sort(L.lag.begin(), L.lag.end());
    L.lag.erase(std::unique(L.lag.begin(), L.lag.end()), L.lag.end());
    L.sw.assign(L.lag.size(), 0.0);
    L.slot.resize(all.size());
    for (uword i = 0; i < M; ++i) {
      uword h = L.pair_from[i];
      for (uword j = starts[i]; j < starts[i + 1]; ++j) {
        for (uword k = j + 1; k < starts[i + 1]; ++k, ++h) {
          L.slot[h] = static_cast<uword>(
              std::lower_bound(L.lag.begin(), L.lag.end(), all[h]) - L.lag.begin());
          L.sw[L.slot[h]] += wp ? std::sqrt(wp[j] * wp[k]) : 1.0;
        }
      }
    }
  }
  for (const double l : L.lag) {
    if (whole && std::fmod(l, 2.0) == 1.0) L.has_odd = true;
  }
  return L;
}

// Sum of w_jk r_j r_k at each distinct lag.
inline std::vector<double> lag_products(
    const LagTable& L, const vec& r0, const uvec& starts, const vec& time,
    const vec& weights, const int n_threads) {
  const uword M = starts.n_elem - 1;
  const uword N = r0.n_elem;
  const uword* sp = starts.memptr();
  const double* tp = time.memptr();
  vec a = r0;
  if (weights.n_elem == N) a %= arma::sqrt(weights);
  // sqrt(w_j w_k) r_j r_k = (sqrt(w_j) r_j) (sqrt(w_k) r_k)
  const double* ap = a.memptr();
  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 16);
  std::vector<std::vector<double>> loc(static_cast<std::size_t>(threads));
#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double> c(L.lag.size(), 0.0);
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword i = 0; i < M; ++i) {
      uword h = L.dense ? 0 : L.pair_from[i];
      for (uword j = sp[i]; j < sp[i + 1]; ++j) {
        for (uword k = j + 1; k < sp[i + 1]; ++k, ++h) {
          const uword s = L.dense
              ? L.slot[static_cast<uword>((tp[k] - tp[j]) / L.unit)] : L.slot[h];
          c[s] += ap[j] * ap[k];
        }
      }
    }
    loc[static_cast<std::size_t>(tid)] = std::move(c);
  }
  std::vector<double> out(L.lag.size(), 0.0);
  for (const auto& c : loc) {
    for (std::size_t s = 0; s < c.size(); ++s) out[s] += c[s];
  }
  return out;
}

// f(x) = sum_l {W_l c^2 - 2 C_l c}, c = exp(-l e^x), and its derivatives in
// x = log(rate). Up to a constant, f is sum w_jk (r_j r_k - corr_jk)^2.
inline void lag_objective(
    const LagTable& L, const std::vector<double>& C, const double x,
    double& f, double& f1, double& f2) {
  const double rate = std::exp(x);
  f = f1 = f2 = 0.0;
  for (std::size_t s = 0; s < C.size(); ++s) {
    const double u = rate * L.lag[s];
    const double c = std::exp(-u);
    const double wc = L.sw[s] * c;
    f += c * (wc - 2.0 * C[s]);
    const double du = -2.0 * c * (wc - C[s]);
    f1 += u * du;
    f2 += u * du + u * u * c * (4.0 * wc - 2.0 * C[s]);
  }
}

// Global minimum of f over rates with correlation at the longest lag below
// exp(-1e-4). In x = log(rate) every term is a shift of one smooth function, so
// a grid step of 0.2 separates the minima whatever the time unit; each sign
// change of f' is then refined by safeguarded Newton.
inline void search_rate(
    const LagTable& L, const std::vector<double>& C, const int n_threads,
    double& f_best, double& rate_best, bool& upper) {
  constexpr double STEP = 0.2;
  const double x_lo = std::log(1e-4 / L.lag.back());
  const double x_hi = std::log(37.0 / L.lag.front());
  const int n_grid = static_cast<int>(std::ceil((x_hi - x_lo) / STEP)) + 1;
  std::vector<double> f(static_cast<std::size_t>(n_grid));
  std::vector<double> f1(static_cast<std::size_t>(n_grid));
  const int threads = resolve_threads(
      n_threads, static_cast<std::size_t>(n_grid) * C.size(), 16384);
#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
  for (int g = 0; g < n_grid; ++g) {
    double h = 0.0;
    lag_objective(L, C, x_lo + STEP * g, f[static_cast<std::size_t>(g)],
                  f1[static_cast<std::size_t>(g)], h);
  }

  // alpha = 0 (f = 0) and the upper limit are the boundary candidates.
  f_best = 0.0;
  rate_best = std::numeric_limits<double>::infinity();
  upper = false;
  if (f[0] < f_best) {
    f_best = f[0];
    rate_best = std::exp(x_lo);
    upper = true;
  }
  for (std::size_t g = 0; g + 1 < f.size(); ++g) {
    if (!(f1[g] < 0.0 && f1[g + 1] >= 0.0)) continue;
    double lo = x_lo + STEP * static_cast<double>(g);
    double hi = lo + STEP;
    double x = 0.5 * (lo + hi);
    double fx = 0.0, g1 = 0.0, g2 = 0.0;
    for (int it = 0; it < 100; ++it) {
      lag_objective(L, C, x, fx, g1, g2);
      if (g1 == 0.0) break;
      if (g1 < 0.0) lo = x; else hi = x;
      double next = (g2 > 0.0) ? x - g1 / g2 : 0.5 * (lo + hi);
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      const double step = std::abs(next - x);
      x = next;
      if (step <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(x))) break;
    }
    lag_objective(L, C, x, fx, g1, g2);
    if (fx < f_best) {
      f_best = fx;
      rate_best = std::exp(x);
      upper = false;
    }
  }
}

// Working correlation from the standardized score residuals r (E r = 0,
// Var r = 1): equation (5) of Song, Qiu and Tan (2004) with identity H_i and
// pair weights w_jk = sqrt(w_j w_k), that is, the minimizer of
// sum w_jk (r_j r_k - corr_jk)^2 over all within-cluster pairs.
inline WorkCorr estimate_alpha(
    const vec& r0,
    const uvec& starts,
    const vec& time,
    const vec& weights,
    const LagTable& lags,
    const int corr_id,
    const uword max_nj,
    const int n_threads) {

  WorkCorr wc;
  if (corr_id == CORR_IND || max_nj < 2) return wc;

  if (corr_id == CORR_EXC) {
    // Least squares gives the weighted mean of r_j r_k; running sums visit all
    // pairs of a cluster in O(n_i).
    const uword M = starts.n_elem - 1;
    const bool use_weights = (weights.n_elem == r0.n_elem);
    const double* r0p = r0.memptr();
    const double* wp = use_weights ? weights.memptr() : nullptr;
    const uword* sp = starts.memptr();
    const int threads = resolve_threads(n_threads, static_cast<std::size_t>(M), 16);
    double num = 0.0, den = 0.0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:num,den) if(threads > 1)
#endif
    for (uword i = 0; i < M; ++i) {
      double ca = 0.0, cs = 0.0;
      for (uword j = sp[i]; j < sp[i + 1]; ++j) {
        const double s = use_weights ? std::sqrt(wp[j]) : 1.0;
        const double a = s * r0p[j];
        num += a * ca;
        den += s * cs;
        ca += a;
        cs += s;
      }
    }
    if (!(den > 0.0)) return wc;
    // R_i is positive definite for -1/(max n_i - 1) < alpha < 1.
    const double lo = -(1.0 - 1e-4) / static_cast<double>(max_nj - 1);
    const double hi = 1.0 - 1e-4;
    const double raw = num / den;
    wc.alpha = std::min(hi, std::max(lo, raw));
    wc.boundary = (raw <= lo) ? -1 : (raw >= hi ? 1 : 0);
    return wc;
  }

  if (lags.lag.empty()) return wc;
  std::vector<double> C = lag_products(lags, r0, starts, time, weights, n_threads);
  double f = 0.0;
  bool upper = false;
  search_rate(lags, C, n_threads, f, wc.rate, upper);
  const bool signed_alpha = (corr_id == CORR_AR1) && lags.has_odd;
  if (signed_alpha) {
    // alpha < 0: odd lags change sign, so the same search applies to -C_l.
    for (std::size_t s = 0; s < C.size(); ++s) {
      if (std::fmod(lags.lag[s], 2.0) == 1.0) C[s] = -C[s];
    }
    double f_neg = 0.0, rate_neg = 0.0;
    bool upper_neg = false;
    search_rate(lags, C, n_threads, f_neg, rate_neg, upper_neg);
    if (f_neg < f) {
      wc.rate = rate_neg;
      wc.negative = true;
      upper = upper_neg;
    }
  }
  if (upper) {
    wc.boundary = wc.negative ? -1 : 1;
  } else if (!std::isfinite(wc.rate) && !signed_alpha) {
    wc.boundary = -1;
  }
  wc.alpha = wc.negative ? -std::exp(-wc.rate) : std::exp(-wc.rate);
  return wc;
}

// Largest change of the fitted correlation over the shortest, median and
// longest lags, a criterion that does not depend on the time unit.
inline double corr_change(
    const WorkCorr& a, const WorkCorr& b, const LagTable& lags, const int corr_id) {
  if (corr_id == CORR_EXC || lags.lag.empty()) return std::abs(a.alpha - b.alpha);
  double d = 0.0;
  for (const double l : {lags.lag.front(), lags.gap_med, lags.lag.back()}) {
    d = std::max(d, std::abs(a.at(l) - b.at(l)));
  }
  return d;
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
    const WorkCorr& wc,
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
  const double* tp = (time.n_elem == N) ? time.memptr() : nullptr;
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

      apply_Rinv(B_mat, Y_mat, nj, corr_id, wc, tp ? (tp + a) : nullptr);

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

// Observed Jacobian -d psi_beta / d beta' at fixed alpha and phi. `lo` and `hi`
// are the states at eta -+ h, which give central differences of the residual r
// and of the factor c = dmu/deta sqrt(I) in psi = sum (c X)' R^{-1} r.
inline mat beta_jacobian(
    const MarginalState& st,
    const MarginalState& lo,
    const MarginalState& hi,
    const double h,
    const mat& X,
    const uvec& starts,
    const vec& time,
    const vec& weights,
    const int corr_id,
    const WorkCorr& wc) {
  const uword p = X.n_cols;
  const vec sw = (weights.n_elem == X.n_rows)
      ? vec(arma::sqrt(weights)) : vec(X.n_rows, arma::fill::ones);
  const vec dr = (hi.r0 - lo.r0) / (2.0 * h);
  const vec dc = (hi.dmu_sqrtI - lo.dmu_sqrtI) / (2.0 * h);
  const double* tp = (time.n_elem == X.n_rows) ? time.memptr() : nullptr;
  mat J(p, p, arma::fill::zeros);
  mat B, Y;
  for (uword i = 0; i + 1 < starts.n_elem; ++i) {
    const uword a = starts[i], b = starts[i + 1] - 1;
    const mat Xi = X.rows(a, b);
    const vec si = sw.subvec(a, b);
    B.set_size(b - a + 1, p + 1);
    B.col(0) = si % st.r0.subvec(a, b);
    B.cols(1, p) = Xi.each_col() % (si % dr.subvec(a, b));
    apply_Rinv(B, Y, b - a + 1, corr_id, wc, tp ? tp + a : nullptr);
    J -= Xi.t() * (Xi.each_col() % (si % dc.subvec(a, b) % Y.col(0)));
    J -= (Xi.each_col() % (si % st.dmu_sqrtI.subvec(a, b))).t() * Y.cols(1, p);
  }
  return J;
}

// Dispersion-only objective (up to constants) at fixed deviances dev_scale * d,
// whose gradient is the dispersion estimating function; used for Armijo
// backtracking on gamma.
inline bool eval_disp_nll(
    const vec& gamma,
    const vec& dev,
    const mat& Z,
    const vec& off_phi,
    const vec& weights,
    const int disp_link,
    const double dev_scale,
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
    const double term = wt * (0.5 * log_phi + 0.5 * dev_scale * devp[i] * inv_phi);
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
  if (corr_id == simplex_gee::CORR_AR1 || corr_id == simplex_gee::CORR_CAR1) {
    if (time.n_elem != N || !time.is_finite()) {
      Rcpp::stop("Finite 'time' vector of length N is required for AR1 and CAR1 correlation.");
    }
    for (uword m = 0; m + 1 < starts.n_elem; ++m) {
      for (uword j = starts[m]; j + 1 < starts[m + 1]; ++j) {
        if (!(time[j + 1] > time[j])) {
          Rcpp::stop("'time' must be strictly increasing within clusters.");
        }
      }
    }
    if (corr_id == simplex_gee::CORR_AR1 && arma::any(time != arma::floor(time))) {
      Rcpp::stop("'time' must be integer-valued for AR1 correlation.");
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

  // Constant dispersion (one constant Z column, no varying offset) uses the
  // bias-corrected moment estimator sum(d) / (N - p), eq. (10) of Zhang, Qiu and
  // Shi (2016), by scaling d by N / (N - p) in the estimating function. Dispersion
  // submodels use eq. (6) of Song, Qiu and Tan (2004) with S_i = 2 sigma^4.
  const uword n_pos = (weights.n_elem == N)
      ? static_cast<uword>(arma::accu(weights > 0.0)) : N;
  const bool const_disp = (q == 1) && (Z(0, 0) != 0.0) &&
      arma::all(Z.col(0) == Z(0, 0)) &&
      (off_phi.n_elem == 0 || arma::all(off_phi == off_phi[0]));
  if (const_disp && n_pos <= p) {
    Rcpp::stop("More observations than mean parameters are required.");
  }
  const double dev_scale = const_disp
      ? static_cast<double>(n_pos) / static_cast<double>(n_pos - p) : 1.0;

  const uword max_nj = simplex_gee::max_cluster_size(starts);
  vec beta = start.head(p);
  vec gamma = start.tail(q);
  simplex_gee::WorkCorr wc;
  const simplex_gee::LagTable lags =
      (corr_id == simplex_gee::CORR_AR1 || corr_id == simplex_gee::CORR_CAR1)
          ? simplex_gee::build_lags(starts, time, weights)
          : simplex_gee::LagTable();

  auto st = simplex_gee::evaluate_marginal(
      beta, gamma, y, log_yv, inv_yv, X, Z, off_mu, off_phi,
      mean_link, disp_link, dev_scale, n_threads);
  if (!st.valid) {
    Rcpp::stop("Initial parameter vector produces a non-finite GEE evaluation.");
  }

  int convergence = 1;
  int iter_done = 0;
  double ridge_max = 0.0;  // largest ridge used in the Fisher-scoring steps
  std::string message = "Maximum number of iterations reached.";

  for (int iter = 0; iter < maxit; ++iter) {
    Rcpp::checkUserInterrupt();
    iter_done = iter + 1;

    const vec beta_prev = beta;
    const vec gamma_prev = gamma;
    const simplex_gee::WorkCorr wc_prev = wc;

    // 1. Estimate working correlation parameter alpha from current residuals.
    wc = simplex_gee::estimate_alpha(
        st.r0, starts, time, weights, lags, corr_id, max_nj, n_threads);

    // 2. Assemble beta estimating equation and sensitivity matrix.
    auto assem = simplex_gee::assemble_gee(
        st, X, Z, starts, time, weights, corr_id, wc, n_threads,
        /*need_gamma=*/false, /*need_final=*/false);

    // 3. Damped Gauss-Newton / Fisher-scoring update for beta.
    if (p > 0) {
      vec delta_beta;
      double ridge = 0.0;
      if (!simplex_gee::solve_spd_ridge(assem.S_bb, assem.psi_beta, delta_beta, ridge)) {
        convergence = 2;
        message = "Singular sensitivity matrix during mean parameter update.";
        break;
      }
      ridge_max = std::max(ridge_max, ridge);
      // Norm of the estimating function in units of its model-based SD at the
      // same point, which does not vanish as the fitted means reach 0 or 1.
      auto psi_norm = [](const simplex_gee::GeeAssembly& a) {
        return arma::norm(a.psi_beta / arma::sqrt(a.S_bb.diag()), 2);
      };
      const double psi0_norm = psi_norm(assem);
      const vec beta0 = beta;
      double best_norm = std::numeric_limits<double>::infinity();

      // Backtracking along `delta`; keeps the point with the smallest norm.
      auto search = [&](const vec& delta, const int max_halving) {
        double lam = 1.0;
        for (int ls = 0; ls < max_halving; ++ls, lam *= 0.5) {
          const vec b_try = beta0 + lam * delta;
          auto st_try = simplex_gee::evaluate_marginal(
              b_try, gamma, y, log_yv, inv_yv, X, Z, off_mu, off_phi,
              mean_link, disp_link, dev_scale, n_threads);
          if (!st_try.valid) continue;
          const auto a_try = simplex_gee::assemble_gee(
              st_try, X, Z, starts, time, weights, corr_id, wc, n_threads,
              /*need_gamma=*/false, /*need_final=*/false);
          const double n_try = psi_norm(a_try);
          if (!std::isfinite(n_try)) continue;
          const bool ok = n_try <= psi0_norm * (1.0 - 1e-4 * lam) ||
              n_try <= std::max(tol * 0.1, 1e-11);
          if (n_try < best_norm) {
            best_norm = n_try;
            beta = b_try;
            st = std::move(st_try);
          }
          if (ok) return true;
        }
        return false;
      };

      // When scoring needs strong damping, R_i is far from the correlation of
      // the residuals and S is a poor Jacobian: use a Newton step instead.
      const simplex_gee::MarginalState st0 = st;
      if (!search(delta_beta, 3)) {
        constexpr double h = 1e-5;
        const vec base = (off_mu.n_elem == N) ? off_mu : vec(N, arma::fill::zeros);
        const auto lo = simplex_gee::evaluate_marginal(
            beta0, gamma, y, log_yv, inv_yv, X, Z, base - h, off_phi,
            mean_link, disp_link, dev_scale, n_threads);
        const auto hi = simplex_gee::evaluate_marginal(
            beta0, gamma, y, log_yv, inv_yv, X, Z, base + h, off_phi,
            mean_link, disp_link, dev_scale, n_threads);
        vec newton;
        bool done = false;
        if (lo.valid && hi.valid) {
          const mat J = simplex_gee::beta_jacobian(
              st0, lo, hi, h, X, starts, time, weights, corr_id, wc);
          if (arma::solve(newton, J, assem.psi_beta, arma::solve_opts::no_approx) &&
              newton.is_finite()) {
            done = search(newton, 12);
          }
        }
        if (!done) search(delta_beta, 25);
      }
    }

    // 4. Damped Fisher-scoring update for gamma with Armijo backtracking on
    //    the marginal dispersion NLL (safeguards sqrt/identity domain phi > 0).
    if (q > 0) {
      auto assem_g = simplex_gee::assemble_gee(
          st, X, Z, starts, time, weights, corr_id, wc, n_threads,
          /*need_gamma=*/true, /*need_final=*/false);

      vec delta_gamma;
      double ridge = 0.0;
      if (!simplex_gee::solve_spd_ridge(assem_g.S_gg, assem_g.psi_gamma, delta_gamma, ridge)) {
        convergence = 2;
        message = "Singular sensitivity matrix during dispersion parameter update.";
        break;
      }
      ridge_max = std::max(ridge_max, ridge);

      double dnll0 = 0.0;
      simplex_gee::eval_disp_nll(
          gamma, st.dev, Z, off_phi, weights, disp_link, dev_scale, n_threads, dnll0);
      const double slope = -arma::dot(assem_g.psi_gamma, delta_gamma);

      double lam = 1.0;
      bool gamma_ok = false;
      for (int ls = 0; ls < 35; ++ls) {
        const vec g_try = gamma + lam * delta_gamma;
        double dnll_try = 0.0;
        if (simplex_gee::eval_disp_nll(
                g_try, st.dev, Z, off_phi, weights, disp_link, dev_scale, n_threads, dnll_try)) {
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
            mean_link, disp_link, dev_scale, n_threads);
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
    const double d_alpha = simplex_gee::corr_change(wc, wc_prev, lags, corr_id);

    if (trace) {
      Rcpp::Rcout << "gee_iter=" << iter_done
                  << std::setprecision(8)
                  << " alpha=" << wc.alpha
                  << " rel_step=" << rel_step
                  << " d_alpha=" << d_alpha << '\n';
    }

    const bool alpha_done = (corr_id == simplex_gee::CORR_IND) || (iter >= 1 && d_alpha <= tol);
    if (alpha_done && rel_step <= tol) {
      // Confirm estimating equation residuals are also small.
      const simplex_gee::WorkCorr wc_chk = simplex_gee::estimate_alpha(
          st.r0, starts, time, weights, lags, corr_id, max_nj, n_threads);
      auto chk = simplex_gee::assemble_gee(
          st, X, Z, starts, time, weights, corr_id, wc_chk, n_threads,
          /*need_gamma=*/true, /*need_final=*/false);
      // The undamped scoring step must also be small: a step shortened by the
      // line search does not show that the equations are solved.
      vec full_b, full_g;
      double rd = 0.0;
      const bool solved =
          (p == 0 || simplex_gee::solve_spd_ridge(chk.S_bb, chk.psi_beta, full_b, rd)) &&
          (q == 0 || simplex_gee::solve_spd_ridge(chk.S_gg, chk.psi_gamma, full_g, rd));
      const double full_step = std::max(
          (p > 0 && solved) ? arma::abs(full_b).max() : 0.0,
          (q > 0 && solved) ? arma::abs(full_g).max() : 0.0) / (1.0 + max_th);
      if (solved && full_step <= 10.0 * tol) {
        wc = wc_chk;
        convergence = 0;
        message = "Converged: parameter and correlation tolerances satisfied.";
        break;
      }
    }
  }

  // Final pass at the estimates: bread, meat, sandwich vcov, independence
  // logLik and expected information, QIC, and QICu.
  wc = simplex_gee::estimate_alpha(
      st.r0, starts, time, weights, lags, corr_id, max_nj, n_threads);
  auto fin = simplex_gee::assemble_gee(
      st, X, Z, starts, time, weights, corr_id, wc, n_threads,
      /*need_gamma=*/true, /*need_final=*/true);

  mat S(d, d, arma::fill::zeros);
  if (p > 0) S.submat(0, 0, p - 1, p - 1) = fin.S_bb;
  if (q > 0) S.submat(p, p, d - 1, d - 1) = fin.S_gg;

  // A singular sensitivity matrix yields a pseudo-inverse, flagged for R.
  mat S_inv;
  bool vcov_pseudo = false;
  // Singularity is judged with a unit diagonal, free of the covariate units.
  const vec s_d = 1.0 / arma::sqrt(arma::clamp(S.diag(), 1e-300, arma::datum::inf));
  const double s_rc = arma::rcond(S % (s_d * s_d.t()));
  if (!(s_rc > 1e-14) || !arma::inv_sympd(S_inv, S)) {
    vcov_pseudo = true;
    if (!arma::pinv(S_inv, S, 1e-13 * arma::norm(S, 2))) {
      S_inv.set_size(d, d);
      S_inv.fill(NA_REAL);
    }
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

  vec par(d);
  if (p > 0) par.head(p) = beta;
  if (q > 0) par.tail(q) = gamma;

  return List::create(
    Named("par") = par,
    Named("beta") = beta,
    Named("gamma") = gamma,
    Named("alpha") = wc.alpha,
    Named("log_alpha") = (corr_id == simplex_gee::CORR_CAR1) ? -wc.rate : NA_REAL,
    Named("alpha_boundary") = wc.boundary,
    Named("vcov_robust") = vcov_robust,
    Named("vcov_naive") = S_inv,
    Named("bread") = S,
    Named("meat") = fin.meat,
    Named("logLik_ind") = fin.logLik_ind,
    Named("info_ind") = info_ind,
    Named("QIC") = qic,
    Named("QICu") = qicu,
    Named("ridge_max") = ridge_max,
    Named("vcov_pseudo") = vcov_pseudo,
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
