// simplex_fast.cpp
// High-performance simplex regression with variable dispersion and
// distribution functions. Native C++17 / OpenMP backend for fastsimplexreg.

// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppArmadillo.h>
#include "simplex_common.h"
#include <cmath>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
  #include <omp.h>
#endif

using arma::mat;
using arma::vec;
using arma::uword;
using Rcpp::List;
using Rcpp::Named;

namespace simplex_fast {

// Precompute log(y * (1 - y)) and 1 / (y * (1 - y)) once per data vector.
// Entries for y outside (0, 1) are left at zero and rejected by the evaluator.
inline void make_yv_cache(const vec& y, vec& log_yv, vec& inv_yv,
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

struct EvalHessResult {
  double nll;
  vec grad;
  mat hess;
  bool valid;
  int n_saturated = 0;
};

// Link-templated evaluator of NLL, analytic gradient, and (optionally) either
// the exact observed Hessian or the exact expected Fisher information.
// When `row_major` is true, `X_mat` is Xt (p x n) and `Z_mat` is Zt (q x n)
// so each observation's design rows are contiguous in memory.
template <int Link>
EvalHessResult eval_fast_link(
    const vec& theta,
    const vec& y,
    const mat& X_mat,
    const mat& Z_mat,
    const bool row_major,
    const vec& off_mu,
    const vec& off_phi,
    const vec& log_yv,
    const vec& inv_yv,
    const int n_threads,
    const bool need_grad,
    const bool need_hess,
    const bool use_fisher,
    const int disp_link = DISP_LOG,
    const vec& weights = vec()) {

  const uword n = y.n_elem;
  const uword p = row_major ? X_mat.n_rows : X_mat.n_cols;
  const uword q = row_major ? Z_mat.n_rows : Z_mat.n_cols;
  const uword d = p + q;

  auto fail = [&]() {
    return EvalHessResult{
      std::numeric_limits<double>::infinity(),
      need_grad ? vec(d, arma::fill::zeros) : vec(),
      need_hess ? mat(d, d, arma::fill::zeros) : mat(),
      false,
      0
    };
  };

  const uword x_obs = row_major ? X_mat.n_cols : X_mat.n_rows;
  const uword z_obs = row_major ? Z_mat.n_cols : Z_mat.n_rows;
  if (theta.n_elem != d || x_obs != n || z_obs != n ||
      (off_mu.n_elem != 0 && off_mu.n_elem != n) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != n) ||
      (weights.n_elem != 0 && weights.n_elem != n) ||
      disp_link < DISP_LOG || disp_link > DISP_IDENTITY) {
    return fail();
  }

  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const double* yp = y.memptr();
  const double* Xp = X_mat.memptr();
  const double* Zp = Z_mat.memptr();
  const double* ly = log_yv.memptr();
  const double* iy = inv_yv.memptr();
  const bool use_off_mu = (off_mu.n_elem == n);
  const bool use_off_phi = (off_phi.n_elem == n);
  const bool use_weights = (weights.n_elem == n);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const bool need_obs_hess = need_hess && !use_fisher;
  const int threads = resolve_threads(n_threads, static_cast<std::size_t>(n), 1024);

  std::vector<double> nll_local(static_cast<std::size_t>(threads), 0.0);
  std::vector<double> nll_comp(static_cast<std::size_t>(threads), 0.0);
  std::vector<int> sat_local(static_cast<std::size_t>(threads), 0);
  std::vector<std::vector<double>> grad_local(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> grad_comp(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> hbb_local(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> hbg_local(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> hgg_local(static_cast<std::size_t>(threads));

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
    std::vector<double> gs(need_grad ? d : 0, 0.0);
    std::vector<double> gc(need_grad ? d : 0, 0.0);
    std::vector<double> gb(need_grad ? d : 0, 0.0);
    std::vector<double> hbb(need_hess ? p * p : 0, 0.0);
    std::vector<double> hbg(need_obs_hess ? p * q : 0, 0.0);
    std::vector<double> hgg(need_hess ? q * q : 0, 0.0);

    constexpr uword BLOCK = 256;
    double blk_nll = 0.0;
    uword in_blk = 0;
    auto flush_block = [&]() {
      two_sum_acc(local_nll, local_nll_c, blk_nll);
      blk_nll = 0.0;
      if (need_grad) {
        for (uword j = 0; j < d; ++j) {
          two_sum_acc(gs[j], gc[j], gb[j]);
          gb[j] = 0.0;
        }
      }
      in_blk = 0;
    };

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword i = 0; i < n; ++i) {
      const double yi = yp[i];
      if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
        invalid = 1;
        continue;
      }

      double eta_mu_i = 0.0;
      double eta_phi_i = 0.0;
      const double* xi = nullptr;
      const double* zi = nullptr;
      if (row_major) {
        xi = Xp + i * p;
        zi = Zp + i * q;
        for (uword j = 0; j < p; ++j) eta_mu_i += xi[j] * beta[j];
        for (uword j = 0; j < q; ++j) eta_phi_i += zi[j] * gamma[j];
      } else {
        for (uword j = 0; j < p; ++j) eta_mu_i += Xp[j * n + i] * beta[j];
        for (uword j = 0; j < q; ++j) eta_phi_i += Zp[j * n + i] * gamma[j];
      }
      if (use_off_mu) eta_mu_i += omu[i];
      if (use_off_phi) eta_phi_i += ophi[i];

      if (!std::isfinite(eta_mu_i) || !std::isfinite(eta_phi_i)) {
        invalid = 1;
        continue;
      }

      double mu = 0.0, dmu = 0.0, d2mu = 0.0;
      bool sat = false;
      bool link_ok = false;
      if (need_obs_hess) {
        link_ok = mean_deriv2_from_eta_t<Link>(eta_mu_i, mu, dmu, d2mu, &sat);
      } else {
        link_ok = mean_from_eta_t<Link>(eta_mu_i, mu, dmu, &sat);
      }
      if (!link_ok) {
        invalid = 1;
        continue;
      }
      if (sat) ++local_sat;

      double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
      double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
      if (!disp_from_eta(eta_phi_i, disp_link, phi, log_phi, inv_phi,
                         dphi_over_phi, dphi, d2phi)) {
        invalid = 1;
        continue;
      }

      const double wi = use_weights ? wp[i] : 1.0;
      // For the logit link u = mu (1 - mu) equals dmu/deta exactly, which avoids
      // the rounding of 1 - mu as mu -> 1.
      const double u = (Link == LOGIT && !sat) ? dmu : mu * (1.0 - mu);
      const double inv_u = 1.0 / u;
      const double inv_u2 = inv_u * inv_u;
      const double diff = yi - mu;
      const double inv_v = iy[i];
      const double dev = diff * diff * inv_v * inv_u2;
      const double dev_inv_phi = dev * inv_phi;

      const double loglik_i = -0.5 * (LOG_2PI + log_phi)
                            - 1.5 * ly[i]
                            - 0.5 * dev_inv_phi;
      if (!std::isfinite(loglik_i)) {
        invalid = 1;
        continue;
      }
      blk_nll -= wi * loglik_i;

      double score_mu = 0.0;
      double score_phi = 0.0;
      double neg_d2_phi = 0.0;
      double fisher_phi = 0.0;
      double dl_dmu = 0.0;
      double P = 0.0;

      if (need_grad || need_hess) {
        disp_score_hess(dev, inv_phi, dphi_over_phi, dphi, d2phi, disp_link,
                        score_phi, neg_d2_phi, fisher_phi);
      }
      if (need_grad || need_obs_hess) {
        const double inv_u3 = inv_u2 * inv_u;
        P = diff * (mu * mu - 2.0 * mu * yi + yi);
        dl_dmu = P * inv_v * inv_phi * inv_u3;
        score_mu = dl_dmu * dmu;
      }

      if (need_grad) {
        const double w_smu = wi * score_mu;
        const double w_sphi = wi * score_phi;
        if (row_major) {
          for (uword j = 0; j < p; ++j) gb[j] -= xi[j] * w_smu;
          for (uword j = 0; j < q; ++j) gb[p + j] -= zi[j] * w_sphi;
        } else {
          for (uword j = 0; j < p; ++j) gb[j] -= Xp[j * n + i] * w_smu;
          for (uword j = 0; j < q; ++j) gb[p + j] -= Zp[j * n + i] * w_sphi;
        }
      }

      if (need_hess) {
        double w_bb = 0.0;
        double w_bg = 0.0;
        double w_gg = 0.0;
        if (use_fisher) {
          w_bb = wi * simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi);
          w_gg = wi * fisher_phi;
        } else {
          const double inv_u4 = inv_u2 * inv_u2;
          const double Pprime = -3.0 * mu * mu + 6.0 * mu * yi - 2.0 * yi * yi - yi;
          const double uprime = 1.0 - 2.0 * mu;
          const double d2l_dmu2 = inv_v * inv_phi * (Pprime * u - 3.0 * P * uprime) * inv_u4;
          const double d2l_deta2 = d2l_dmu2 * dmu * dmu + dl_dmu * d2mu;
          w_bb = wi * (-d2l_deta2);
          w_bg = wi * dphi_over_phi * score_mu;
          w_gg = wi * neg_d2_phi;
        }

        if (row_major) {
          for (uword j = 0; j < p; ++j) {
            const double w_xj = w_bb * xi[j];
            double* row_j = hbb.data() + j * p;
            for (uword k = j; k < p; ++k) row_j[k] += w_xj * xi[k];
          }
          if (need_obs_hess) {
            for (uword j = 0; j < p; ++j) {
              const double w_xj = w_bg * xi[j];
              double* row_j = hbg.data() + j * q;
              for (uword k = 0; k < q; ++k) row_j[k] += w_xj * zi[k];
            }
          }
          for (uword j = 0; j < q; ++j) {
            const double w_zj = w_gg * zi[j];
            double* row_j = hgg.data() + j * q;
            for (uword k = j; k < q; ++k) row_j[k] += w_zj * zi[k];
          }
        } else {
          for (uword j = 0; j < p; ++j) {
            const double xij = Xp[j * n + i];
            const double w_xj = w_bb * xij;
            double* row_j = hbb.data() + j * p;
            for (uword k = j; k < p; ++k) row_j[k] += w_xj * Xp[k * n + i];
          }
          if (need_obs_hess) {
            for (uword j = 0; j < p; ++j) {
              const double w_xj = w_bg * Xp[j * n + i];
              double* row_j = hbg.data() + j * q;
              for (uword k = 0; k < q; ++k) row_j[k] += w_xj * Zp[k * n + i];
            }
          }
          for (uword j = 0; j < q; ++j) {
            const double zij = Zp[j * n + i];
            const double w_zj = w_gg * zij;
            double* row_j = hgg.data() + j * q;
            for (uword k = j; k < q; ++k) row_j[k] += w_zj * Zp[k * n + i];
          }
        }
      }

      if (++in_blk == BLOCK) flush_block();
    }
    flush_block();

    const std::size_t utid = static_cast<std::size_t>(tid);
    nll_local[utid] = local_nll;
    nll_comp[utid] = local_nll_c;
    sat_local[utid] = local_sat;
    if (need_grad) {
      grad_local[utid] = std::move(gs);
      grad_comp[utid] = std::move(gc);
    }
    if (need_hess) {
      hbb_local[utid] = std::move(hbb);
      if (need_obs_hess) hbg_local[utid] = std::move(hbg);
      hgg_local[utid] = std::move(hgg);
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
  for (const int value : sat_local) n_saturated += value;

  vec grad;
  if (need_grad) {
    grad.zeros(d);
    vec grad_c(d, arma::fill::zeros);
    for (std::size_t t = 0; t < grad_local.size(); ++t) {
      if (grad_local[t].empty()) continue;
      for (uword j = 0; j < d; ++j) {
        two_sum_acc(grad[j], grad_c[j], grad_local[t][j]);
        grad_c[j] += grad_comp[t][j];
      }
    }
    grad += grad_c;
  }

  mat hess;
  if (need_hess) {
    hess.zeros(d, d);
    for (std::size_t t = 0; t < hbb_local.size(); ++t) {
      if (hbb_local[t].empty()) continue;
      const auto& hb = hbb_local[t];
      for (uword j = 0; j < p; ++j) {
        for (uword k = j; k < p; ++k) {
          hess(j, k) += hb[j * p + k];
        }
      }
      if (need_obs_hess && !hbg_local[t].empty()) {
        const auto& hc = hbg_local[t];
        for (uword j = 0; j < p; ++j) {
          for (uword k = 0; k < q; ++k) {
            hess(j, p + k) += hc[j * q + k];
          }
        }
      }
      if (!hgg_local[t].empty()) {
        const auto& hg = hgg_local[t];
        for (uword j = 0; j < q; ++j) {
          for (uword k = j; k < q; ++k) {
            hess(p + j, p + k) += hg[j * q + k];
          }
        }
      }
    }
    // Symmetrize from upper triangle.
    for (uword j = 0; j < d; ++j) {
      for (uword k = j + 1; k < d; ++k) {
        hess(k, j) = hess(j, k);
      }
    }
  }

  if (!std::isfinite(nll) ||
      (need_grad && !grad.is_finite()) ||
      (need_hess && !hess.is_finite())) {
    return fail();
  }

  return EvalHessResult{nll, std::move(grad), std::move(hess), true, n_saturated};
}

inline EvalHessResult eval_fast(
    const vec& theta,
    const vec& y,
    const mat& X_mat,
    const mat& Z_mat,
    const bool row_major,
    const vec& off_mu,
    const vec& off_phi,
    const vec& log_yv,
    const vec& inv_yv,
    const int mean_link,
    const int n_threads,
    const bool need_grad,
    const bool need_hess,
    const bool use_fisher,
    const int disp_link = DISP_LOG,
    const vec& weights = vec()) {

  switch (mean_link) {
    case LOGIT:
      return eval_fast_link<LOGIT>(theta, y, X_mat, Z_mat, row_major, off_mu, off_phi,
                                   log_yv, inv_yv, n_threads, need_grad, need_hess,
                                   use_fisher, disp_link, weights);
    case PROBIT:
      return eval_fast_link<PROBIT>(theta, y, X_mat, Z_mat, row_major, off_mu, off_phi,
                                    log_yv, inv_yv, n_threads, need_grad, need_hess,
                                    use_fisher, disp_link, weights);
    case CLOGLOG:
      return eval_fast_link<CLOGLOG>(theta, y, X_mat, Z_mat, row_major, off_mu, off_phi,
                                     log_yv, inv_yv, n_threads, need_grad, need_hess,
                                     use_fisher, disp_link, weights);
    case NEGLOG:
      return eval_fast_link<NEGLOG>(theta, y, X_mat, Z_mat, row_major, off_mu, off_phi,
                                    log_yv, inv_yv, n_threads, need_grad, need_hess,
                                    use_fisher, disp_link, weights);
    case CAUCHIT:
      return eval_fast_link<CAUCHIT>(theta, y, X_mat, Z_mat, row_major, off_mu, off_phi,
                                     log_yv, inv_yv, n_threads, need_grad, need_hess,
                                     use_fisher, disp_link, weights);
    default: {
      const uword d = theta.n_elem;
      return EvalHessResult{
        std::numeric_limits<double>::infinity(),
        need_grad ? vec(d, arma::fill::zeros) : vec(),
        need_hess ? mat(d, d, arma::fill::zeros) : mat(),
        false,
        0
      };
    }
  }
}

// Cancellation-free inverse-Gaussian draw via the Michael-Schucany-Haas
// transformation. Writes r = 1 + w/2 + sqrt(w(1 + w/4)) with w = mean*tau*z
// so the smaller root x = mean / r and acceptance probability r / (r + 1)
// never suffer catastrophic cancellation even at extreme tau.
// Calls R's RNG and must run in serial code only.
inline double inv_gaussian_one(const double mean, const double tau) {
  const double z_norm = R::norm_rand();
  const double z = z_norm * z_norm;
  const double w = mean * tau * z;
  const double r = (w > 1e150)
      ? (1.0 + w)
      : (1.0 + 0.5 * w + std::sqrt(w * (1.0 + 0.25 * w)));
  double x = mean / r;
  const double p_small = std::isfinite(r) ? (r / (r + 1.0)) : 1.0;
  if (R::unif_rand() > p_small) {
    x = mean * r;
  }
  return x;
}

// Pure C++ thread-safe log of one tail of the simplex distribution in closed form.
inline double simplex_logtail_core(const double u, const double v,
                                   const double A, const double B,
                                   const double diff, const double c,
                                   const double phi) noexcept {
  constexpr double NINF = -std::numeric_limits<double>::infinity();
  const double s = u * std::sqrt(phi * v);
  if (!(s > 0.0) || !std::isfinite(s)) return (diff >= 0.0) ? 0.0 : NINF;
  const double a = diff / s;
  if (!std::isfinite(a)) return (a > 0.0) ? 0.0 : NINF;

  double lm_neg_a = 0.0;
  const double t1 = log_phi_cdf_cpp(a, a < 0.0 ? &lm_neg_a : nullptr);
  if (c == 0.0) return t1;

  const double lc = std::log(std::fabs(c));
  const double lmb = log_mills_cpp((A + B) / s);
  if (a >= 0.0) {
    const double lt2 = lc - 0.5 * a * a - HALF_LOG_2PI + lmb;
    if (c > 0.0) {
      const double m = std::max(t1, lt2);
      return m + std::log(std::exp(t1 - m) + std::exp(lt2 - m));
    }
    if (lt2 >= t1) return NINF;
    return t1 + fast_log1mexp(lt2 - t1);
  }
  const double d = lc + lmb - lm_neg_a;
  if (c > 0.0) return t1 + std::log1p(std::exp(d));
  if (d >= 0.0) return NINF;
  return t1 + fast_log1mexp(d);
}

// Pure C++ log of one tail at a single point: lower = true gives log P(Y <= q)
// and lower = false gives log P(Y > q).
inline double simplex_logtail_one(const double q, const double mu, const double phi,
                                  const bool lower) noexcept {
  constexpr double NINF = -std::numeric_limits<double>::infinity();
  if (q <= 0.0) return lower ? NINF : 0.0;
  if (q >= 1.0) return lower ? 0.0 : NINF;
  const double qbar = 1.0 - q, mubar = 1.0 - mu;
  const double u = mu * mubar, v = q * qbar;
  const double A = q * mubar, B = mu * qbar;
  const double diff = q - mu, c = 1.0 - 2.0 * mu;
  auto tail = [&](const bool lw) {
    return lw ? simplex_logtail_core(u, v, A, B, diff, c, phi)
              : simplex_logtail_core(u, v, B, A, -diff, -c, phi);
  };
  double lt = tail(lower);
  if (lt > -LOG_2) {
    const double lo = tail(!lower);
    if (lo < 0.0) {
      lt = fast_log1mexp(lo);
      if (lt == 0.0) lt = 0.0;
    }
  }
  return (lt > 0.0) ? 0.0 : lt;
}

// Simplex quantile from the log of a tail probability via safeguarded
// Newton-bisection.
inline double simplex_quantile_one(double lp, const double mu, const double phi,
                                   bool lower) noexcept {
  if (!(lp > -std::numeric_limits<double>::infinity())) return lower ? 0.0 : 1.0;
  if (!(lp < 0.0)) return lower ? 1.0 : 0.0;
  if (lp > -LOG_2) { lp = fast_log1mexp(lp); lower = !lower; }

  constexpr double TOL = 10.0 * std::numeric_limits<double>::epsilon();
  double lo = 0.0, hi = 1.0;
  double y = mu;
  double dy_old = 1.0, dy = 1.0;

  for (int it = 0; it < 200; ++it) {
    const double lt = simplex_logtail_one(y, mu, phi, lower);
    const double g = lt - lp;
    if (std::isnan(g)) return std::numeric_limits<double>::quiet_NaN();
    if (g == 0.0) return y;
    if ((g > 0.0) == lower) hi = y; else lo = y;

    const double r = std::exp(simplex_logpdf(y, mu, phi) - lt);
    const double dg = lower ? r : -r;

    const bool newton_ok =
        (r > 0.0) && std::isfinite(r) &&
        (((y - hi) * dg - g) * ((y - lo) * dg - g) <= 0.0) &&
        (std::abs(2.0 * g) <= std::abs(dy_old * dg));

    dy_old = dy;
    if (newton_ok) {
      dy = g / dg;
      y -= dy;
    } else {
      dy = 0.5 * (hi - lo);
      y = lo + dy;
    }
    if (std::abs(dy) <= TOL * y || hi - lo <= TOL * y) break;
  }
  return y;
}

// Root mean square of each column of M over the rows with positive weight; 1 for
// a zero or non-finite column. Dividing by it makes a fit independent of units.
inline vec column_rms(const mat& M, const vec& weights) {
  const uword n = M.n_rows;
  const bool use_w = weights.n_elem == n;
  vec s(M.n_cols, arma::fill::ones);
  for (uword j = 0; j < M.n_cols; ++j) {
    const double* col = M.colptr(j);
    double m = 0.0;
    double cnt = 0.0;
    for (uword i = 0; i < n; ++i) {
      if (use_w && !(weights[i] > 0.0)) continue;
      m = std::max(m, std::abs(col[i]));
      cnt += 1.0;
    }
    if (!(m > 0.0) || !std::isfinite(m)) continue;
    double ss = 0.0;
    for (uword i = 0; i < n; ++i) {
      if (use_w && !(weights[i] > 0.0)) continue;
      const double r = col[i] / m;
      ss += r * r;
    }
    const double v = m * std::sqrt(ss / cnt);
    if (v > 0.0 && std::isfinite(v)) s[j] = v;
  }
  return s;
}

// M with column j divided by s[j].
inline mat scale_columns(const mat& M, const vec& s) {
  mat out = M;
  for (uword j = 0; j < out.n_cols; ++j) {
    if (s[j] != 1.0) out.col(j) /= s[j];
  }
  return out;
}

} // namespace simplex_fast


// Fast simplex density in C++.
// [[Rcpp::export]]
Rcpp::NumericVector dsimplex_cpp(
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi,
    const bool log = false,
    const int n_threads = 1) {

  const R_xlen_t ny = y.size(), nm = mu.size(), np = phi.size();
  if (ny == 0 || nm == 0 || np == 0) return Rcpp::NumericVector(0);
  const R_xlen_t n = std::max(ny, std::max(nm, np));

  Rcpp::NumericVector out(n);
  const double* yp = y.begin();
  const double* mp = mu.begin();
  const double* pp = phi.begin();
  double* outp = out.begin();

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);
  constexpr double QNAN = std::numeric_limits<double>::quiet_NaN();
  constexpr double NINF = -std::numeric_limits<double>::infinity();
  int any_bad = 0;
  constexpr R_xlen_t CHUNK = 1 << 16;

  if (nm == 1 && np == 1) {
    const double m0 = mp[0];
    const double p0 = pp[0];
    const bool mp_nan = std::isnan(m0) || std::isnan(p0);
    const bool mp_bad = !mp_nan && (!(m0 > 0.0 && m0 < 1.0) || !(p0 > 0.0) ||
                                    !std::isfinite(m0) || !std::isfinite(p0));
    if (mp_nan) {
      for (R_xlen_t i = 0; i < n; ++i) outp[i] = yp[i] + m0 + p0;
    } else if (mp_bad) {
      for (R_xlen_t i = 0; i < n; ++i) {
        const double yi = yp[i];
        if (std::isnan(yi)) {
          outp[i] = yi + m0 + p0;
        } else {
          outp[i] = QNAN;
          any_bad = 1;
        }
      }
    } else {
      const double c0 = -0.5 * (simplex_fast::LOG_2PI + std::log(p0));
      const double u = m0 * (1.0 - m0);
      const double inv_2phi_u2 = 0.5 / (p0 * u * u);
      for (R_xlen_t base = 0; base < n; base += CHUNK) {
        Rcpp::checkUserInterrupt();
        const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
        #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
        for (R_xlen_t i = base; i < hi; ++i) {
          const double yi = yp[i];
          if (std::isnan(yi)) {
            outp[i] = yi + m0 + p0;
            continue;
          }
          if (!(yi > 0.0 && yi < 1.0)) {
            outp[i] = log ? NINF : 0.0;
            continue;
          }
          const double v = yi * (1.0 - yi);
          const double diff = yi - m0;
          const double ld = c0 - 1.5 * std::log(v) - (diff * diff / v) * inv_2phi_u2;
          outp[i] = log ? ld : std::exp(ld);
        }
      }
    }
  } else if (ny == n && nm == n && np == n) {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double yi = yp[i];
        const double mui = mp[i];
        const double phii = pp[i];
        if (std::isnan(yi) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = yi + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        if (!(yi > 0.0 && yi < 1.0)) {
          outp[i] = log ? NINF : 0.0;
          continue;
        }
        const double ld = simplex_fast::simplex_logpdf(yi, mui, phii);
        outp[i] = log ? ld : std::exp(ld);
      }
    }
  } else {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double yi = yp[i % ny];
        const double mui = mp[i % nm];
        const double phii = pp[i % np];
        if (std::isnan(yi) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = yi + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        if (!(yi > 0.0 && yi < 1.0)) {
          outp[i] = log ? NINF : 0.0;
          continue;
        }
        const double ld = simplex_fast::simplex_logpdf(yi, mui, phii);
        outp[i] = log ? ld : std::exp(ld);
      }
    }
  }

  out.attr("n_invalid_par") = any_bad;
  return out;
}


// Simplex distribution function in C++.
// [[Rcpp::export]]
Rcpp::NumericVector psimplex_cpp(
    const Rcpp::NumericVector& q,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi,
    const bool lower_tail = true,
    const bool log_p = false,
    const int n_threads = 1) {

  const R_xlen_t nq = q.size(), nm = mu.size(), np = phi.size();
  if (nq == 0 || nm == 0 || np == 0) return Rcpp::NumericVector(0);
  const R_xlen_t n = std::max(nq, std::max(nm, np));

  Rcpp::NumericVector out(n);
  const double* qp = q.begin();
  const double* mp = mu.begin();
  const double* pp = phi.begin();
  double* outp = out.begin();

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 1024);
  constexpr double QNAN = std::numeric_limits<double>::quiet_NaN();
  int any_bad = 0;
  constexpr R_xlen_t CHUNK = 1 << 16;

  if (nm == 1 && np == 1) {
    const double m0 = mp[0];
    const double p0 = pp[0];
    const bool mp_nan = std::isnan(m0) || std::isnan(p0);
    const bool mp_bad = !mp_nan && (!(m0 > 0.0 && m0 < 1.0) || !(p0 > 0.0) ||
                                    !std::isfinite(m0) || !std::isfinite(p0));
    if (mp_nan) {
      for (R_xlen_t i = 0; i < n; ++i) outp[i] = qp[i] + m0 + p0;
    } else if (mp_bad) {
      for (R_xlen_t i = 0; i < n; ++i) {
        const double qi = qp[i];
        if (std::isnan(qi)) {
          outp[i] = qi + m0 + p0;
        } else {
          outp[i] = QNAN;
          any_bad = 1;
        }
      }
    } else {
      for (R_xlen_t base = 0; base < n; base += CHUNK) {
        Rcpp::checkUserInterrupt();
        const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
        #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
        for (R_xlen_t i = base; i < hi; ++i) {
          const double qi = qp[i];
          if (std::isnan(qi)) {
            outp[i] = qi + m0 + p0;
            continue;
          }
          const double lv = simplex_fast::simplex_logtail_one(qi, m0, p0, lower_tail);
          outp[i] = log_p ? lv : std::min(1.0, std::max(0.0, std::exp(lv)));
        }
      }
    }
  } else if (nq == n && nm == n && np == n) {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double qi = qp[i];
        const double mui = mp[i];
        const double phii = pp[i];
        if (std::isnan(qi) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = qi + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        const double lv = simplex_fast::simplex_logtail_one(qi, mui, phii, lower_tail);
        outp[i] = log_p ? lv : std::min(1.0, std::max(0.0, std::exp(lv)));
      }
    }
  } else {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double qi = qp[i % nq];
        const double mui = mp[i % nm];
        const double phii = pp[i % np];
        if (std::isnan(qi) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = qi + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        const double lv = simplex_fast::simplex_logtail_one(qi, mui, phii, lower_tail);
        outp[i] = log_p ? lv : std::min(1.0, std::max(0.0, std::exp(lv)));
      }
    }
  }

  out.attr("n_invalid_par") = any_bad;
  return out;
}


// Simplex quantile function in C++.
// [[Rcpp::export]]
Rcpp::NumericVector qsimplex_cpp(
    const Rcpp::NumericVector& p,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi,
    const bool lower_tail = true,
    const bool log_p = false,
    const int n_threads = 1) {

  const R_xlen_t npr = p.size(), nm = mu.size(), np = phi.size();
  if (npr == 0 || nm == 0 || np == 0) return Rcpp::NumericVector(0);
  const R_xlen_t n = std::max(npr, std::max(nm, np));

  Rcpp::NumericVector out(n);
  const double* prp = p.begin();
  const double* mp = mu.begin();
  const double* pp = phi.begin();
  double* outp = out.begin();

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 256);
  constexpr double QNAN = std::numeric_limits<double>::quiet_NaN();
  int any_bad = 0;
  constexpr R_xlen_t CHUNK = 1 << 16;

  if (nm == 1 && np == 1) {
    const double m0 = mp[0];
    const double p0 = pp[0];
    const bool mp_nan = std::isnan(m0) || std::isnan(p0);
    const bool mp_bad = !mp_nan && (!(m0 > 0.0 && m0 < 1.0) || !(p0 > 0.0) ||
                                    !std::isfinite(m0) || !std::isfinite(p0));
    if (mp_nan) {
      for (R_xlen_t i = 0; i < n; ++i) outp[i] = prp[i] + m0 + p0;
    } else if (mp_bad) {
      for (R_xlen_t i = 0; i < n; ++i) {
        const double pi_ = prp[i];
        if (std::isnan(pi_)) {
          outp[i] = pi_ + m0 + p0;
        } else {
          outp[i] = QNAN;
          any_bad = 1;
        }
      }
    } else {
      for (R_xlen_t base = 0; base < n; base += CHUNK) {
        Rcpp::checkUserInterrupt();
        const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
        #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
        for (R_xlen_t i = base; i < hi; ++i) {
          const double pi_ = prp[i];
          if (std::isnan(pi_)) {
            outp[i] = pi_ + m0 + p0;
            continue;
          }
          if (log_p ? (pi_ > 0.0) : (pi_ < 0.0 || pi_ > 1.0)) {
            outp[i] = QNAN;
            any_bad = 1;
            continue;
          }
          const double lp = log_p ? pi_ : std::log(pi_);
          outp[i] = simplex_fast::simplex_quantile_one(lp, m0, p0, lower_tail);
        }
      }
    }
  } else if (npr == n && nm == n && np == n) {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double pi_ = prp[i];
        const double mui = mp[i];
        const double phii = pp[i];
        if (std::isnan(pi_) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = pi_ + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        if (log_p ? (pi_ > 0.0) : (pi_ < 0.0 || pi_ > 1.0)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        const double lp = log_p ? pi_ : std::log(pi_);
        outp[i] = simplex_fast::simplex_quantile_one(lp, mui, phii, lower_tail);
      }
    }
  } else {
    for (R_xlen_t base = 0; base < n; base += CHUNK) {
      Rcpp::checkUserInterrupt();
      const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:any_bad) if(threads > 1)
#endif
      for (R_xlen_t i = base; i < hi; ++i) {
        const double pi_ = prp[i % npr];
        const double mui = mp[i % nm];
        const double phii = pp[i % np];
        if (std::isnan(pi_) || std::isnan(mui) || std::isnan(phii)) {
          outp[i] = pi_ + mui + phii;
          continue;
        }
        if (!(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
            !std::isfinite(mui) || !std::isfinite(phii)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        if (log_p ? (pi_ > 0.0) : (pi_ < 0.0 || pi_ > 1.0)) {
          outp[i] = QNAN;
          any_bad = 1;
          continue;
        }
        const double lp = log_p ? pi_ : std::log(pi_);
        outp[i] = simplex_fast::simplex_quantile_one(lp, mui, phii, lower_tail);
      }
    }
  }

  out.attr("n_invalid_par") = any_bad;
  return out;
}


// Fast random generation from the simplex distribution in C++.
// Serial only (uses R's RNG).
// [[Rcpp::export]]
Rcpp::NumericVector rsimplex_cpp(
    const R_xlen_t n,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi) {

  if (n < 0) Rcpp::stop("'n' must be non-negative.");
  const R_xlen_t nm = mu.size(), np = phi.size();
  if (n > 0 && (nm == 0 || np == 0)) {
    Rcpp::stop("'mu' and 'phi' must have positive length.");
  }

  Rcpp::RNGScope scope;
  Rcpp::NumericVector out(n);
  const double* mp = mu.begin();
  const double* pp = phi.begin();
  double* outp = out.begin();
  constexpr double QNAN = std::numeric_limits<double>::quiet_NaN();
  int any_bad = 0;

  for (R_xlen_t i = 0; i < n; ++i) {
    if ((i & 0xFFFF) == 0) Rcpp::checkUserInterrupt();
    const double mui = (nm == 1) ? mp[0] : mp[i % nm];
    const double phii = (np == 1) ? pp[0] : pp[i % np];
    if (std::isnan(mui) || std::isnan(phii) ||
        !(mui > 0.0 && mui < 1.0) || !(phii > 0.0) ||
        !std::isfinite(mui) || !std::isfinite(phii)) {
      outp[i] = QNAN;
      any_bad = 1;
      continue;
    }

    const double one_m = 1.0 - mui;
    const double epsilon = mui / one_m;
    const double tau = phii * one_m * one_m;

    double x = simplex_fast::inv_gaussian_one(epsilon, tau);
    if (R::unif_rand() < mui) {
      const double zn = R::norm_rand();
      x += (zn * zn) * tau * epsilon * epsilon;
    }
    outp[i] = std::isinf(x)
        ? simplex_fast::MU_UPPER
        : std::min(simplex_fast::MU_UPPER,
                   std::max(simplex_fast::MU_LOWER, x / (1.0 + x)));
  }

  out.attr("n_invalid_par") = any_bad;
  return out;
}


// Evaluate the negative log-likelihood and its analytic gradient at theta.
// [[Rcpp::export]]
Rcpp::List simplex_eval_cpp(
    const arma::vec& theta,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull()
    ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull()
    ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull()
    ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  vec log_yv, inv_yv;
  simplex_fast::make_yv_cache(y, log_yv, inv_yv, n_threads);
  const auto res = simplex_fast::eval_fast(theta, y, X, Z, false, off_mu, off_phi,
                                           log_yv, inv_yv, mean_link, n_threads,
                                           true, false, false, disp_link, weights);
  return List::create(
    Named("value") = res.nll,
    Named("gradient") = res.grad,
    Named("valid") = res.valid,
    Named("n_saturated") = res.n_saturated
  );
}


// Exact 1-pass analytic observed Hessian of the negative log-likelihood.
// [[Rcpp::export]]
arma::mat simplex_hessian_cpp(
    const arma::vec& theta,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull()
    ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull()
    ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull()
    ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  vec log_yv, inv_yv;
  simplex_fast::make_yv_cache(y, log_yv, inv_yv, n_threads);
  const auto res = simplex_fast::eval_fast(theta, y, X, Z, false, off_mu, off_phi,
                                           log_yv, inv_yv, mean_link, n_threads,
                                           false, true, false, disp_link, weights);
  if (!res.valid || !res.hess.is_finite()) {
    Rcpp::stop("Non-finite evaluation while computing the analytic Hessian.");
  }
  return res.hess;
}


// Exact 1-pass expected (Fisher) information matrix for c(beta, gamma).
// [[Rcpp::export]]
arma::mat simplex_expected_info_cpp(
    const arma::vec& eta_mu,
    const arma::vec& eta_phi,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int n_threads = 1,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword n = eta_mu.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword d = p + q;

  if (eta_phi.n_elem != n || X.n_rows != n || Z.n_rows != n) {
    Rcpp::stop("Non-conformable linear predictors and design matrices.");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, n);

  const double* em = eta_mu.memptr();
  const double* ep = eta_phi.memptr();
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const bool use_weights = (weights.n_elem == n);
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 1024);

  std::vector<std::vector<double>> ibb_local(static_cast<std::size_t>(threads));
  std::vector<std::vector<double>> igg_local(static_cast<std::size_t>(threads));
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) reduction(|:invalid) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double> ibb(p * p, 0.0);
    std::vector<double> igg(q * q, 0.0);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword i = 0; i < n; ++i) {
      // Same clamp as the likelihood: a saturated mean carries no information.
      double mu = 0.0, dmu = 0.0, u = 0.0;
      double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
      double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
      if (!simplex_fast::mean_info_from_eta(em[i], mean_link, mu, dmu, u) ||
          !simplex_fast::disp_from_eta(ep[i], disp_link, phi, log_phi, inv_phi,
                                       dphi_over_phi, dphi, d2phi)) {
        invalid = 1;
        continue;
      }
      const double wi = use_weights ? wp[i] : 1.0;
      const double inv_u = 1.0 / u;
      const double w_mu = wi * simplex_fast::simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi);
      const double w_phi = wi * 0.5 * dphi_over_phi * dphi_over_phi;
      if (!std::isfinite(w_mu) || !std::isfinite(w_phi)) {
        invalid = 1;
        continue;
      }

      for (uword j = 0; j < p; ++j) {
        const double w_xj = w_mu * Xp[j * n + i];
        double* row_j = ibb.data() + j * p;
        for (uword k = j; k < p; ++k) row_j[k] += w_xj * Xp[k * n + i];
      }
      for (uword j = 0; j < q; ++j) {
        const double w_zj = w_phi * Zp[j * n + i];
        double* row_j = igg.data() + j * q;
        for (uword k = j; k < q; ++k) row_j[k] += w_zj * Zp[k * n + i];
      }
    }

    const std::size_t utid = static_cast<std::size_t>(tid);
    ibb_local[utid] = std::move(ibb);
    igg_local[utid] = std::move(igg);
  }

  if (invalid != 0) {
    Rcpp::stop("Non-finite evaluation while computing the expected information matrix.");
  }

  mat info(d, d, arma::fill::zeros);
  for (std::size_t t = 0; t < ibb_local.size(); ++t) {
    if (!ibb_local[t].empty()) {
      for (uword j = 0; j < p; ++j) {
        for (uword k = j; k < p; ++k) info(j, k) += ibb_local[t][j * p + k];
      }
    }
    if (!igg_local[t].empty()) {
      for (uword j = 0; j < q; ++j) {
        for (uword k = j; k < q; ++k) info(p + j, p + k) += igg_local[t][j * q + k];
      }
    }
  }
  for (uword j = 0; j < d; ++j) {
    for (uword k = j + 1; k < d; ++k) info(k, j) = info(j, k);
  }
  return info;
}


// Fit simplex regression with Hybrid Fisher-Scoring -> Damped Newton-Raphson
// (for d <= 32, with seamless BFGS fallback) or scaled-H0 O(d^2) BFGS (d > 32).
// The iterations use columns of X and Z divided by their root mean squares;
// estimates, derivatives and messages are returned in the original units.
// [[Rcpp::export]]
Rcpp::List simplex_bfgs_cpp(
    const arma::vec& start,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int maxit = 300,
    const double rel_tol = 1e-9,
    const double grad_tol = 1e-6,
    const int n_threads = 1,
    const bool trace = false,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull()
    ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull()
    ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull()
    ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  const uword d = start.n_elem;
  if (d != X.n_cols + Z.n_cols) {
    Rcpp::stop("Length of 'start' does not match the design matrices.");
  }
  const vec sc = arma::join_cols(simplex_fast::column_rms(X, weights),
                                 simplex_fast::column_rms(Z, weights));
  const mat Xs = simplex_fast::scale_columns(X, sc.head(X.n_cols));
  const mat Zs = simplex_fast::scale_columns(Z, sc.tail(Z.n_cols));
  vec log_yv, inv_yv;
  simplex_fast::make_yv_cache(y, log_yv, inv_yv, n_threads);

  const bool use_row_major = (d >= 8);
  mat Xt, Zt;
  if (use_row_major) {
    Xt = Xs.t();
    Zt = Zs.t();
  }
  const mat& X_ref = use_row_major ? Xt : Xs;
  const mat& Z_ref = use_row_major ? Zt : Zs;

  auto eval_fg = [&](const vec& th) -> simplex_fast::EvalResult {
    auto r = simplex_fast::eval_fast(th, y, X_ref, Z_ref, use_row_major,
                                     off_mu, off_phi, log_yv, inv_yv,
                                     mean_link, n_threads, true, false, false,
                                     disp_link, weights);
    return simplex_fast::EvalResult{r.nll, std::move(r.grad), r.valid, r.n_saturated};
  };

  auto eval_fgh = [&](const vec& th, const bool use_fisher) -> simplex_fast::EvalHessResult {
    return simplex_fast::eval_fast(th, y, X_ref, Z_ref, use_row_major,
                                   off_mu, off_phi, log_yv, inv_yv,
                                   mean_link, n_threads, true, true, use_fisher,
                                   disp_link, weights);
  };
  // Exact observed Hessian of -l, used by the convergence rule.
  auto obs_hess = [&](const vec& th, mat& H) -> bool {
    auto r = eval_fgh(th, /*use_fisher=*/false);
    if (!r.valid || !r.hess.is_finite()) return false;
    H = std::move(r.hess);
    return true;
  };

  // Undo the column scaling of a bfgs_minimize_hess() result.
  auto unscale_bfgs = [&](Rcpp::List& out) {
    out["par"] = vec(Rcpp::as<vec>(out["par"]) / sc);
    out["gradient"] = vec(Rcpp::as<vec>(out["gradient"]) % sc);
    out["inverse_hessian_bfgs"] =
        mat(Rcpp::as<mat>(out["inverse_hessian_bfgs"]) / (sc * sc.t()));
    out["hessian_obs"] = R_NilValue;
  };

  if (d > 32) {
    Rcpp::List out = simplex_fast::bfgs_minimize_hess(
        vec(start % sc), eval_fg, obs_hess, true, maxit, rel_tol, grad_tol, trace, &sc);
    unscale_bfgs(out);
    return out;
  }

  vec theta = start % sc;
  auto cur = eval_fgh(theta, /*use_fisher=*/true);
  if (!cur.valid || !std::isfinite(cur.nll)) {
    Rcpp::stop("Initial parameter vector produces a non-finite objective or gradient.");
  }

  bool have_H = true;
  bool H_is_obs = false;
  mat H_cur = std::move(cur.hess);
  int iter_done = 0;
  int fn_evals = 1;
  int grad_evals = 1;
  // TRUE when the last accepted step changed the objective by at most rel_tol.
  bool stalled = false;
  bool stopped = false;

  // BFGS from the current iterate, for points without a usable Newton step.
  auto continue_bfgs = [&](const int iter) -> Rcpp::List {
    const int rem_maxit = std::max(1, maxit - iter);
    Rcpp::List bfgs_out = simplex_fast::bfgs_minimize_hess(
        theta, eval_fg, obs_hess, true, rem_maxit, rel_tol, grad_tol, trace, &sc);
    bfgs_out["iterations"] = iter + Rcpp::as<int>(bfgs_out["iterations"]);
    bfgs_out["function_evaluations"] =
        (fn_evals - 1) + Rcpp::as<int>(bfgs_out["function_evaluations"]);
    bfgs_out["gradient_evaluations"] =
        (grad_evals - 1) + Rcpp::as<int>(bfgs_out["gradient_evaluations"]);
    unscale_bfgs(bfgs_out);
    return bfgs_out;
  };

  for (int iter = 0; iter < maxit; ++iter) {
    Rcpp::checkUserInterrupt();
    iter_done = iter + 1;
    const double ginf = arma::abs(cur.grad).max();

    const bool want_fisher = (iter < 2);
    if (!have_H || (want_fisher && H_is_obs) || (!want_fisher && !H_is_obs)) {
      auto hres = eval_fgh(theta, want_fisher);
      ++fn_evals;
      ++grad_evals;
      if (hres.valid && hres.hess.is_finite()) {
        H_cur = std::move(hres.hess);
        have_H = true;
        H_is_obs = !want_fisher;
      } else {
        have_H = false;
      }
    }

    vec direction;
    double slope = 0.0;
    bool have_dir = false;
    bool is_steepest = false;
    const double gnorm = arma::norm(cur.grad, 2);

    auto try_spd_dir = [&](const mat& M) -> bool {
      mat R;
      if (!arma::chol(R, M)) return false;
      vec tmp;
      if (!arma::solve(tmp, arma::trimatl(R.t()), -cur.grad, arma::solve_opts::no_approx)) return false;
      if (!arma::solve(direction, arma::trimatu(R), tmp, arma::solve_opts::no_approx)) return false;
      if (!direction.is_finite()) return false;
      slope = arma::dot(cur.grad, direction);
      const double dnorm = arma::norm(direction, 2);
      return std::isfinite(slope) && (slope < -1e-14 * gnorm * dnorm);
    };

    if (have_H) {
      have_dir = try_spd_dir(H_cur);
    }
    if (!have_dir && !want_fisher) {
      // Observed Hessian was not SPD; fall back to exact Fisher information.
      auto fres = eval_fgh(theta, /*use_fisher=*/true);
      ++fn_evals;
      ++grad_evals;
      if (fres.valid && fres.hess.is_finite()) {
        have_dir = try_spd_dir(fres.hess);
      }
    }

    // Test converged_at() once the gradient is small or the objective has
    // stopped changing; the decrement is minus the slope of the Newton direction.
    const double dec = have_dir ? -slope : std::numeric_limits<double>::quiet_NaN();
    if ((ginf <= grad_tol || stalled) &&
        simplex_fast::converged_at(ginf, dec, grad_tol)) {
      double dec_obs = dec;
      if (!H_is_obs) {
        // The Fisher information was used: confirm with the observed Hessian.
        mat Hobs;
        ++fn_evals;
        ++grad_evals;
        if (obs_hess(theta, Hobs)) {
          H_cur = std::move(Hobs);
          have_H = true;
          H_is_obs = true;
          dec_obs = simplex_fast::spd_newton_decrement(cur.grad, H_cur);
        }
      }
      if (!(dec_obs > grad_tol)) {
        stopped = true;
        break;
      }
    }

    if (!have_dir) {
      // Steepest descent is slow near the end: BFGS finishes the run.
      if (stalled) return continue_bfgs(iter);
      direction = -cur.grad;
      slope = -(gnorm * gnorm);
      is_steepest = true;
    }

    constexpr double c1 = 1e-4;
    constexpr double shrink = 0.5;
    constexpr int max_ls = 40;
    double step = 1.0;
    if (is_steepest) {
      const double dmax = arma::abs(direction).max();
      if (std::isfinite(dmax) && dmax > 1.0) step = 1.0 / dmax;
    }

    const bool next_use_fisher = (iter + 1 < 2);
    bool accepted = false;
    bool next_have_H = false;
    bool next_H_obs = false;
    simplex_fast::EvalHessResult cand;

    for (int ls = 0; ls < max_ls; ++ls) {
      const vec th_try = theta + step * direction;
      if (ls == 0 && !is_steepest) {
        cand = eval_fgh(th_try, next_use_fisher);
        ++fn_evals;
        ++grad_evals;
        if (cand.valid && std::isfinite(cand.nll) &&
            cand.nll <= cur.nll + c1 * step * slope) {
          accepted = true;
          next_have_H = cand.hess.is_finite();
          next_H_obs = !next_use_fisher;
          break;
        }
      } else {
        auto fg = eval_fg(th_try);
        ++fn_evals;
        ++grad_evals;
        if (fg.valid && std::isfinite(fg.nll) &&
            fg.nll <= cur.nll + c1 * step * slope) {
          cand.nll = fg.nll;
          cand.grad = std::move(fg.grad);
          cand.valid = true;
          cand.n_saturated = fg.n_saturated;
          accepted = true;
          next_have_H = false;
          next_H_obs = false;
          break;
        }
      }
      step *= shrink;
    }

    if (!accepted) {
      // No decrease is attainable: stationary when the Newton decrement is
      // small, otherwise continue with BFGS from the best iterate.
      if (std::isfinite(dec) && dec <= grad_tol) {
        stopped = true;
        break;
      }
      return continue_bfgs(iter);
    }

    const double rel_change = std::abs(cur.nll - cand.nll) /
                              (1.0 + std::abs(cur.nll));
    stalled = rel_change <= rel_tol;

    theta += step * direction;
    cur.nll = cand.nll;
    cur.grad = std::move(cand.grad);
    cur.valid = cand.valid;
    cur.n_saturated = cand.n_saturated;
    have_H = next_have_H;
    H_is_obs = next_H_obs;
    if (have_H) H_cur = std::move(cand.hess);

    if (trace) {
      Rcpp::Rcout << "iter=" << iter_done
                  << std::setprecision(15)
                  << " nll=" << cur.nll
                  << std::setprecision(6)
                  << " grad_inf=" << arma::abs(cur.grad).max()
                  << " rel_change=" << rel_change
                  << " step=" << step << '\n';
    }
  }

  // Final status from the returned point: observed Hessian, Newton decrement
  // and max|g| there.
  if (!(have_H && H_is_obs)) {
    mat Hobs;
    if (obs_hess(theta, Hobs)) {
      H_cur = std::move(Hobs);
      have_H = true;
      H_is_obs = true;
    } else {
      have_H = false;
    }
    ++fn_evals;
    ++grad_evals;
  }
  const double ginf = arma::abs(cur.grad).max();
  const double dec = have_H ? simplex_fast::spd_newton_decrement(cur.grad, H_cur)
                            : std::numeric_limits<double>::quiet_NaN();
  int convergence = 0;
  std::string reason;
  if (simplex_fast::converged_at(ginf, dec, grad_tol)) {
    reason = simplex_fast::converged_reason(dec, true);
  } else if (stopped) {
    convergence = 2;
    reason = "The optimizer stopped at a point that is not stationary";
  } else {
    convergence = 1;
    reason = "Maximum number of iterations reached";
  }
  const vec grad_out = cur.grad % sc;
  const std::string message = simplex_fast::status_message(
      convergence, reason, arma::abs(grad_out).max(), dec, true);

  mat inv_H;
  if (!have_H || !arma::inv_sympd(inv_H, H_cur)) {
    inv_H = arma::eye<mat>(d, d);
  }
  const mat sc2 = sc * sc.t();
  const vec par_out = theta / sc;

  return List::create(
    Named("par") = par_out,
    Named("value") = cur.nll,
    Named("gradient") = grad_out,
    Named("inverse_hessian_bfgs") = mat(inv_H / sc2),
    Named("convergence") = convergence,
    Named("message") = message,
    Named("iterations") = iter_done,
    Named("function_evaluations") = fn_evals,
    Named("gradient_evaluations") = grad_evals,
    Named("n_saturated") = cur.n_saturated,
    Named("newton_decrement") = dec,
    Named("hessian_obs") = have_H ? Rcpp::wrap(mat(H_cur % sc2)) : R_NilValue
  );
}


// Finite-difference Hessian of the negative log-likelihood via central
// differences of the analytic gradient.
// [[Rcpp::export]]
arma::mat simplex_hessian_fd_cpp(
    const arma::vec& theta,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const double rel_step = 1e-5,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const vec off_mu = off_mu_.isNotNull()
    ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull()
    ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull()
    ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, y.n_elem);

  const uword d = theta.n_elem;
  mat H(d, d, arma::fill::zeros);
  vec log_yv, inv_yv;
  simplex_fast::make_yv_cache(y, log_yv, inv_yv, n_threads);

  const bool use_row_major = (d >= 8);
  mat Xt, Zt;
  if (use_row_major) {
    Xt = X.t();
    Zt = Z.t();
  }
  const mat& X_ref = use_row_major ? Xt : X;
  const mat& Z_ref = use_row_major ? Zt : Z;

  for (uword j = 0; j < d; ++j) {
    Rcpp::checkUserInterrupt();
    double h = rel_step * std::max(1.0, std::abs(theta[j]));
    bool success = false;

    for (int attempt = 0; attempt < 12; ++attempt) {
      vec plus = theta;
      vec minus = theta;
      plus[j] += h;
      minus[j] -= h;

      const auto gp = simplex_fast::eval_fast(plus, y, X_ref, Z_ref, use_row_major,
                                              off_mu, off_phi, log_yv, inv_yv,
                                              mean_link, n_threads, true, false, false,
                                              disp_link, weights);
      const auto gm = simplex_fast::eval_fast(minus, y, X_ref, Z_ref, use_row_major,
                                              off_mu, off_phi, log_yv, inv_yv,
                                              mean_link, n_threads, true, false, false,
                                              disp_link, weights);

      if (gp.valid && gm.valid && std::isfinite(gp.nll) && std::isfinite(gm.nll)) {
        H.col(j) = (gp.grad - gm.grad) / (2.0 * h);
        success = true;
        break;
      }
      h *= 0.25;
    }

    if (!success) {
      Rcpp::stop("Non-finite evaluation while computing the Hessian after adaptive step reduction.");
    }
  }

  return 0.5 * (H + H.t());
}


// Fast OpenMP residual computation for simplex models.
// type_id: 1 = quantile (exact in both tails), 2 = response, 3 = pearson,
//          4 = deviance, 5 = stdPerr (exact variance), 6 = stdscor, 7 = adjvar.
// [[Rcpp::export]]
Rcpp::NumericVector simplex_residuals_cpp(
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi,
    const int type_id,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> eta_mu_ = R_NilValue,
    const int mean_link = 1) {

  const R_xlen_t n = y.size();
  if (mu.size() != n || phi.size() != n) {
    Rcpp::stop("'y', 'mu', and 'phi' must have the same length.");
  }
  if (type_id < 1 || type_id > 7) {
    Rcpp::stop("Unsupported residual 'type_id': must be an integer in 1..7.");
  }
  if (type_id == 7 && (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT)) {
    Rcpp::stop("Unsupported mean_link code.");
  }

  Rcpp::NumericVector eta_mu_vec;
  const double* em_p = nullptr;
  if (eta_mu_.isNotNull()) {
    eta_mu_vec = eta_mu_.get();
    if (eta_mu_vec.size() != n) {
      Rcpp::stop("'eta_mu_' must have the same length as 'y'.");
    }
    em_p = eta_mu_vec.begin();
  }

  Rcpp::NumericVector out(n);
  const double* yp = y.begin();
  const double* mp = mu.begin();
  const double* pp = phi.begin();
  double* outp = out.begin();

  const std::size_t min_work = (type_id == 1) ? 512 : 4096;
  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), min_work);
  constexpr R_xlen_t CHUNK = 1 << 16;

  for (R_xlen_t base = 0; base < n; base += CHUNK) {
    Rcpp::checkUserInterrupt();
    const R_xlen_t hi = std::min(n, base + CHUNK);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
    for (R_xlen_t i = base; i < hi; ++i) {
      const double yi = yp[i];
      const double mui = mp[i];
      const double phii = pp[i];
      if (std::isnan(yi) || std::isnan(mui) || std::isnan(phii)) {
        outp[i] = yi + mui + phii;
        continue;
      }
      switch (type_id) {
        case 1: {
          // Symmetric quantile residual: invert whichever tail is <= 1/2.
          const double lp = simplex_fast::simplex_logtail_one(yi, mui, phii, true);
          if (lp <= -simplex_fast::LOG_2) {
            outp[i] = simplex_fast::qnorm_logp_cpp(lp, true);
          } else {
            const double lp_u = simplex_fast::simplex_logtail_one(yi, mui, phii, false);
            outp[i] = simplex_fast::qnorm_logp_cpp(lp_u, false);
          }
          break;
        }
        case 2:
          outp[i] = yi - mui;
          break;
        case 3: {
          const double u = mui * (1.0 - mui);
          outp[i] = (yi - mui) / std::sqrt(phii * u * u * u);
          break;
        }
        case 4: {
          const double diff = yi - mui;
          const double u = mui * (1.0 - mui);
          const double dev = (diff * diff) / (yi * (1.0 - yi) * u * u);
          const double sgn = (diff > 0.0) ? 1.0 : ((diff < 0.0) ? -1.0 : 0.0);
          outp[i] = sgn * std::sqrt(dev / phii);
          break;
        }
        case 5: {
          const double var_exact = simplex_fast::simplex_exact_var_cpp(mui, phii);
          outp[i] = (yi - mui) / std::sqrt(var_exact);
          break;
        }
        case 6: {
          const double u = mui * (1.0 - mui);
          const double inv_u = 1.0 / u;
          const double diff = yi - mui;
          const double P = diff * (mui * mui - 2.0 * mui * yi + yi);
          const double num = (P / (phii * yi * (1.0 - yi))) * (inv_u * std::sqrt(inv_u));
          const double den = std::sqrt(1.0 / phii + 3.0 * u * u);
          outp[i] = num / den;
          break;
        }
        case 7: {
          double eta_i = 0.0;
          if (em_p != nullptr) {
            eta_i = em_p[i];
          } else if (!simplex_fast::eta_from_mu_exact(mui, mean_link, eta_i)) {
            outp[i] = std::numeric_limits<double>::quiet_NaN();
            break;
          }
          double mu_tmp = 0.0, dmu = 0.0;
          if (!simplex_fast::mean_dmu_from_eta_exact(eta_i, mean_link, mu_tmp, dmu) ||
              !(dmu > 0.0)) {
            outp[i] = std::numeric_limits<double>::quiet_NaN();
            break;
          }
          const double u = mui * (1.0 - mui);
          const double diff = yi - mui;
          const double P = diff * (mui * mui - 2.0 * mui * yi + yi);
          const double step_mu = (P / (yi * (1.0 - yi))) / (1.0 + 3.0 * phii * u * u);
          outp[i] = eta_i + step_mu / dmu;
          break;
        }
      }
    }
  }

  return out;
}


// Fast compensated-sum simplex deviance (unscaled or scaled by phi).
// [[Rcpp::export]]
double simplex_deviance_cpp(
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& phi,
    const bool scaled = false,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const R_xlen_t n = y.size();
  if (mu.size() != n || (scaled && phi.size() != n)) {
    Rcpp::stop("Non-conformable lengths for 'y', 'mu', and 'phi'.");
  }
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, static_cast<uword>(n));
  if (n == 0) return 0.0;

  const double* yp = y.begin();
  const double* mp = mu.begin();
  const double* pp = scaled ? phi.begin() : nullptr;
  const bool use_weights = (weights.n_elem == static_cast<uword>(n));
  const double* wp = use_weights ? weights.memptr() : nullptr;
  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);

  std::vector<double> sum_local(static_cast<std::size_t>(threads), 0.0);
  std::vector<double> comp_local(static_cast<std::size_t>(threads), 0.0);

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    double ls = 0.0, lc = 0.0, blk = 0.0;
    constexpr R_xlen_t BLOCK = 256;
    R_xlen_t in_blk = 0;

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (R_xlen_t i = 0; i < n; ++i) {
      const double yi = yp[i];
      const double mui = mp[i];
      const double diff = yi - mui;
      const double u = mui * (1.0 - mui);
      double term = (diff * diff) / (yi * (1.0 - yi) * u * u);
      if (scaled) term /= pp[i];
      if (use_weights) term *= wp[i];
      blk += term;
      if (++in_blk == BLOCK) {
        simplex_fast::two_sum_acc(ls, lc, blk);
        blk = 0.0;
        in_blk = 0;
      }
    }
    if (in_blk > 0) simplex_fast::two_sum_acc(ls, lc, blk);
    sum_local[static_cast<std::size_t>(tid)] = ls;
    comp_local[static_cast<std::size_t>(tid)] = lc;
  }

  double total = 0.0, comp = 0.0;
  for (std::size_t t = 0; t < sum_local.size(); ++t) {
    simplex_fast::two_sum_acc(total, comp, sum_local[t]);
    comp += comp_local[t];
  }
  return total + comp;
}


// Fast offset-aware starting values c(beta, gamma) for simplex regression.
// [[Rcpp::export]]
arma::vec simplex_start_cpp(
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int n_threads = 1,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword n = y.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  if (X.n_rows != n || Z.n_rows != n) {
    Rcpp::stop("Non-conformable response and design matrices.");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  if ((off_mu.n_elem != 0 && off_mu.n_elem != n) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != n)) {
    Rcpp::stop("Offset length does not match the number of observations.");
  }
  simplex_fast::validate_weights(weights, n);

  vec start(p + q, arma::fill::zeros);
  if (n == 0) return start;

  // First column that is a nonzero constant over the rows with positive weight.
  auto find_intercept_col = [&](const mat& M, double& value) -> int {
    const double* Mp = M.memptr();
    const uword ncols = M.n_cols;
    for (uword j = 0; j < ncols; ++j) {
      const double* col = Mp + j * n;
      bool constant = true;
      bool seen = false;
      for (uword i = 0; i < n; ++i) {
        if (weights.n_elem == n && !(weights[i] > 0.0)) continue;
        if (!seen) {
          value = col[i];
          seen = true;
        }
        if (col[i] != value || value == 0.0) { constant = false; break; }
      }
      if (seen && constant) return static_cast<int>(j);
    }
    return -1;
  };

  double x_const = 1.0;
  double z_const = 1.0;
  const int ix_int = find_intercept_col(X, x_const);
  const int iz_int = find_intercept_col(Z, z_const);
  const bool use_off_mu = (off_mu.n_elem == n);
  const bool use_off_phi = (off_phi.n_elem == n);
  const bool use_weights = (weights.n_elem == n);
  const double* yp = y.memptr();
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);

  double sum_w = 0.0;
  double sum_y = 0.0;
  double sum_omu = 0.0;
  double sum_ophi = 0.0;
#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:sum_w,sum_y,sum_omu,sum_ophi) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    const double wi = use_weights ? wp[i] : 1.0;
    sum_w += wi;
    sum_y += wi * yp[i];
    if (use_off_mu) sum_omu += wi * omu[i];
    if (use_off_phi) sum_ophi += wi * ophi[i];
  }

  const double mu0 = std::min(1.0 - 1e-6, std::max(1e-6, sum_y / sum_w));
  double eta0 = 0.0;
  if (!simplex_fast::eta_from_mu_exact(mu0, mean_link, eta0)) {
    Rcpp::stop("Failed to compute starting linear predictor.");
  }
  const double beta0 = eta0 - (use_off_mu ? (sum_omu / sum_w) : 0.0);
  if (ix_int >= 0) {
    start[static_cast<uword>(ix_int)] = beta0 / x_const;
  }

  const double qmu0 = mu0 * (1.0 - mu0);
  const double inv_qmu0_2 = 1.0 / (qmu0 * qmu0);
  const double eta_base = (ix_int >= 0) ? beta0 : 0.0;
  double sum_dev = 0.0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:sum_dev) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    const double wi = use_weights ? wp[i] : 1.0;
    const double yi = yp[i];
    double dev_i = 0.0;
    if (!use_off_mu) {
      const double diff = yi - mu0;
      dev_i = (diff * diff) / (yi * (1.0 - yi)) * inv_qmu0_2;
    } else {
      double mui = mu0;
      simplex_fast::mean_from_eta_exact(eta_base + omu[i], mean_link, mui);
      mui = std::min(1.0 - 1e-6, std::max(1e-6, mui));
      const double diff = yi - mui;
      const double u = mui * (1.0 - mui);
      dev_i = (diff * diff) / (yi * (1.0 - yi) * u * u);
    }
    if (use_off_phi && disp_link == simplex_fast::DISP_LOG) {
      dev_i *= simplex_fast::safe_exp(-ophi[i]);
    }
    sum_dev += wi * dev_i;
  }

  const double phi0 = std::max(sum_dev / sum_w, 1e-6);
  const double mean_ophi = use_off_phi ? (sum_ophi / sum_w) : 0.0;
  double min_ophi = 0.0;
  if (use_off_phi && disp_link != simplex_fast::DISP_LOG) {
    min_ophi = off_phi.min();
  }
  if (iz_int >= 0) {
    double g0 = 0.0;
    if (disp_link == simplex_fast::DISP_LOG) {
      g0 = std::log(phi0);
    } else if (disp_link == simplex_fast::DISP_SQRT) {
      g0 = std::max(std::sqrt(phi0) - mean_ophi, 1e-3);
      if (use_off_phi && g0 + min_ophi <= 0.0) g0 = -min_ophi + 1e-3;
    } else {
      g0 = std::max(phi0 - mean_ophi, 1e-4);
      if (use_off_phi && g0 + min_ophi <= 0.0) g0 = -min_ophi + 1e-4;
    }
    start[p + static_cast<uword>(iz_int)] = g0 / z_const;
  }
  return start;
}


// Compute fitted mean and dispersion vectors from theta via a fused OpenMP loop.
// [[Rcpp::export]]
Rcpp::List simplex_predict_cpp(
    const arma::vec& theta,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int n_threads = 1,
    const int disp_link = 1) {

  const vec off_mu = off_mu_.isNotNull()
    ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull()
    ? Rcpp::as<vec>(off_phi_.get()) : vec();

  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword n = X.n_rows;
  if (theta.n_elem != p + q || X.n_rows != Z.n_rows) {
    Rcpp::stop("Non-conformable parameter vector and design matrices.");
  }
  if ((off_mu.n_elem != 0 && off_mu.n_elem != n) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != n)) {
    Rcpp::stop("Offset length does not match the number of rows.");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("The linear predictor is outside the valid domain of the selected mean link.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }

  Rcpp::NumericVector mu(n), phi(n), eta_mu(n), eta_phi(n);
  double* mup = mu.begin();
  double* phip = phi.begin();
  double* emp = eta_mu.begin();
  double* epp = eta_phi.begin();

  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  const bool use_off_mu = (off_mu.n_elem == n);
  const bool use_off_phi = (off_phi.n_elem == n);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);
  int bad_mean = 0;
  int bad_disp = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad_mean,bad_disp) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    double em = 0.0;
    for (uword j = 0; j < p; ++j) em += Xp[j * n + i] * beta[j];
    if (use_off_mu) em += omu[i];
    double ep = 0.0;
    for (uword j = 0; j < q; ++j) ep += Zp[j * n + i] * gamma[j];
    if (use_off_phi) ep += ophi[i];

    emp[i] = em;
    epp[i] = ep;

    double m_ = 0.0;
    if (!simplex_fast::mean_from_eta_exact(em, mean_link, m_)) {
      bad_mean = 1;
      continue;
    }
    mup[i] = m_;
    if (disp_link == simplex_fast::DISP_LOG) {
      phip[i] = simplex_fast::safe_exp(ep);
    } else if (disp_link == simplex_fast::DISP_SQRT) {
      if (!(ep > 0.0) || !std::isfinite(ep)) {
        bad_disp = 1;
        continue;
      }
      phip[i] = ep * ep;
    } else {
      if (!(ep > 0.0) || !std::isfinite(ep)) {
        bad_disp = 1;
        continue;
      }
      phip[i] = ep;
    }
  }

  if (bad_mean != 0) {
    Rcpp::stop("The linear predictor is outside the valid domain of the selected mean link.");
  }
  if (bad_disp != 0) {
    Rcpp::stop("The dispersion linear predictor is outside the valid domain of the selected dispersion link.");
  }

  return List::create(
    Named("mu") = mu,
    Named("phi") = phi,
    Named("eta_mu") = eta_mu,
    Named("eta_phi") = eta_phi
  );
}


// Inverse mean-link transformation in C++.
// [[Rcpp::export]]
Rcpp::NumericVector simplex_linkinv_cpp(
    const Rcpp::NumericVector& eta,
    const int mean_link = 1,
    const int n_threads = 1) {

  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Linear predictor outside the valid domain of the selected link.");
  }

  const R_xlen_t n = eta.size();
  Rcpp::NumericVector out(n);
  const double* ep = eta.begin();
  double* outp = out.begin();
  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);
  int bad = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad) if(threads > 1)
#endif
  for (R_xlen_t i = 0; i < n; ++i) {
    const double ei = ep[i];
    if (std::isnan(ei)) {
      outp[i] = ei;
      continue;
    }
    double mu = 0.0;
    if (!simplex_fast::mean_from_eta_exact(ei, mean_link, mu)) {
      bad = 1;
      continue;
    }
    outp[i] = mu;
  }

  if (bad != 0) {
    Rcpp::stop("Linear predictor outside the valid domain of the selected link.");
  }
  return out;
}


// Forward mean-link transformation in C++ (inverse of simplex_linkinv_cpp).
// [[Rcpp::export]]
Rcpp::NumericVector simplex_linkfun_cpp(
    const Rcpp::NumericVector& mu,
    const int mean_link = 1,
    const int n_threads = 1) {

  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }

  const R_xlen_t n = mu.size();
  Rcpp::NumericVector out(n);
  const double* mp = mu.begin();
  double* outp = out.begin();
  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 4096);
  int bad = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:bad) if(threads > 1)
#endif
  for (R_xlen_t i = 0; i < n; ++i) {
    const double mui = mp[i];
    if (std::isnan(mui)) {
      outp[i] = mui;
      continue;
    }
    double eta = 0.0;
    if (!simplex_fast::eta_from_mu_exact(mui, mean_link, eta)) {
      bad = 1;
      continue;
    }
    outp[i] = eta;
  }

  if (bad != 0) {
    Rcpp::stop("Mean values must lie strictly inside (0, 1) for the selected link.");
  }
  return out;
}


// Per-observation score matrix d(log L_i) / d(theta) (n x (p + q)) for
// sandwich::estfun().
// [[Rcpp::export]]
arma::mat simplex_score_obs_cpp(
    const arma::vec& theta,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int n_threads = 1,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword n = y.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword d = p + q;

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  if (theta.n_elem != d || X.n_rows != n || Z.n_rows != n ||
      (off_mu.n_elem != 0 && off_mu.n_elem != n) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != n)) {
    Rcpp::stop("Non-conformable inputs to simplex_score_obs_cpp().");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }
  simplex_fast::validate_weights(weights, n);

  mat scores(n, d, arma::fill::zeros);
  const double* beta = theta.memptr();
  const double* gamma = theta.memptr() + p;
  const double* yp = y.memptr();
  const double* Xp = X.memptr();
  const double* Zp = Z.memptr();
  double* Sp = scores.memptr();
  const bool use_off_mu = (off_mu.n_elem == n);
  const bool use_off_phi = (off_phi.n_elem == n);
  const bool use_weights = (weights.n_elem == n);
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 2048);
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:invalid) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    const double yi = yp[i];
    if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
      invalid = 1;
      continue;
    }
    double em = 0.0;
    for (uword j = 0; j < p; ++j) em += Xp[j * n + i] * beta[j];
    if (use_off_mu) em += omu[i];
    double ep = 0.0;
    for (uword j = 0; j < q; ++j) ep += Zp[j * n + i] * gamma[j];
    if (use_off_phi) ep += ophi[i];

    double mu = 0.0, dmu = 0.0;
    double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
    double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
    if (!std::isfinite(em) ||
        !simplex_fast::mean_from_eta(em, mean_link, mu, dmu) ||
        !simplex_fast::disp_from_eta(ep, disp_link, phi, log_phi, inv_phi,
                                     dphi_over_phi, dphi, d2phi)) {
      invalid = 1;
      continue;
    }
    const double wi = use_weights ? wp[i] : 1.0;
    const double inv_v = 1.0 / (yi * (1.0 - yi));
    const double inv_u = 1.0 / (mu * (1.0 - mu));
    const double inv_u2 = inv_u * inv_u;
    const double diff = yi - mu;
    const double dev = diff * diff * inv_v * inv_u2;
    const double P = diff * (mu * mu - 2.0 * mu * yi + yi);
    const double s_mu = wi * P * inv_v * inv_phi * (inv_u2 * inv_u) * dmu;
    double score_phi = 0.0, neg_d2_phi = 0.0, fisher_phi = 0.0;
    simplex_fast::disp_score_hess(dev, inv_phi, dphi_over_phi, dphi, d2phi, disp_link,
                                  score_phi, neg_d2_phi, fisher_phi);
    const double s_phi = wi * score_phi;

    if (!std::isfinite(s_mu) || !std::isfinite(s_phi)) {
      invalid = 1;
      continue;
    }
    for (uword j = 0; j < p; ++j) Sp[j * n + i] = Xp[j * n + i] * s_mu;
    for (uword j = 0; j < q; ++j) Sp[(p + j) * n + i] = Zp[j * n + i] * s_phi;
  }

  if (invalid != 0) {
    Rcpp::stop("Non-finite evaluation while computing observation scores.");
  }
  return scores;
}


// Exact leverage diagonal h_ii = w_i * w_{mu,i} * x_i' (X' W_mu X)^{-1} x_i.
// [[Rcpp::export]]
Rcpp::NumericVector simplex_hatvalues_cpp(
    const arma::vec& eta_mu,
    const arma::vec& eta_phi,
    const arma::mat& X,
    const int mean_link = 1,
    const int n_threads = 1,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword n = eta_mu.n_elem;
  const uword p = X.n_cols;
  if (eta_phi.n_elem != n || X.n_rows != n) {
    Rcpp::stop("Non-conformable linear predictors and mean design matrix.");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  simplex_fast::validate_weights(weights, n);
  if (n == 0) return Rcpp::NumericVector(0);

  const double* em = eta_mu.memptr();
  const double* ep = eta_phi.memptr();
  const double* Xp = X.memptr();
  const bool use_weights = (weights.n_elem == n);
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 1024);

  std::vector<double> w_mu(static_cast<std::size_t>(n), 0.0);
  std::vector<std::vector<double>> ibb_local(static_cast<std::size_t>(threads));
  int invalid = 0;

#ifdef _OPENMP
  #pragma omp parallel num_threads(threads) reduction(|:invalid) if(threads > 1)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    std::vector<double> ibb(p * p, 0.0);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (uword i = 0; i < n; ++i) {
      // Same clamp as the likelihood: a saturated mean carries no information.
      double mu = 0.0, dmu = 0.0, u = 0.0;
      double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
      double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
      if (!simplex_fast::mean_info_from_eta(em[i], mean_link, mu, dmu, u) ||
          !simplex_fast::disp_from_eta(ep[i], disp_link, phi, log_phi, inv_phi,
                                       dphi_over_phi, dphi, d2phi)) {
        invalid = 1;
        continue;
      }
      const double wt = use_weights ? wp[i] : 1.0;
      const double inv_u = 1.0 / u;
      const double wi = wt * simplex_fast::simplex_fisher_eta_mu_fast(dmu, inv_u, inv_phi);
      if (!std::isfinite(wi)) {
        invalid = 1;
        continue;
      }
      w_mu[static_cast<std::size_t>(i)] = wi;
      for (uword j = 0; j < p; ++j) {
        const double w_xj = wi * Xp[j * n + i];
        double* row_j = ibb.data() + j * p;
        for (uword k = j; k < p; ++k) row_j[k] += w_xj * Xp[k * n + i];
      }
    }
    ibb_local[static_cast<std::size_t>(tid)] = std::move(ibb);
  }

  if (invalid != 0) {
    Rcpp::stop("Non-finite evaluation while computing leverage values.");
  }

  mat Ibb(p, p, arma::fill::zeros);
  for (std::size_t t = 0; t < ibb_local.size(); ++t) {
    if (ibb_local[t].empty()) continue;
    for (uword j = 0; j < p; ++j) {
      for (uword k = j; k < p; ++k) Ibb(j, k) += ibb_local[t][j * p + k];
    }
  }
  for (uword j = 0; j < p; ++j) {
    for (uword k = j + 1; k < p; ++k) Ibb(k, j) = Ibb(j, k);
  }

  mat Iinv;
  if (!arma::inv_sympd(Iinv, Ibb)) {
    Iinv = arma::pinv(Ibb);
  }
  const double* Ip = Iinv.memptr();

  Rcpp::NumericVector out(n);
  double* outp = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
  for (uword i = 0; i < n; ++i) {
    double quad = 0.0;
    for (uword j = 0; j < p; ++j) {
      const double xij = Xp[j * n + i];
      double s = Ip[j * p + j] * xij;
      for (uword k = j + 1; k < p; ++k) {
        s += 2.0 * Ip[k * p + j] * Xp[k * n + i];
      }
      quad += xij * s;
    }
    outp[i] = w_mu[static_cast<std::size_t>(i)] * quad;
  }

  return out;
}


namespace {

// Inverse mean link with its first three derivatives in eta. A saturated mean
// (clamped to the open-interval guard) has all derivatives set to zero.
inline bool mean_deriv3_from_eta(const double eta, const int link, double& mu,
                                 double& dmu, double& d2mu, double& d3mu,
                                 bool* sat) noexcept {
  bool hit = false;
  if (!simplex_fast::mean_deriv2_from_eta(eta, link, mu, dmu, d2mu, &hit)) return false;
  if (sat) *sat = hit;
  if (hit) {
    d3mu = 0.0;
    return true;
  }
  switch (link) {
    case simplex_fast::LOGIT:
      // mu''' = mu' (1 - 2 mu)^2 - 2 mu'^2 with mu' = mu (1 - mu).
      d3mu = dmu * (1.0 - 2.0 * mu) * (1.0 - 2.0 * mu) - 2.0 * dmu * dmu;
      break;
    case simplex_fast::PROBIT:
      d3mu = (eta * eta - 1.0) * dmu;
      break;
    case simplex_fast::CLOGLOG: {
      const double e = std::exp(eta);
      d3mu = dmu * ((1.0 - e) * (1.0 - e) - e);
      break;
    }
    case simplex_fast::NEGLOG: {
      const double e = std::exp(-eta);
      d3mu = dmu * ((e - 1.0) * (e - 1.0) - e);
      break;
    }
    case simplex_fast::CAUCHIT: {
      const double inv_den = 1.0 / (1.0 + eta * eta);
      d3mu = dmu * inv_den * (6.0 * eta * eta - 2.0) * inv_den;
      break;
    }
    default:
      return false;
  }
  return std::isfinite(d3mu);
}

// Unit deviance d(y; mu) = (y - mu)^2 / {y (1 - y) mu^2 (1 - mu)^2} and its
// first three derivatives in mu, written as d = f^2 / v with f = (y - mu) / u.
inline void unit_dev_deriv3(const double y, const double inv_v, const double mu,
                            double& d0, double& d1, double& d2, double& d3) noexcept {
  const double u = mu * (1.0 - mu);
  const double up = 1.0 - 2.0 * mu;  // du/dmu; d2u/dmu2 = -2.
  const double r = 1.0 / u;
  const double r2 = r * r;
  const double r3 = r2 * r;
  // Derivatives of r = 1 / u.
  const double r1 = -up * r2;
  const double r2d = 2.0 * r2 + 2.0 * up * up * r3;
  const double r3d = -12.0 * up * r3 - 6.0 * up * up * up * r3 * r;
  const double g = y - mu;
  const double f0 = g * r;
  const double f1 = -r + g * r1;
  const double f2 = -2.0 * r1 + g * r2d;
  const double f3 = -3.0 * r2d + g * r3d;
  d0 = f0 * f0 * inv_v;
  d1 = 2.0 * f0 * f1 * inv_v;
  d2 = 2.0 * (f1 * f1 + f0 * f2) * inv_v;
  d3 = 2.0 * (3.0 * f1 * f2 + f0 * f3) * inv_v;
}

}  // namespace


// Cox-Reid (1987) restricted maximum likelihood (REML) for simplex regression:
// maximizes l_R(gamma) = l(beta_hat(gamma), gamma) - 0.5 log det J_bb over
// gamma by BFGS on the analytic profile gradient, where J_bb is the observed
// information of beta at beta_hat(gamma), the ML solution for fixed gamma.
// [[Rcpp::export]]
Rcpp::List simplex_reml_cpp(
    const arma::vec& start,
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    const int mean_link = 1,
    const int maxit = 300,
    const double rel_tol = 1e-9,
    const double grad_tol = 1e-6,
    const int n_threads = 1,
    const bool trace = false,
    Rcpp::Nullable<Rcpp::NumericVector> off_mu_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off_phi_ = R_NilValue,
    const int disp_link = 1,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  const uword n = y.n_elem;
  const uword p = X.n_cols;
  const uword q = Z.n_cols;
  const uword d = p + q;

  if (start.n_elem != d || X.n_rows != n || Z.n_rows != n) {
    Rcpp::stop("Non-conformable inputs to simplex_reml_cpp().");
  }
  if (mean_link < simplex_fast::LOGIT || mean_link > simplex_fast::CAUCHIT) {
    Rcpp::stop("Unsupported mean_link code.");
  }
  if (disp_link < simplex_fast::DISP_LOG || disp_link > simplex_fast::DISP_IDENTITY) {
    Rcpp::stop("Unsupported disp_link code.");
  }

  const vec off_mu = off_mu_.isNotNull() ? Rcpp::as<vec>(off_mu_.get()) : vec();
  const vec off_phi = off_phi_.isNotNull() ? Rcpp::as<vec>(off_phi_.get()) : vec();
  const vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  if ((off_mu.n_elem != 0 && off_mu.n_elem != n) ||
      (off_phi.n_elem != 0 && off_phi.n_elem != n)) {
    Rcpp::stop("Offset length does not match the number of observations.");
  }
  simplex_fast::validate_weights(weights, n);

  // Work with columns divided by their root mean squares; `sc` undoes it at the
  // end: par / sc, gradient * sc, and log det J_bb in the original units.
  const vec sx = simplex_fast::column_rms(X, weights);
  const vec sz = simplex_fast::column_rms(Z, weights);
  const vec sc = arma::join_cols(sx, sz);
  const mat Xs = simplex_fast::scale_columns(X, sx);
  const mat Zs = simplex_fast::scale_columns(Z, sz);

  vec log_yv, inv_yv;
  simplex_fast::make_yv_cache(y, log_yv, inv_yv, n_threads);

  const bool use_off_mu = (off_mu.n_elem == n);
  const bool use_off_phi = (off_phi.n_elem == n);
  const bool use_weights = (weights.n_elem == n);
  const double* yp = y.memptr();
  const double* Xp = Xs.memptr();
  const double* Zp = Zs.memptr();
  const double* lyp = log_yv.memptr();
  const double* iyp = inv_yv.memptr();
  const double* omu = use_off_mu ? off_mu.memptr() : nullptr;
  const double* ophi = use_off_phi ? off_phi.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  const bool use_row_major = (d >= 8);
  mat Xt, Zt;
  if (use_row_major) {
    Xt = Xs.t();
    Zt = Zs.t();
  }
  const mat& X_ref = use_row_major ? Xt : Xs;
  const mat& Z_ref = use_row_major ? Zt : Zs;

  const int threads = simplex_fast::resolve_threads(
      n_threads, static_cast<std::size_t>(n), 1024);

  vec theta = start % sc;
  auto init_check = simplex_fast::eval_fast(
      theta, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
      mean_link, n_threads, true, false, false, disp_link, weights);
  if (!init_check.valid || !std::isfinite(init_check.nll)) {
    Rcpp::stop("Initial parameter vector produces a non-finite objective or gradient.");
  }

  int fn_evals = 1;
  int grad_evals = 1;
  int last_n_sat = init_check.n_saturated;

  // Inner beta-step: minimize -l(beta, gamma) over beta holding gamma fixed.
  const double inner_grad_tol = std::min(grad_tol * 0.1, 1e-9);
  const double inner_rel_tol = std::min(rel_tol * 0.1, 1e-12);

  auto optimize_beta_core = [&](vec& th) -> simplex_fast::EvalHessResult {
    auto eval_b_fg = [&](const vec& b) -> simplex_fast::EvalResult {
      vec full = th;
      if (p > 0) full.head(p) = b;
      auto r = simplex_fast::eval_fast(
          full, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
          mean_link, n_threads, true, false, false, disp_link, weights);
      ++fn_evals;
      ++grad_evals;
      return simplex_fast::EvalResult{
        r.nll, p > 0 ? r.grad.head(p) : vec(), r.valid, r.n_saturated
      };
    };

    if (p == 0) {
      auto r = simplex_fast::eval_fast(
          th, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
          mean_link, n_threads, true, false, false, disp_link, weights);
      ++fn_evals;
      ++grad_evals;
      return r;
    }

    if (p > 32) {
      Rcpp::List bo = simplex_fast::bfgs_minimize(
          th.head(p), eval_b_fg, 100, inner_rel_tol, inner_grad_tol, false);
      th.head(p) = Rcpp::as<vec>(bo["par"]);
      auto r = simplex_fast::eval_fast(
          th, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
          mean_link, n_threads, true, false, false, disp_link, weights);
      ++fn_evals;
      ++grad_evals;
      return r;
    }

    auto cur = simplex_fast::eval_fast(
        th, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
        mean_link, n_threads, true, true, true, disp_link, weights);
    ++fn_evals;
    ++grad_evals;
    if (!cur.valid) return cur;

    for (int bit = 0; bit < 40; ++bit) {
      Rcpp::checkUserInterrupt();
      const vec gb = cur.grad.head(p);
      if (arma::abs(gb).max() <= inner_grad_tol) break;

      const mat Hbb = cur.hess.submat(0, 0, p - 1, p - 1);
      vec dir;
      double slope = 0.0;
      bool have_dir = false;
      const double gnorm = arma::norm(gb, 2);

      auto try_dir = [&](const mat& M) -> bool {
        mat R;
        if (!arma::chol(R, M)) return false;
        vec tmp;
        if (!arma::solve(tmp, arma::trimatl(R.t()), -gb, arma::solve_opts::no_approx)) return false;
        if (!arma::solve(dir, arma::trimatu(R), tmp, arma::solve_opts::no_approx)) return false;
        if (!dir.is_finite()) return false;
        slope = arma::dot(gb, dir);
        return std::isfinite(slope) && (slope < -1e-14 * gnorm * arma::norm(dir, 2));
      };

      have_dir = try_dir(Hbb);
      if (!have_dir && bit >= 1) {
        auto fr = simplex_fast::eval_fast(
            th, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
            mean_link, n_threads, true, true, true, disp_link, weights);
        ++fn_evals;
        ++grad_evals;
        if (fr.valid) have_dir = try_dir(fr.hess.submat(0, 0, p - 1, p - 1));
      }
      if (!have_dir) {
        dir = -gb;
        slope = -(gnorm * gnorm);
      }

      double step = 1.0;
      if (!have_dir) {
        const double dmax = arma::abs(dir).max();
        if (std::isfinite(dmax) && dmax > 1.0) step = 1.0 / dmax;
      }

      bool accepted = false;
      simplex_fast::EvalHessResult cand;
      for (int ls = 0; ls < 35; ++ls) {
        vec th_try = th;
        th_try.head(p) += step * dir;
        const bool next_fisher = (bit < 1);
        if (ls == 0 && have_dir) {
          cand = simplex_fast::eval_fast(
              th_try, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
              mean_link, n_threads, true, true, next_fisher, disp_link, weights);
          ++fn_evals;
          ++grad_evals;
          // Sufficient decrease of -l, or of the score norm, which still
          // makes progress at the rounding floor of -l.
          if (cand.valid && std::isfinite(cand.nll) &&
              (cand.nll <= cur.nll + 1e-4 * step * slope ||
               arma::norm(cand.grad.head(p), 2) <= (1.0 - 1e-4 * step) * gnorm)) {
            accepted = true;
            break;
          }
        } else {
          auto fg = simplex_fast::eval_fast(
              th_try, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
              mean_link, n_threads, true, false, false, disp_link, weights);
          ++fn_evals;
          ++grad_evals;
          if (fg.valid && std::isfinite(fg.nll) &&
              (fg.nll <= cur.nll + 1e-4 * step * slope ||
               arma::norm(fg.grad.head(p), 2) <= (1.0 - 1e-4 * step) * gnorm)) {
            cand = simplex_fast::eval_fast(
                th_try, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
                mean_link, n_threads, true, true, false, disp_link, weights);
            ++fn_evals;
            ++grad_evals;
            accepted = cand.valid;
            break;
          }
        }
        step *= 0.5;
      }

      if (!accepted) {
        // No decrease along the Newton direction: final when the score is at the
        // noise floor, otherwise continue with BFGS.
        if (arma::abs(gb).max() <= std::sqrt(inner_grad_tol)) break;
        Rcpp::List bo = simplex_fast::bfgs_minimize(
            th.head(p), eval_b_fg, 60, inner_rel_tol, inner_grad_tol, false);
        th.head(p) = Rcpp::as<vec>(bo["par"]);
        cur = simplex_fast::eval_fast(
            th, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
            mean_link, n_threads, true, false, false, disp_link, weights);
        ++fn_evals;
        ++grad_evals;
        break;
      }

      const double rel_ch = std::abs(cur.nll - cand.nll) / (1.0 + std::abs(cur.nll));
      th.head(p) += step * dir;
      cur = std::move(cand);
      // Stop at the objective's noise floor only once the score is small, since
      // the profile gradient in gamma assumes that the mean score is zero.
      if (rel_ch <= inner_rel_tol && arma::abs(cur.grad.head(p)).max() <= 1e2 * inner_grad_tol) {
        break;
      }
    }
    return cur;
  };

  // Inner solve polished by Newton steps, since log det J_bb depends on beta to
  // first order. Returns the evaluation with the observed Hessian (p > 0).
  auto optimize_beta = [&](vec& th) -> simplex_fast::EvalHessResult {
    auto cur = optimize_beta_core(th);
    if (p == 0) return cur;
    auto eval_obs = [&](const vec& t) {
      ++fn_evals;
      ++grad_evals;
      return simplex_fast::eval_fast(
          t, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
          mean_link, n_threads, true, true, false, disp_link, weights);
    };
    if (!cur.valid || !std::isfinite(cur.nll)) return cur;
    auto obs = eval_obs(th);
    if (!obs.valid || !obs.hess.is_finite()) return obs;
    for (int it = 0; it < 4; ++it) {
      const vec gb = obs.grad.head(p);
      mat R;
      vec v, dir;
      if (!arma::chol(R, obs.hess.submat(0, 0, p - 1, p - 1)) ||
          !arma::solve(v, arma::trimatl(R.t()), -gb, arma::solve_opts::no_approx) ||
          !arma::solve(dir, arma::trimatu(R), v, arma::solve_opts::no_approx)) {
        break;
      }
      // Remaining error below 1e-12 standard errors.
      if (arma::dot(v, v) <= 1e-24) break;
      vec th_try = th;
      th_try.head(p) += dir;
      auto cand = eval_obs(th_try);
      if (!cand.valid || !std::isfinite(cand.nll) || !cand.hess.is_finite() ||
          !(arma::norm(cand.grad.head(p), 2) < 0.5 * arma::norm(gb, 2))) {
        break;
      }
      th = th_try;
      obs = std::move(cand);
    }
    return obs;
  };

  // Precomputed beta-dependent arrays for the gamma REML objective. The
  // observed information is J_bb = X' diag{w c / phi} X with
  // c = 0.5 d^2 d(y; mu) / d eta^2 = 0.5 (d_mumu mu'^2 + d_mu mu'').
  std::vector<double> dev_cache(static_cast<std::size_t>(n), 0.0);
  std::vector<double> wc_cache(static_cast<std::size_t>(n), 0.0);
  // w dc/d eta = 0.5 w (d_mumumu mu'^3 + 3 d_mumu mu' mu'' + d_mu mu'''), for
  // the beta-derivative of log det J_bb used by the profile gradient.
  std::vector<double> wdc_cache(static_cast<std::size_t>(n), 0.0);
  std::vector<double> w1_dpop(static_cast<std::size_t>(n), 0.0);
  std::vector<double> inv_phi_cache(static_cast<std::size_t>(n), 0.0);
  vec dlogdet_dbeta(p, arma::fill::zeros);
  double cst_sum = 0.0;
  // Set when J_bb is not positive definite at the current evaluation point.
  bool jbb_not_pd = false;

  auto prepare_beta_cache = [&](const vec& beta_cur) -> bool {
    const double* bp = beta_cur.memptr();
    int invalid = 0;
    int sat_tot = 0;
    double cst = 0.0;

#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:invalid) reduction(+:cst,sat_tot) if(threads > 1)
#endif
    for (uword i = 0; i < n; ++i) {
      const double yi = yp[i];
      if (!(yi > 0.0 && yi < 1.0) || !std::isfinite(yi)) {
        invalid = 1;
        continue;
      }
      double em = 0.0;
      for (uword j = 0; j < p; ++j) em += Xp[j * n + i] * bp[j];
      if (use_off_mu) em += omu[i];
      double mu = 0.0, dmu = 0.0, d2mu = 0.0, d3mu = 0.0;
      bool sat = false;
      if (!std::isfinite(em) ||
          !mean_deriv3_from_eta(em, mean_link, mu, dmu, d2mu, d3mu, &sat)) {
        invalid = 1;
        continue;
      }
      if (sat) ++sat_tot;
      const double wi = use_weights ? wp[i] : 1.0;
      double dev_i = 0.0, dd1 = 0.0, dd2 = 0.0, dd3 = 0.0;
      unit_dev_deriv3(yi, iyp[i], mu, dev_i, dd1, dd2, dd3);
      const std::size_t ii = static_cast<std::size_t>(i);
      dev_cache[ii] = dev_i;
      wc_cache[ii] = wi * 0.5 * (dd2 * dmu * dmu + dd1 * d2mu);
      wdc_cache[ii] = wi * 0.5 * (dd3 * dmu * dmu * dmu + 3.0 * dd2 * dmu * d2mu +
                                  dd1 * d3mu);
      if (!std::isfinite(dev_i) || !std::isfinite(wc_cache[ii]) ||
          !std::isfinite(wdc_cache[ii])) {
        invalid = 1;
        continue;
      }
      cst += wi * (-0.5 * simplex_fast::LOG_2PI - 1.5 * lyp[i]);
    }
    cst_sum = cst;
    last_n_sat = sat_tot;
    return (invalid == 0) && std::isfinite(cst_sum);
  };

  auto eval_gamma_reml = [&](const vec& gam) -> simplex_fast::EvalResult {
    ++fn_evals;
    ++grad_evals;
    auto fail_g = [&]() {
      return simplex_fast::EvalResult{
        std::numeric_limits<double>::infinity(), vec(q, arma::fill::zeros), false, last_n_sat
      };
    };

    const double* gp = gam.memptr();
    std::vector<double> nll_local(static_cast<std::size_t>(threads), 0.0);
    std::vector<double> nll_comp(static_cast<std::size_t>(threads), 0.0);
    std::vector<std::vector<double>> glik_local(static_cast<std::size_t>(threads));
    std::vector<std::vector<double>> jbb_local(static_cast<std::size_t>(threads));
    int invalid = 0;

#ifdef _OPENMP
    #pragma omp parallel num_threads(threads) reduction(|:invalid) if(threads > 1)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      double ln = 0.0, lc = 0.0;
      std::vector<double> gl(q, 0.0);
      std::vector<double> jbb(p * p, 0.0);

#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (uword i = 0; i < n; ++i) {
        double ep = 0.0;
        for (uword k = 0; k < q; ++k) ep += Zp[k * n + i] * gp[k];
        if (use_off_phi) ep += ophi[i];

        double phi = 0.0, log_phi = 0.0, inv_phi = 0.0;
        double dphi_over_phi = 0.0, dphi = 0.0, d2phi = 0.0;
        if (!simplex_fast::disp_from_eta(ep, disp_link, phi, log_phi, inv_phi,
                                         dphi_over_phi, dphi, d2phi)) {
          invalid = 1;
          continue;
        }
        const double wi = use_weights ? wp[i] : 1.0;
        const double dev_i = dev_cache[static_cast<std::size_t>(i)];
        const double term = wi * (0.5 * log_phi + 0.5 * dev_i * inv_phi);
        if (!std::isfinite(term)) {
          invalid = 1;
          continue;
        }
        simplex_fast::two_sum_acc(ln, lc, term);

        double score_phi = 0.0, neg_d2_phi = 0.0, fisher_phi = 0.0;
        simplex_fast::disp_score_hess(dev_i, inv_phi, dphi_over_phi, dphi, d2phi, disp_link,
                                      score_phi, neg_d2_phi, fisher_phi);
        const double ws = wi * score_phi;
        for (uword k = 0; k < q; ++k) gl[k] -= ws * Zp[k * n + i];

        // Row weight of J_bb is w c / phi; d(1/phi)/d eta_phi = -dphi_over_phi / phi.
        inv_phi_cache[static_cast<std::size_t>(i)] = inv_phi;
        const double w_tot_i = wc_cache[static_cast<std::size_t>(i)] * inv_phi;
        w1_dpop[static_cast<std::size_t>(i)] = w_tot_i * dphi_over_phi;

        for (uword j = 0; j < p; ++j) {
          const double w_xj = w_tot_i * Xp[j * n + i];
          double* row_j = jbb.data() + j * p;
          for (uword k = j; k < p; ++k) row_j[k] += w_xj * Xp[k * n + i];
        }
      }

      const std::size_t utid = static_cast<std::size_t>(tid);
      nll_local[utid] = ln;
      nll_comp[utid] = lc;
      glik_local[utid] = std::move(gl);
      jbb_local[utid] = std::move(jbb);
    }

    if (invalid != 0) return fail_g();

    double nll_part = 0.0, nll_c = 0.0;
    for (std::size_t t = 0; t < nll_local.size(); ++t) {
      simplex_fast::two_sum_acc(nll_part, nll_c, nll_local[t]);
      nll_c += nll_comp[t];
    }
    nll_part += nll_c;

    vec grad_g(q, arma::fill::zeros);
    for (std::size_t t = 0; t < glik_local.size(); ++t) {
      if (glik_local[t].empty()) continue;
      for (uword k = 0; k < q; ++k) grad_g[k] += glik_local[t][k];
    }

    double logdet_Jbb = 0.0;
    if (p > 0) {
      mat Jbb(p, p, arma::fill::zeros);
      for (std::size_t t = 0; t < jbb_local.size(); ++t) {
        if (jbb_local[t].empty()) continue;
        for (uword j = 0; j < p; ++j) {
          for (uword k = j; k < p; ++k) Jbb(j, k) += jbb_local[t][j * p + k];
        }
      }
      for (uword j = 0; j < p; ++j) {
        for (uword k = j + 1; k < p; ++k) Jbb(k, j) = Jbb(j, k);
      }

      // l_R is undefined where J_bb is not positive definite: such a point is
      // rejected (the line search backtracks), never replaced by I_bb.
      mat R;
      if (!arma::chol(R, Jbb)) {
        jbb_not_pd = true;
        return fail_g();
      }
      for (uword j = 0; j < p; ++j) logdet_Jbb += 2.0 * std::log(R(j, j));
      mat Rinv;
      if (!arma::inv(Rinv, arma::trimatu(R))) return fail_g();
      const mat Iinv = Rinv * Rinv.t();
      const double* Ip = Iinv.memptr();

      std::vector<std::vector<double>> gpen_local(static_cast<std::size_t>(threads));
      std::vector<std::vector<double>> gbeta_local(static_cast<std::size_t>(threads));
#ifdef _OPENMP
      #pragma omp parallel num_threads(threads) if(threads > 1)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        std::vector<double> gpen(q, 0.0);
        std::vector<double> gbeta(p, 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (uword i = 0; i < n; ++i) {
          double quad = 0.0;
          for (uword j = 0; j < p; ++j) {
            const double xij = Xp[j * n + i];
            double s = Ip[j * p + j] * xij;
            for (uword k = j + 1; k < p; ++k) {
              s += 2.0 * Ip[k * p + j] * Xp[k * n + i];
            }
            quad += xij * s;
          }
          const std::size_t ii = static_cast<std::size_t>(i);
          const double coeff = -0.5 * w1_dpop[ii] * quad;
          for (uword k = 0; k < q; ++k) gpen[k] += coeff * Zp[k * n + i];
          // d log det J_bb / d beta = sum_i (w_i / phi_i)(d c_i / d eta_mu) h_i x_i.
          const double cb = wdc_cache[ii] * inv_phi_cache[ii] * quad;
          for (uword j = 0; j < p; ++j) gbeta[j] += cb * Xp[j * n + i];
        }
        gpen_local[static_cast<std::size_t>(tid)] = std::move(gpen);
        gbeta_local[static_cast<std::size_t>(tid)] = std::move(gbeta);
      }

      for (std::size_t t = 0; t < gpen_local.size(); ++t) {
        if (gpen_local[t].empty()) continue;
        for (uword k = 0; k < q; ++k) grad_g[k] += gpen_local[t][k];
      }
      dlogdet_dbeta.zeros();
      for (std::size_t t = 0; t < gbeta_local.size(); ++t) {
        if (gbeta_local[t].empty()) continue;
        for (uword j = 0; j < p; ++j) dlogdet_dbeta[j] += gbeta_local[t][j];
      }
      if (!dlogdet_dbeta.is_finite()) return fail_g();
    }

    const double reml_nll = -cst_sum + nll_part + 0.5 * logdet_Jbb;
    if (!std::isfinite(reml_nll) || !grad_g.is_finite()) return fail_g();
    return simplex_fast::EvalResult{reml_nll, std::move(grad_g), true, last_n_sat};
  };

  // Initial beta optimization at starting gamma.
  auto b_res = optimize_beta(theta);
  if (!b_res.valid || !std::isfinite(b_res.nll)) {
    Rcpp::stop("Failed to optimize mean parameters during REML initialization.");
  }

  int convergence = 0;
  int iter_done = 0;
  std::string message = "Converged: no dispersion parameters to estimate.";
  double std_nll = b_res.nll;
  double reml_nll = std::numeric_limits<double>::infinity();
  vec grad_reml(d, arma::fill::zeros);
  if (p > 0) grad_reml.head(p) = b_res.grad.head(p);

  // Profiled REML objective in gamma: -l(beta_hat(gamma), gamma) +
  // 0.5 log det J_bb(beta_hat(gamma), gamma), with beta_hat(gamma) the ML
  // solution at fixed gamma. Its total derivative adds the beta-path term
  // (d/d beta) * d beta_hat / d gamma, with d beta_hat / d gamma =
  // -K_bb^{-1} K_bg from the observed Hessian K of -l.
  vec beta_warm = theta.head(p);
  double best_val = std::numeric_limits<double>::infinity();
  // Successful profile evaluations, so that the state found at a given gamma
  // is reported even if a later re-evaluation from another warm start fails.
  struct ProfileState {
    vec gam, beta, grad, score;
    double nll = 0.0, std_nll = 0.0;
  };
  std::vector<ProfileState> states;
  constexpr std::size_t max_states = 512;
  auto eval_profile = [&](const vec& gam, vec* beta_out,
                          double* std_out, vec* score_out) -> simplex_fast::EvalResult {
    auto fail_p = [&]() {
      return simplex_fast::EvalResult{
        std::numeric_limits<double>::infinity(), vec(q, arma::fill::zeros), false, last_n_sat
      };
    };
    vec th(d);
    if (p > 0) th.head(p) = beta_warm;
    th.tail(q) = gam;
    const auto br = optimize_beta(th);
    if (!br.valid || !std::isfinite(br.nll) || !br.hess.is_finite()) return fail_p();
    if (!prepare_beta_cache(th.head(p))) return fail_p();
    auto gr = eval_gamma_reml(gam);
    if (!gr.valid || !std::isfinite(gr.nll)) return fail_p();
    vec grad_tot = gr.grad;
    vec th_grad(d, arma::fill::zeros);
    if (p > 0) {
      const mat Kbb = br.hess.submat(0, 0, p - 1, p - 1);
      const mat Kbg = br.hess.submat(0, p, p - 1, d - 1);
      mat dbdg;
      if (!arma::solve(dbdg, Kbb, -Kbg, arma::solve_opts::no_approx) ||
          !dbdg.is_finite()) {
        return fail_p();
      }
      const vec dbeta = br.grad.head(p) + 0.5 * dlogdet_dbeta;
      grad_tot += dbdg.t() * dbeta;
      if (score_out) *score_out = br.grad.head(p);
      th_grad = br.grad;
    }
    if (!grad_tot.is_finite()) return fail_p();
    if (gr.nll < best_val) {
      best_val = gr.nll;
      if (p > 0) beta_warm = th.head(p);
    }
    if (beta_out) *beta_out = th.head(p);
    if (std_out) *std_out = br.nll;
    if (states.size() == max_states) states.erase(states.begin());
    ProfileState st;
    st.gam = gam;
    st.beta = th.head(p);
    st.grad = grad_tot;
    st.score = (p > 0) ? vec(th_grad.head(p)) : vec();
    st.nll = gr.nll;
    st.std_nll = br.nll;
    states.push_back(std::move(st));
    return simplex_fast::EvalResult{gr.nll, std::move(grad_tot), true, last_n_sat};
  };

  vec gamma_hat = theta.tail(q);
  if (q > 0) {
    auto objective = [&](const vec& gam) {
      return eval_profile(gam, nullptr, nullptr, nullptr);
    };
    // The restricted likelihood needs a positive definite J_bb at the start.
    jbb_not_pd = false;
    if (!objective(gamma_hat).valid) {
      if (jbb_not_pd) {
        Rcpp::stop("The observed information of the mean parameters is not positive "
                   "definite at the starting values; the REML criterion is undefined "
                   "there. Supply other starting values or use type = \"ML\".");
      }
      Rcpp::stop("Non-finite REML objective at the starting values.");
    }
    Rcpp::List g_opt = simplex_fast::bfgs_minimize(
        gamma_hat, objective, maxit, rel_tol, grad_tol, trace);
    gamma_hat = Rcpp::as<vec>(g_opt["par"]);
    convergence = Rcpp::as<int>(g_opt["convergence"]);
    message = Rcpp::as<std::string>(g_opt["message"]);
    iter_done = Rcpp::as<int>(g_opt["iterations"]);

    // Largest |z_ij| of each column over the rows with positive weight.
    vec z_max(q, arma::fill::zeros);
    for (uword j = 0; j < q; ++j) {
      for (uword i = 0; i < n; ++i) {
        if (use_weights && !(wp[i] > 0.0)) continue;
        z_max[j] = std::max(z_max[j], std::abs(Zs(i, j)));
      }
      if (!(z_max[j] > 0.0)) z_max[j] = 1.0;
    }

    // Central differences of the analytic profile gradient give the Hessian of
    // the profiled objective in gamma (q is small). Each step changes eta_phi by
    // at most 1e-5, relative to its smallest value for the affine links.
    auto profile_hessian = [&](const vec& gam, mat& Hg) -> bool {
      Hg.set_size(q, q);
      double eta_step = 1e-5;
      if (disp_link != simplex_fast::DISP_LOG) {
        double lo = std::numeric_limits<double>::infinity();
        double hi = 0.0;
        for (uword i = 0; i < n; ++i) {
          if (use_weights && !(wp[i] > 0.0)) continue;
          double ep = use_off_phi ? ophi[i] : 0.0;
          for (uword k = 0; k < q; ++k) ep += Zs(i, k) * gam[k];
          lo = std::min(lo, std::abs(ep));
          hi = std::max(hi, std::abs(ep));
        }
        eta_step *= std::max(lo, 1e-4 * hi);
        if (!std::isfinite(eta_step) || !(eta_step > 0.0)) return false;
      }
      for (uword j = 0; j < q; ++j) {
        const double h = eta_step / z_max[j];
        vec gp = gam, gm = gam;
        gp[j] += h;
        gm[j] -= h;
        const auto rp = eval_profile(gp, nullptr, nullptr, nullptr);
        const auto rm = eval_profile(gm, nullptr, nullptr, nullptr);
        if (!rp.valid || !rm.valid) return false;
        Hg.col(j) = (rp.grad - rm.grad) / (2.0 * h);
      }
      Hg = 0.5 * (Hg + Hg.t());
      return Hg.is_finite();
    };

    // Newton refinement on the analytic profile gradient. Skipped when
    // maxit = 0 so that no iteration is taken.
    if (maxit > 0) {
      auto cur = eval_profile(gamma_hat, nullptr, nullptr, nullptr);
      for (int it = 0; it < 10 && cur.valid; ++it) {
        Rcpp::checkUserInterrupt();
        const double g_inf = arma::abs(cur.grad).max();
        if (g_inf <= 1e-10) break;
        mat Hg;
        if (!profile_hessian(gamma_hat, Hg)) break;
        mat R;
        if (!arma::chol(R, Hg)) break;
        const vec dir = -arma::solve(arma::trimatu(R),
                                     arma::solve(arma::trimatl(R.t()), cur.grad));
        if (!dir.is_finite()) break;
        // Accept the (possibly halved) step only if the gradient norm decreases.
        bool accepted = false;
        double step = 1.0;
        for (int ls = 0; ls < 10; ++ls) {
          const vec g_try = gamma_hat + step * dir;
          auto cand = eval_profile(g_try, nullptr, nullptr, nullptr);
          if (cand.valid && arma::abs(cand.grad).max() < g_inf) {
            gamma_hat = g_try;
            cur = std::move(cand);
            accepted = true;
            break;
          }
          step *= 0.5;
        }
        if (!accepted) break;
      }
    }

    // Report beta_hat(gamma_hat) and the criteria at gamma_hat. When the inner
    // solve fails from the current warm start, the state stored when the point
    // was first evaluated is used; failing that, the last valid state.
    std::string reason;
    ProfileState fin_state;
    vec beta_fin, score_fin;
    double std_fin = std::numeric_limits<double>::infinity();
    const auto fin = eval_profile(gamma_hat, &beta_fin, &std_fin, &score_fin);
    bool fallback_state = false;
    if (fin.valid && std::isfinite(fin.nll)) {
      fin_state.gam = gamma_hat;
      fin_state.beta = beta_fin;
      fin_state.grad = fin.grad;
      fin_state.score = score_fin;
      fin_state.nll = fin.nll;
      fin_state.std_nll = std_fin;
    } else {
      if (states.empty()) {
        Rcpp::stop("The REML criterion could not be evaluated at any dispersion "
                   "estimate; use type = \"ML\".");
      }
      auto it = std::find_if(states.rbegin(), states.rend(), [&](const ProfileState& st) {
        return arma::approx_equal(st.gam, gamma_hat, "absdiff", 0.0);
      });
      fallback_state = (it == states.rend());
      fin_state = fallback_state ? states.back() : *it;
    }
    if (p > 0) theta.head(p) = fin_state.beta;
    theta.tail(q) = fin_state.gam;
    reml_nll = fin_state.nll;
    std_nll = fin_state.std_nll;
    if (p > 0) grad_reml.head(p) = fin_state.score;
    grad_reml.tail(q) = fin_state.grad;

    // Final status from the returned point: the dispersion block uses the
    // Hessian of the profiled criterion, the mean block the observed
    // information -d2l/dbeta2, each with the rule of converged_at().
    const double g_gamma = arma::abs(fin_state.grad).max();
    mat Hg;
    const bool have_Hg = profile_hessian(fin_state.gam, Hg);
    const double dec_gamma = have_Hg
        ? simplex_fast::spd_newton_decrement(fin_state.grad, Hg)
        : std::numeric_limits<double>::quiet_NaN();
    double g_beta = 0.0;
    double dec_beta = 0.0;
    if (p > 0) {
      g_beta = arma::abs(fin_state.score).max();
      const auto hk = simplex_fast::eval_fast(
          theta, y, X_ref, Z_ref, use_row_major, off_mu, off_phi, log_yv, inv_yv,
          mean_link, n_threads, true, true, false, disp_link, weights);
      ++fn_evals;
      ++grad_evals;
      dec_beta = hk.valid
          ? simplex_fast::spd_newton_decrement(
                fin_state.score, hk.hess.submat(0, 0, p - 1, p - 1))
          : std::numeric_limits<double>::quiet_NaN();
    }
    const double g_fin = arma::abs(grad_reml % sc).max();
    const bool ok = !fallback_state &&
        simplex_fast::converged_at(g_gamma, dec_gamma, grad_tol) &&
        simplex_fast::converged_at(g_beta, dec_beta, grad_tol);
    if (ok) {
      convergence = 0;
      reason = "the REML criterion is stationary at the dispersion estimate";
    } else {
      convergence = (convergence == 1) ? 1 : 2;
      if (fallback_state) {
        reason = "The REML criterion could not be re-evaluated at the final "
                 "dispersion estimate; the last valid iterate is returned";
      } else if (convergence == 1) {
        reason = "Maximum number of iterations reached";
      } else {
        reason = "No stationary point of the REML criterion was found; it can be "
                 "unbounded where the information of the mean coefficients is singular";
      }
    }
    message = simplex_fast::status_message(convergence, reason, g_fin, dec_gamma, have_Hg);
  } else {
    reml_nll = b_res.nll;
    if (p > 0) {
      if (!prepare_beta_cache(theta.head(p))) {
        Rcpp::stop("Non-finite evaluation while assessing the REML objective.");
      }
      const auto gr = eval_gamma_reml(vec());
      if (!gr.valid) Rcpp::stop("Non-finite REML objective at the mean estimate.");
      reml_nll = gr.nll;
    }
  }

  // log det J_bb of the original columns is 2 sum(log sx) above the scaled one.
  const double log_sx = arma::accu(arma::log(sx));
  return List::create(
    Named("par") = vec(theta / sc),
    Named("value") = std_nll,
    Named("reml_value") = reml_nll + log_sx,
    Named("gradient") = vec(grad_reml % sc),
    Named("max_scaled_gradient") = (d > 0) ? arma::abs(grad_reml).max() : 0.0,
    Named("convergence") = convergence,
    Named("message") = message,
    Named("iterations") = iter_done,
    Named("function_evaluations") = fn_evals,
    Named("gradient_evaluations") = grad_evals,
    Named("n_saturated") = last_n_sat
  );
}


// Fast exact damped Newton-Raphson solver for zero-/one-inflated boundary
// logistic (binary) and 3-class multinomial logistic submodels.
// [[Rcpp::export]]
Rcpp::List simplex_boundary_logit_cpp(
    const arma::ivec& y_cat,
    const arma::mat& X0,
    const arma::mat& X1,
    const bool has_zero,
    const bool has_one,
    const int maxit = 100,
    const double tol = 1e-10,
    Rcpp::Nullable<Rcpp::NumericVector> off0_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> off1_ = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> weights_ = R_NilValue) {

  if (!has_zero && !has_one) {
    Rcpp::stop("At least one of 'has_zero' or 'has_one' must be TRUE.");
  }

  const uword n = y_cat.n_elem;
  const uword p0 = has_zero ? X0.n_cols : 0;
  const uword p1 = has_one ? X1.n_cols : 0;
  const uword d = p0 + p1;

  if (has_zero && (X0.n_rows != n || p0 == 0)) {
    Rcpp::stop("Non-conformable zero-inflation design matrix 'X0'.");
  }
  if (has_one && (X1.n_rows != n || p1 == 0)) {
    Rcpp::stop("Non-conformable one-inflation design matrix 'X1'.");
  }

  const vec off0 = off0_.isNotNull() ? Rcpp::as<vec>(off0_.get()) : vec();
  const vec off1 = off1_.isNotNull() ? Rcpp::as<vec>(off1_.get()) : vec();
  vec weights = weights_.isNotNull() ? Rcpp::as<vec>(weights_.get()) : vec();
  if (has_zero && off0.n_elem != 0 && off0.n_elem != n) {
    Rcpp::stop("Length of 'off0' does not match 'y_cat'.");
  }
  if (has_one && off1.n_elem != 0 && off1.n_elem != n) {
    Rcpp::stop("Length of 'off1' does not match 'y_cat'.");
  }
  simplex_fast::validate_weights(weights, n);

  // Iterate with unit-RMS columns and positive weights of mean one, so that the
  // iterations do not depend on the units of the covariates or of the weights.
  double w_scale = 1.0;
  if (weights.n_elem == n && n > 0) {
    w_scale = arma::accu(weights) /
        static_cast<double>(arma::accu(weights > 0.0));
    weights /= w_scale;
  }
  vec sc(d, arma::fill::ones);
  if (has_zero) sc.head(p0) = simplex_fast::column_rms(X0, weights);
  if (has_one) sc.tail(p1) = simplex_fast::column_rms(X1, weights);
  const mat X0s = has_zero ? simplex_fast::scale_columns(X0, sc.head(p0)) : mat();
  const mat X1s = has_one ? simplex_fast::scale_columns(X1, sc.tail(p1)) : mat();

  const int* ycp = y_cat.memptr();
  for (uword i = 0; i < n; ++i) {
    if (ycp[i] < 0 || ycp[i] > 2) {
      Rcpp::stop("'y_cat' entries must be 0 (interior), 1 (zero), or 2 (one).");
    }
  }

  const bool use_off0 = has_zero && (off0.n_elem == n);
  const bool use_off1 = has_one && (off1.n_elem == n);
  const bool use_weights = (weights.n_elem == n);
  const double* X0p = has_zero ? X0s.memptr() : nullptr;
  const double* X1p = has_one ? X1s.memptr() : nullptr;
  const double* o0p = use_off0 ? off0.memptr() : nullptr;
  const double* o1p = use_off1 ? off1.memptr() : nullptr;
  const double* wp = use_weights ? weights.memptr() : nullptr;

  auto log1pexp = [](const double x) noexcept -> double {
    if (x > 0.0) return x + std::log1p(std::exp(-x));
    return std::log1p(std::exp(x));
  };

  struct BoundEval {
    double nll;
    vec grad;
    mat hess;
    bool valid;
  };

  auto eval_bound = [&](const vec& th, const bool need_hess) -> BoundEval {
    BoundEval out;
    out.nll = 0.0;
    out.grad.zeros(d);
    if (need_hess) out.hess.zeros(d, d);
    out.valid = true;

    double nll_s = 0.0, nll_c = 0.0;
    const double* a0 = has_zero ? th.memptr() : nullptr;
    const double* a1 = has_one ? (th.memptr() + p0) : nullptr;

    for (uword i = 0; i < n; ++i) {
      const double wi = use_weights ? wp[i] : 1.0;
      const int cat = ycp[i];

      if (has_zero && !has_one) {
        double e0 = use_off0 ? o0p[i] : 0.0;
        for (uword j = 0; j < p0; ++j) e0 += X0p[j * n + i] * a0[j];
        if (!std::isfinite(e0)) { out.valid = false; return out; }
        const double p0i = simplex_fast::logistic_stable(e0);
        const double y0 = (cat == 1) ? 1.0 : 0.0;
        simplex_fast::two_sum_acc(nll_s, nll_c, wi * (log1pexp(e0) - y0 * e0));
        const double r0 = wi * (p0i - y0);
        for (uword j = 0; j < p0; ++j) out.grad[j] += r0 * X0p[j * n + i];
        if (need_hess) {
          const double w00 = wi * p0i * (1.0 - p0i);
          for (uword j = 0; j < p0; ++j) {
            const double wx = w00 * X0p[j * n + i];
            for (uword k = j; k < p0; ++k) out.hess(j, k) += wx * X0p[k * n + i];
          }
        }
      } else if (!has_zero && has_one) {
        double e1 = use_off1 ? o1p[i] : 0.0;
        for (uword j = 0; j < p1; ++j) e1 += X1p[j * n + i] * a1[j];
        if (!std::isfinite(e1)) { out.valid = false; return out; }
        const double p1i = simplex_fast::logistic_stable(e1);
        const double y1 = (cat == 2) ? 1.0 : 0.0;
        simplex_fast::two_sum_acc(nll_s, nll_c, wi * (log1pexp(e1) - y1 * e1));
        const double r1 = wi * (p1i - y1);
        for (uword j = 0; j < p1; ++j) out.grad[j] += r1 * X1p[j * n + i];
        if (need_hess) {
          const double w11 = wi * p1i * (1.0 - p1i);
          for (uword j = 0; j < p1; ++j) {
            const double wx = w11 * X1p[j * n + i];
            for (uword k = j; k < p1; ++k) out.hess(j, k) += wx * X1p[k * n + i];
          }
        }
      } else {
        double e0 = use_off0 ? o0p[i] : 0.0;
        double e1 = use_off1 ? o1p[i] : 0.0;
        for (uword j = 0; j < p0; ++j) e0 += X0p[j * n + i] * a0[j];
        for (uword j = 0; j < p1; ++j) e1 += X1p[j * n + i] * a1[j];
        if (!std::isfinite(e0) || !std::isfinite(e1)) { out.valid = false; return out; }

        const double m = std::max(0.0, std::max(e0, e1));
        const double ex_int = std::exp(-m);
        const double ex0 = std::exp(e0 - m);
        const double ex1 = std::exp(e1 - m);
        const double denom = ex_int + ex0 + ex1;
        const double lse = m + std::log(denom);
        const double p0i = ex0 / denom;
        const double p1i = ex1 / denom;
        const double y0 = (cat == 1) ? 1.0 : 0.0;
        const double y1 = (cat == 2) ? 1.0 : 0.0;

        simplex_fast::two_sum_acc(nll_s, nll_c, wi * (lse - y0 * e0 - y1 * e1));
        const double r0 = wi * (p0i - y0);
        const double r1 = wi * (p1i - y1);
        for (uword j = 0; j < p0; ++j) out.grad[j] += r0 * X0p[j * n + i];
        for (uword j = 0; j < p1; ++j) out.grad[p0 + j] += r1 * X1p[j * n + i];

        if (need_hess) {
          const double w00 = wi * p0i * (1.0 - p0i);
          const double w11 = wi * p1i * (1.0 - p1i);
          const double w01 = -wi * p0i * p1i;
          for (uword j = 0; j < p0; ++j) {
            const double x0j = X0p[j * n + i];
            const double wx00 = w00 * x0j;
            for (uword k = j; k < p0; ++k) out.hess(j, k) += wx00 * X0p[k * n + i];
            const double wx01 = w01 * x0j;
            for (uword k = 0; k < p1; ++k) out.hess(j, p0 + k) += wx01 * X1p[k * n + i];
          }
          for (uword j = 0; j < p1; ++j) {
            const double wx11 = w11 * X1p[j * n + i];
            for (uword k = j; k < p1; ++k) out.hess(p0 + j, p0 + k) += wx11 * X1p[k * n + i];
          }
        }
      }
    }

    out.nll = nll_s + nll_c;
    if (need_hess) {
      for (uword j = 0; j < d; ++j) {
        for (uword k = j + 1; k < d; ++k) out.hess(k, j) = out.hess(j, k);
      }
    }
    if (!std::isfinite(out.nll) || !out.grad.is_finite() ||
        (need_hess && !out.hess.is_finite())) {
      out.valid = false;
    }
    return out;
  };

  vec theta(d, arma::fill::zeros);
  BoundEval cur = eval_bound(theta, true);
  if (!cur.valid) {
    Rcpp::stop("Non-finite initial evaluation in simplex_boundary_logit_cpp().");
  }

  int convergence = 1;
  int iter_done = 0;
  std::string message = "Maximum number of iterations reached.";

  for (int iter = 0; iter < maxit; ++iter) {
    Rcpp::checkUserInterrupt();
    iter_done = iter + 1;

    const double ginf = arma::abs(cur.grad).max();
    if (ginf <= tol && simplex_fast::converged_at(
            ginf, simplex_fast::spd_newton_decrement(cur.grad, cur.hess), tol)) {
      convergence = 0;
      break;
    }

    vec dir;
    double slope = 0.0;
    bool have_dir = false;
    const double gnorm = arma::norm(cur.grad, 2);

    auto try_chol = [&](const mat& M) -> bool {
      mat R;
      if (!arma::chol(R, M)) return false;
      vec tmp;
      if (!arma::solve(tmp, arma::trimatl(R.t()), -cur.grad, arma::solve_opts::no_approx)) return false;
      if (!arma::solve(dir, arma::trimatu(R), tmp, arma::solve_opts::no_approx)) return false;
      if (!dir.is_finite()) return false;
      slope = arma::dot(cur.grad, dir);
      return std::isfinite(slope) && (slope < -1e-14 * gnorm * arma::norm(dir, 2));
    };

    have_dir = try_chol(cur.hess);
    if (!have_dir) {
      double ridge = 1e-10;
      for (int rt = 0; rt < 14 && !have_dir; ++rt) {
        mat Hr = cur.hess;
        Hr.diag() += ridge;
        have_dir = try_chol(Hr);
        ridge *= 10.0;
      }
    }
    if (have_dir && -slope <= tol * tol) {
      convergence = 0;
      break;
    }
    if (!have_dir) {
      dir = -cur.grad;
      slope = -(gnorm * gnorm);
    }

    double step = 1.0;
    if (!have_dir) {
      const double dmax = arma::abs(dir).max();
      if (std::isfinite(dmax) && dmax > 1.0) step = 1.0 / dmax;
    }

    bool accepted = false;
    BoundEval cand;
    for (int ls = 0; ls < 40; ++ls) {
      cand = eval_bound(theta + step * dir, ls == 0);
      if (cand.valid && cand.nll <= cur.nll + 1e-4 * step * slope) {
        if (ls > 0) cand = eval_bound(theta + step * dir, true);
        accepted = cand.valid;
        break;
      }
      step *= 0.5;
    }

    if (!accepted) {
      convergence = 2;
      break;
    }

    const double rel_ch = std::abs(cur.nll - cand.nll) / (1.0 + std::abs(cur.nll));
    theta += step * dir;
    cur = std::move(cand);

    if (rel_ch <= 1e-13 && simplex_fast::converged_at(
            arma::abs(cur.grad).max(),
            simplex_fast::spd_newton_decrement(cur.grad, cur.hess), tol)) {
      convergence = 0;
      break;
    }
  }

  // Final status from the returned point with the rule of converged_at().
  {
    const double ginf = arma::abs(cur.grad).max();
    const double dec = simplex_fast::spd_newton_decrement(cur.grad, cur.hess);
    std::string reason;
    if (simplex_fast::converged_at(ginf, dec, tol)) {
      convergence = 0;
      reason = std::isfinite(dec) ? "Newton decrement <= tolerance"
                                  : "max |gradient| of the scaled problem <= tolerance";
    } else if (convergence != 1) {
      convergence = 2;
      reason = "The optimizer stopped at a point that is not stationary";
    } else {
      reason = "Maximum number of iterations reached";
    }
    message = simplex_fast::status_message(
        convergence, reason, w_scale * arma::abs(cur.grad % sc).max(), dec, true);
  }

  Rcpp::NumericVector pi0(n, 0.0), pi1(n, 0.0), eta0(n, 0.0), eta1(n, 0.0);
  double* pi0p = pi0.begin();
  double* pi1p = pi1.begin();
  double* e0p = eta0.begin();
  double* e1p = eta1.begin();
  const double* a0 = has_zero ? theta.memptr() : nullptr;
  const double* a1 = has_one ? (theta.memptr() + p0) : nullptr;

  for (uword i = 0; i < n; ++i) {
    if (has_zero && !has_one) {
      double e0 = use_off0 ? o0p[i] : 0.0;
      for (uword j = 0; j < p0; ++j) e0 += X0p[j * n + i] * a0[j];
      e0p[i] = e0;
      pi0p[i] = simplex_fast::logistic_stable(e0);
    } else if (!has_zero && has_one) {
      double e1 = use_off1 ? o1p[i] : 0.0;
      for (uword j = 0; j < p1; ++j) e1 += X1p[j * n + i] * a1[j];
      e1p[i] = e1;
      pi1p[i] = simplex_fast::logistic_stable(e1);
    } else {
      double e0 = use_off0 ? o0p[i] : 0.0;
      double e1 = use_off1 ? o1p[i] : 0.0;
      for (uword j = 0; j < p0; ++j) e0 += X0p[j * n + i] * a0[j];
      for (uword j = 0; j < p1; ++j) e1 += X1p[j * n + i] * a1[j];
      e0p[i] = e0;
      e1p[i] = e1;
      const double m = std::max(0.0, std::max(e0, e1));
      const double ex_int = std::exp(-m);
      const double ex0 = std::exp(e0 - m);
      const double ex1 = std::exp(e1 - m);
      const double denom = ex_int + ex0 + ex1;
      pi0p[i] = ex0 / denom;
      pi1p[i] = ex1 / denom;
    }
  }

  return List::create(
    Named("par") = vec(theta / sc),
    Named("value") = w_scale * cur.nll,
    Named("gradient") = vec(w_scale * (cur.grad % sc)),
    Named("hessian") = mat(w_scale * (cur.hess % (sc * sc.t()))),
    Named("pi0") = pi0,
    Named("pi1") = pi1,
    Named("eta0") = eta0,
    Named("eta1") = eta1,
    Named("convergence") = convergence,
    Named("message") = message,
    Named("iterations") = iter_done
  );
}
