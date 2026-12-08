// Two-body elastic scattering from a target in thermal motion with an
// arbitrary center-of-mass angular distribution and, optionally, a varying
// target cross section, after R. Sanchez, A. Previti, and D. Mostacci, "New
// derivation of Blackshow-Murray's formula for the Doppler-broadened
// scattering kernel and calculation of the angular moments via Lagrange
// interpolation," Annals of Nuclear Energy 87, 113-125 (2016).
//
// For the isotropic or tabulated, constant cross section case,
// freegas_sab.hpp integrates the kernel adaptively and is more accurate.
#pragma once

#include "common.hpp"
#include "interp.hpp"
#include "optimize.hpp"
#include "special.hpp"

namespace ndpp {

struct FreeGasKernel {
  Tabular adist;     // center-of-mass cosine PDF
  Tabulated1D xs;    // elastic cross section (Doppler kernel only)
  bool constant_xs;  // whether to use the constant cross section kernel
  double beta;       // (A + 1) / A
  double half_beta_2;
  double alpha;      // A / kT
  double awr;
  double kT;

  static constexpr double X_EXP = 30.;
  static constexpr int N_SUBDIVISIONS = 5;
  static constexpr int N_EOUTS_CXS = 200;
  static constexpr double N_EOUTS_CXS_DE = 199.;

  NDPP_HD double integrand(double Er, double Estar, double E0,
                           double most_of_eta, double most_of_mu_cm) const {
    const double mu_cm = 1. - most_of_mu_cm / Er;
    const double eta = most_of_eta * std::sqrt(Er / Estar - 1.);
    return std::exp(-alpha * (Er - E0) + eta) * i0e(eta) *
           tabular_eval(adist, mu_cm);
  }

  // The kernel at each of n_mu lab cosines for one outgoing energy
  NDPP_HD void er_integral(const double* mus, int n_mu, double Eout,
                           double Ein, double* results) const {
    if (constant_xs) {
      er_integral_cxs(mus, n_mu, Eout, Ein, results);
    } else {
      er_integral_doppler(mus, n_mu, Eout, Ein, results);
    }
  }

  NDPP_HD void er_integral_cxs(const double* mus, int n_mu, double Eout,
                               double Ein, double* results) const {
    const double root_in_out = std::sqrt(Ein * Eout);
    for (int u = 0; u < n_mu; ++u) {
      const double mu_l = mus[u];
      const double E0 = Ein / awr - beta * root_in_out * mu_l;
      const double Estar =
          half_beta_2 * (Ein + Eout - 2. * root_in_out * mu_l);
      const double most_of_eta =
          (awr + 1.) / kT * root_in_out * std::sqrt(1. - mu_l * mu_l);
      const double most_of_mu_cm =
          0.5 * beta * beta * (Ein + Eout - 2. * root_in_out * mu_l);
      const double b = 0.5 * beta * root_in_out *
                       std::sqrt(alpha * (1. - mu_l * mu_l) / Estar);
      double xc = X_EXP + alpha * (E0 - Estar) + b * b;
      if (xc < 0.) {
        results[u] = 0.;
        continue;
      }
      xc = std::sqrt(xc);
      const double lo = dmax(0., b - xc);
      const double minE = Estar + (lo * lo) / alpha;
      const double maxE = Estar + ((b + xc) * (b + xc)) / alpha;
      const double dE = (maxE - minE) / N_EOUTS_CXS_DE;

      // Trapezoidal integration over the relative energy
      double value = 0.;
      double fhi = integrand(minE, Estar, E0, most_of_eta, most_of_mu_cm);
      for (int i = 0; i < N_EOUTS_CXS - 1; ++i) {
        const double flo = fhi;
        fhi = integrand(minE + static_cast<double>(i + 1) * dE, Estar, E0,
                        most_of_eta, most_of_mu_cm);
        value += flo + fhi;
      }
      value *= (maxE - minE) * 0.5;

      const double inv_kappa = Ein != Eout ? 0.5 * beta / std::sqrt(2. * Estar)
                                           : 0.5 / std::sqrt(Ein);
      const double G = std::pow(beta / kT, 1.5) * awr *
                       std::sqrt((awr + 1.) * Eout / (Ein * 2. * PI)) *
                       inv_kappa;
      results[u] = G * value;
    }
  }

  NDPP_HD void er_integral_doppler(const double* mus, int n_mu, double Eout,
                                   double Ein, double* results) const {
    const double root_in_out = std::sqrt(Ein * Eout);
    const std::size_t n_xs = xs.n;
    for (int u = 0; u < n_mu; ++u) {
      const double mu_l = mus[u];
      const double E0 = Ein / awr - beta * root_in_out * mu_l;
      const double Estar =
          half_beta_2 * (Ein + Eout - 2. * root_in_out * mu_l);
      const double most_of_eta =
          (awr + 1.) / kT * root_in_out * std::sqrt(1. - mu_l * mu_l);
      const double most_of_mu_cm =
          0.5 * beta * beta * (Ein + Eout - 2. * root_in_out * mu_l);
      const double b = 0.5 * beta * root_in_out *
                       std::sqrt(alpha * (1. - mu_l * mu_l) / Estar);
      double xc = X_EXP + alpha * (E0 - Estar) + b * b;
      if (xc < 0.) {
        results[u] = 0.;
        continue;
      }
      xc = std::sqrt(xc);
      const double lo = dmax(0., b - xc);
      const double minE = Estar + (lo * lo) / alpha;
      const double maxE = Estar + ((b + xc) * (b + xc)) / alpha;

      // Locations of minE and maxE in the cross section grid (limited so
      // that each interval has an upper point)
      std::size_t start = 0, end = 0;
      if (minE > xs.x[0]) start = bisect(xs.x, minE, 0, n_xs) - 1;
      if (maxE > xs.x[0]) end = bisect(xs.x, maxE, start, n_xs) - 1;
      if (start > n_xs - 2) start = n_xs - 2;
      if (end > n_xs - 2) end = n_xs - 2;

      const double xs_Ein = tabulated1d_eval(xs, Ein);

      double value = 0.;
      for (std::size_t i = start; i <= end; ++i) {
        double Elo, Ehi, xslo, xshi;
        if (i == start) {
          Elo = minE;
          xslo = interpolate(Elo, xs.x[i], xs.x[i + 1], xs.y[i], xs.y[i + 1],
                             LINLIN);
        } else {
          Elo = xs.x[i];
          xslo = xs.y[i];
        }
        if (i == end) {
          Ehi = maxE;
          xshi = interpolate(Ehi, xs.x[i], xs.x[i + 1], xs.y[i], xs.y[i + 1],
                             LINLIN);
        } else {
          Ehi = xs.x[i + 1];
          xshi = xs.y[i + 1];
        }

        // Gauss-Legendre quadrature on each subdivision
        const double dE = (Ehi - Elo) / static_cast<double>(N_SUBDIVISIONS);
        for (int s = 0; s < N_SUBDIVISIONS; ++s) {
          const double Esub_lo = Elo + static_cast<double>(s) * dE;
          double temp_value = 0.;
          for (int p = 0; p < GL2_X_N; ++p) {
            const double Epoint = GL2_X[p] * dE + Esub_lo;
            temp_value += GL2_W[p] *
                          integrand(Epoint, Estar, E0, most_of_eta,
                                    most_of_mu_cm) *
                          interpolate(Epoint, Elo, Ehi, xslo, xshi, LINLIN);
          }
          value += temp_value * (Ehi - Elo);
        }
      }

      const double inv_kappa = Ein != Eout ? 0.5 * beta / std::sqrt(2. * Estar)
                                           : 0.5 / std::sqrt(Ein);
      const double G = std::pow(beta / kT, 1.5) * awr * inv_kappa *
                       std::sqrt((awr + 1.) * Eout / (Ein * 2. * PI)) / xs_Ein;
      results[u] = G * value;
    }
  }
};

// Free-gas two-body scattering at one incoming energy: the kernel and the
// range of outgoing energies over which it is integrated
struct TwoBodyFGK {
  FreeGasKernel kernel;
  double Ein;
  double Eout_min;
  double Eout_max;

  // Fraction of the kernel's peak (at a given cosine) that bounds the range
  // of outgoing energies integrated over
  static constexpr double ROOT_TOL = 1.e-2;
  // Cosines at which the range is found: backward scattering, and forward
  // scattering at 0.9 (the kernel behaves poorly at 1), extrapolated to 1
  static constexpr double MU_BACK = -1.;
  static constexpr double MU_FWD = 0.9;
  static constexpr double INTERP_MU = (MU_FWD - (MU_BACK)) * 0.5;

  // Find the range of outgoing energies; returns an OptimizeStatus
  NDPP_HD int set_range(double Eout_first, double Eout_last) {
    double lo_back, hi_back, lo_fwd, hi_fwd;
    int status = find_range(MU_BACK, Eout_first, Eout_last, &lo_back, &hi_back);
    if (status != OPT_CONVERGED) return status;
    status = find_range(MU_FWD, Eout_first, Eout_last, &lo_fwd, &hi_fwd);
    if (status != OPT_CONVERGED) return status;
    lo_fwd = (1. - INTERP_MU) * lo_back + INTERP_MU * lo_fwd;
    hi_fwd = (1. - INTERP_MU) * hi_back + INTERP_MU * hi_fwd;
    Eout_min = dmin(lo_back, lo_fwd);
    Eout_max = dmax(hi_back, hi_fwd);
    return OPT_CONVERGED;
  }

  // At one cosine, the outgoing energies on either side of the kernel's peak
  // where it falls to ROOT_TOL of the peak. The peak search is bounded to
  // physically possible outgoing energies.
  NDPP_HD int find_range(double mu, double Eout_first, double Eout_last,
                         double* lo, double* hi) const {
    const FreeGasKernel& k = kernel;
    const double E_in = Ein;
    auto negative = [&k, E_in, mu](double Eout) {
      double r;
      if (Eout <= 0.) return 0.;
      k.er_integral(&mu, 1, Eout, E_in, &r);
      return -r;
    };
    int status;
    double fmin;
    const double Eout_search_max = Ein + 12. / kernel.alpha;
    const double peak = fminbound(negative, 0., Eout_search_max, &fmin, &status);
    if (status != OPT_CONVERGED) return status;
    const double value = ROOT_TOL * -fmin;
    auto shifted = [&k, E_in, mu, value](double Eout) {
      double r;
      if (Eout <= 0.) return -value;
      k.er_integral(&mu, 1, Eout, E_in, &r);
      return r - value;
    };
    *lo = brentq(shifted, Eout_first, peak, &status);
    if (status != OPT_CONVERGED) return status;
    *hi = brentq(shifted, peak, Eout_last, &status);
    return status;
  }

  // Legendre moments over each outgoing group from the Lagrange-Gauss
  // quadrature (mus_grid, n_grid points; wgts [n_grid x (order + 1)]); out
  // holds (n_edges - 1) x (order + 1) values, zeroed by the caller; fmu
  // holds n_grid and grid order + 1 values of scratch space
  NDPP_HD void integrate_legendre(const double* Eouts, int n_edges, int order,
                                  const double* mus_grid, int n_grid,
                                  const double* wgts, double* out, double* fmu,
                                  double* grid) const {
    const int n = order + 1;
    for (int g = 0; g < n_edges - 1; ++g) {
      // Skip groups below the outgoing energy range; stop above it
      if (Eouts[g + 1] <= Eout_min) continue;
      if (Eouts[g] >= Eout_max) break;
      const double lo = dmax(Eout_min, Eouts[g]);
      const double hi = dmin(Eout_max, Eouts[g + 1]);
      const double dE = (hi - lo) / (static_cast<double>(N_EOUT) - 1.);
      double* row = out + g * n;
      for (int eo = 0; eo < N_EOUT; ++eo) {
        const double Eout = lo + static_cast<double>(eo) * dE;
        kernel.er_integral(mus_grid, n_grid, Eout, Ein, fmu);
        for (int l = 0; l < n; ++l) grid[l] = 0.;
        if (Ein == Eout) {
          for (int p = 0; p < n_grid; ++p) {
            if (mus_grid[p] < 0.) continue;
            for (int l = 0; l < n; ++l) {
              if (mus_grid[p] == 0.) {
                grid[l] += fmu[p] * wgts[p * n + l] * std::sqrt(2.);
              } else {
                grid[l] += fmu[p] * wgts[p * n + l] * 2. * std::sqrt(2.);
              }
            }
          }
        } else {
          for (int p = 0; p < n_grid; ++p) {
            for (int l = 0; l < n; ++l) grid[l] += fmu[p] * wgts[p * n + l];
          }
        }
        for (int l = 0; l < n; ++l) row[l] += simpson_weight(eo) * grid[l];
      }
      for (int l = 0; l < n; ++l) row[l] *= dE;
    }
  }

  // Integrals over each outgoing group and lab cosine bin; out holds
  // (n_edges - 1) x (n_mus - 1) values, zeroed by the caller; grid holds
  // n_mus - 1 values of scratch space. As in the Cython kernel, bins
  // entirely at negative cosines are not evaluated.
  NDPP_HD void integrate_histogram(const double* Eouts, int n_edges,
                                   const double* mus, int n_mus, double* out,
                                   double* grid) const {
    const int n = n_mus - 1;
    double mu[N_QUAD], fmu[N_QUAD];
    for (int l = 0; l < n; ++l) grid[l] = 0.;
    for (int g = 0; g < n_edges - 1; ++g) {
      if (Eouts[g + 1] <= Eout_min) continue;
      if (Eouts[g] >= Eout_max) break;
      const double lo = dmax(Eout_min, Eouts[g]);
      const double hi = dmin(Eout_max, Eouts[g + 1]);
      const double dE = (hi - lo) / (static_cast<double>(N_EOUT) - 1.);
      if (lo == Ein) {
        for (int l = 0; l < n; ++l) grid[l] = 0.;
      }
      double* row = out + g * n;
      for (int eo = 0; eo < N_EOUT; ++eo) {
        const double Eout = lo + static_cast<double>(eo) * dE;
        for (int l = 0; l < n; ++l) {
          if (mus[l + 1] <= 0.) continue;
          double value = 0.;
          const double dmu = mus[l + 1] - mus[l];
          for (int p = 0; p < N_QUAD; ++p) mu[p] = GL20_X[p] * dmu + mus[l];
          kernel.er_integral(mu, N_QUAD, Eout, Ein, fmu);
          if (Ein == Eout) {
            for (int p = 0; p < N_QUAD; ++p) {
              if (mu[p] == 0.) {
                value += GL20_W[p] * fmu[p] * std::sqrt(2.);
              } else {
                value += GL20_W[p] * fmu[p] * 2. * std::sqrt(2.);
              }
            }
          } else {
            for (int p = 0; p < N_QUAD; ++p) value += GL20_W[p] * fmu[p];
          }
          grid[l] = value * dmu;
        }
        for (int l = 0; l < n; ++l) row[l] += simpson_weight(eo) * grid[l];
      }
      for (int l = 0; l < n; ++l) row[l] *= dE;
    }
  }
};

}  // namespace ndpp
