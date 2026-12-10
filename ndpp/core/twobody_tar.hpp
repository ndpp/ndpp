// Two-body scattering from a target at rest.
//
// Elastic and discrete-level inelastic scattering determine the outgoing
// energy from the center-of-mass cosine w, so only the angular distribution
// is integrated. With R = A sqrt(1 + Q (A + 1) / (A Ein)), the lab cosine is
//   mu = (1 + R w) / sqrt(1 + R^2 + 2 R w)
// and the integrals over each outgoing group are taken over the range of w
// that maps into the group.
#pragma once

#include "common.hpp"
#include "interp.hpp"
#include "special.hpp"

namespace ndpp {

struct TwoBodyTAR {
  Tabular adist;
  double awr;
  double R;

  // Lab cosine of a center-of-mass cosine. The formula holds for every R:
  // for R < 1 (just above the threshold of a discrete level) the neutron
  // only goes forward, and the lab cosine falls from 1 at w = -1 to its
  // minimum sqrt(1 - R^2) at w = -R before rising back to 1 at w = 1.
  NDPP_HD double to_lab(double w) const
  {
    const double d = 1. + R * R + 2. * R * w;
    // With R = 1 and w = -1 the neutron stops: d = 0, and the lab cosine
    // sqrt((1 + w) / 2) tends to 0
    if (d <= 0.)
      return 0.;
    return dmax(-1., dmin(1., (1. + R * w) / std::sqrt(d)));
  }

  NDPP_HD double adist_eval(double w) const { return tabular_eval(adist, w); }

  // Range of center-of-mass cosines mapping into the group [Elo, Ehi]
  NDPP_HD void w_range(
    double Ein, double Elo, double Ehi, double* wlo, double* whi) const
  {
    const double Ein_1pR2 = Ein * (1. + R * R);
    const double onep_awr2 = (1. + awr) * (1. + awr);
    const double inv_2REin = 0.5 / (R * Ein);
    *wlo = (Elo * onep_awr2 - Ein_1pR2) * inv_2REin;
    *whi = (Ehi * onep_awr2 - Ein_1pR2) * inv_2REin;
  }

  // Legendre moments over each outgoing group; out holds
  // (n_edges - 1) x (order + 1) values, zeroed by the caller
  NDPP_HD void integrate_legendre(
    double Ein, const double* Eouts, int n_edges, int order, double* out) const
  {
    const int n = order + 1;
    for (int g = 0; g < n_edges - 1; ++g) {
      double wlo, whi;
      w_range(Ein, Eouts[g], Eouts[g + 1], &wlo, &whi);
      // Skip groups below the reachable energies; stop above them
      if (wlo < -1.) {
        wlo = -1.;
      } else if (wlo > 1.) {
        break;
      }
      if (whi < -1.) {
        continue;
      } else if (whi > 1.) {
        whi = 1.;
      }
      const double dmu = whi - wlo;
      for (int l = 0; l < n; ++l) {
        double value = 0.;
        for (int p = 0; p < N_QUAD; ++p) {
          const double u = GL20_X[p] * dmu + wlo;
          value += GL20_W[p] * (eval_legendre(l, to_lab(u)) * adist_eval(u));
        }
        out[g * n + l] = value * dmu;
      }
    }
  }

  // Lab cosine bin integrals over each outgoing group; out holds
  // (n_edges - 1) x (n_mus - 1) values, zeroed by the caller. points is
  // scratch space for max_points(n_mus) values.
  NDPP_HD static int max_points(int n_mus)
  {
    return 2 + N_SCAN * (n_mus > 2 ? n_mus - 2 : 0);
  }

  NDPP_HD void integrate_histogram(double Ein, const double* Eouts, int n_edges,
    const double* mus, int n_mus, double* out, double* points) const
  {
    for (int g = 0; g < n_edges - 1; ++g) {
      double wlo, whi;
      w_range(Ein, Eouts[g], Eouts[g + 1], &wlo, &whi);
      if (wlo < -1.) {
        wlo = -1.;
      } else if (wlo > 1.) {
        wlo = 1.;
      }
      if (whi < -1.) {
        whi = -1.;
      } else if (whi > 1.) {
        whi = 1.;
      }
      // Skip groups below the reachable energies; stop above them
      if (wlo == whi) {
        if (wlo == -1.) {
          continue;
        } else if (wlo == 1.) {
          break;
        }
      }
      bin_cm_range(wlo, whi, mus, n_mus, out + g * (n_mus - 1), points);
    }
  }

  // Number of sub-intervals scanned for lab cosine bin crossings
  static constexpr int N_SCAN = 64;

  // Add the integral of the angular distribution over center-of-mass cosines
  // in [wlo, whi] to the lab cosine bins. The range is split wherever the lab
  // cosine crosses a bin boundary (found by scanning and bisection, since the
  // mapping need not be monotonic), and each piece is integrated with
  // Gauss-Legendre quadrature into the bin holding its lab cosines.
  NDPP_HD void bin_cm_range(double wlo, double whi, const double* mus,
    int n_mus, double* row, double* points) const
  {
    if (whi <= wlo)
      return;
    int n_points = 0;
    points[n_points++] = wlo;
    points[n_points++] = whi;
    for (int k = 0; k < N_SCAN; ++k) {
      const double w0 = wlo + (whi - wlo) * k / N_SCAN;
      const double w1 = wlo + (whi - wlo) * (k + 1) / N_SCAN;
      for (int m = 1; m < n_mus - 1; ++m) {
        const double f0 = to_lab(w0) - mus[m];
        const double f1 = to_lab(w1) - mus[m];
        if (f0 == 0.) {
          points[n_points++] = w0;
        } else if (f0 * f1 < 0.) {
          double a = w0, c = w1;
          const double fa = f0;
          for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (a + c);
            if ((to_lab(mid) - mus[m]) * fa > 0.) {
              a = mid;
            } else {
              c = mid;
            }
          }
          points[n_points++] = 0.5 * (a + c);
        }
      }
    }
    // Insertion sort (the list is short and nearly sorted)
    for (int i = 1; i < n_points; ++i) {
      const double v = points[i];
      int j = i - 1;
      while (j >= 0 && points[j] > v) {
        points[j + 1] = points[j];
        --j;
      }
      points[j + 1] = v;
    }
    for (int k = 0; k < n_points - 1; ++k) {
      const double w0 = points[k];
      const double w1 = points[k + 1];
      const double h = w1 - w0;
      if (h <= 0.)
        continue;
      const double u = to_lab(0.5 * (w0 + w1));
      int b = 0;
      while (b < n_mus - 2 && u >= mus[b + 1])
        ++b;
      double value = 0.;
      for (int p = 0; p < N_QUAD; ++p) {
        value += GL20_W[p] * adist_eval(GL20_X[p] * h + w0);
      }
      row[b] += value * h;
    }
  }
};

} // namespace ndpp
