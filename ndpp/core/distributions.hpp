// Continuous energy-angle distributions at one incoming energy: Kalbach-Mann
// (ENDF law 44), uncorrelated, correlated tabular (law 61), and N-body phase
// space (law 6). Each provides its joint density in the frame of its data,
// with its breakpoints, for the center-of-mass integration of
// energyangle.hpp (see there for the interface), and lab-frame integration
// routines where the data can be given in the lab.
#pragma once

#include "common.hpp"
#include "interp.hpp"
#include "special.hpp"

namespace ndpp {

// ---------------------------------------------------------------------------
// Kalbach-Mann:
//   f(E', mu) = f(E') a / (2 sinh a) [cosh(a mu) + r sinh(a mu)]
// with the slope a and precompound fraction r tabulated on one outgoing
// energy grid. Kalbach-Mann data is always in the center-of-mass frame.

struct KalbachMann {
  Tabular edist;
  Tabulated1D slope;
  const double* precompound; // on slope.x
  double Eout_min;
  double Eout_max;

  // State at one outgoing energy: the outgoing energy PDF f, the slope a,
  // the precompound fraction r, and the normalization a / (2 sinh a)
  struct Point {
    double f;
    double a;
    double r;
    double norm;
  };

  NDPP_HD Point at_eout(double Eout) const
  {
    std::size_t idx;
    int law;
    Point p;
    p.f = tabular_eval(edist, Eout);
    p.a = tabulated1d_eval(slope, Eout, &idx, &law);
    // The precompound factor is tabulated on the slope's grid, so reuse the
    // interval found above. At the top point or on a zero-width interval
    // there is nothing to interpolate between: take the tabulated value.
    if (idx + 1 >= slope.n || slope.x[idx + 1] <= slope.x[idx]) {
      p.r = precompound[idx];
    } else {
      p.r = interpolate(Eout, slope.x[idx], slope.x[idx + 1], precompound[idx],
        precompound[idx + 1], law);
    }
    // A zero slope is the isotropic limit
    p.norm = p.a == 0. ? 0.5 : 0.5 * p.a / std::sinh(p.a);
    return p;
  }

  NDPP_HD double density(const Point& p, double mu) const
  {
    return p.f * p.norm * (std::cosh(p.a * mu) + p.r * std::sinh(p.a * mu));
  }

  // The cosine distribution is analytic
  NDPP_HD int cosine_points(const Point& /*p*/, const double** xs) const
  {
    *xs = nullptr;
    return 0;
  }

  // The outgoing energy PDF and the slope and precompound fraction are
  // tabulated on their own grids
  NDPP_HD double next_break(double Eout) const
  {
    return dmin(
      next_point(edist.x, edist.n, Eout), next_point(slope.x, slope.n, Eout));
  }
};

// ---------------------------------------------------------------------------
// Uncorrelated: f(E', mu) = f(E') g(mu)

struct Uncorrelated {
  Tabular adist;
  Tabular edist;
  double Eout_min;
  double Eout_max;

  NDPP_HD double adist_eval(double mu) const { return tabular_eval(adist, mu); }

  // State at one outgoing energy: the outgoing energy PDF
  struct Point {
    double f;
  };

  NDPP_HD Point at_eout(double Eout) const
  {
    return {tabular_eval(edist, Eout)};
  }

  NDPP_HD double density(const Point& p, double mu) const
  {
    return p.f * adist_eval(mu);
  }

  NDPP_HD int cosine_points(const Point& /*p*/, const double** xs) const
  {
    *xs = adist.x;
    return static_cast<int>(adist.n);
  }

  NDPP_HD double next_break(double Eout) const
  {
    return next_point(edist.x, edist.n, Eout);
  }

  // Lab frame: the integral separates into an angular and an energy part.
  // angle holds the angular integrals (Legendre moments or bin integrals),
  // n_angle of them; out holds (n_edges - 1) x n_angle values
  NDPP_HD void integrate_lab(const double* Eouts, int n_edges,
    const double* angle, int n_angle, double* out) const
  {
    for (int g = 0; g < n_edges - 1; ++g) {
      double lo = Eouts[g];
      double hi = Eouts[g + 1];
      // Skip groups below the possible outgoing energies; stop above them
      if (hi < Eout_min)
        continue;
      if (lo > Eout_max)
        break;
      lo = dmax(Eout_min, lo);
      hi = dmin(Eout_max, hi);
      const double e = tabular_integral(edist, lo, hi);
      for (int l = 0; l < n_angle; ++l)
        out[g * n_angle + l] = angle[l] * e;
    }
  }

  // Legendre moments of the angular distribution from the Lagrange-Gauss
  // quadrature: values at mus_grid (n_grid points) times wgts
  // [n_grid x n_moments]
  NDPP_HD void angle_moments(const double* mus_grid, int n_grid,
    const double* wgts, int n_moments, double* moments) const
  {
    for (int l = 0; l < n_moments; ++l)
      moments[l] = 0.;
    for (int p = 0; p < n_grid; ++p) {
      const double value = adist_eval(mus_grid[p]);
      for (int l = 0; l < n_moments; ++l) {
        moments[l] += value * wgts[p * n_moments + l];
      }
    }
  }

  // Integrals of the angular distribution over each cosine bin
  NDPP_HD void angle_bins(const double* mus, int n_mus, double* bins) const
  {
    for (int l = 0; l < n_mus - 1; ++l) {
      double value = 0.;
      const double dmu = mus[l + 1] - mus[l];
      for (int p = 0; p < N_QUAD; ++p) {
        value += GL20_W[p] * adist_eval(GL20_X[p] * dmu + mus[l]);
      }
      bins[l] = value * dmu;
    }
  }
};

// ---------------------------------------------------------------------------
// Correlated tabular data: each tabulated outgoing energy has its own cosine
// distribution; as in OpenMC, that of the nearest tabulated outgoing energy
// is used. The cosine distributions are stored in the rows of n_adists x
// max_points arrays.

struct Correlated {
  Tabular edist;
  std::size_t n_adists;
  std::size_t max_points;
  const double* adists_x;
  const double* adists_p;
  const int* adists_type;
  const int* adists_interp;
  const int* adists_dim;
  double Eout_min;
  double Eout_max;

  // Outgoing energy PDF at Eout and the index of the cosine distribution to
  // use there (that of the nearest tabulated outgoing energy; the lower one
  // if two consecutive outgoing energies are equal)
  NDPP_HD std::size_t nearest_adist(double Eout, double* f_Eout) const
  {
    std::size_t i;
    *f_Eout = tabular_eval(
      edist.x, edist.p, edist.n - 1, edist.interpolation, Eout, &i);
    // At (or within round-off of) the top tabulated energy the search
    // returns the last index, which has no upper neighbor to compare to
    if (i >= edist.n - 1)
      return edist.n - 1;
    double interpolant = edist.x[i + 1] - edist.x[i];
    if (interpolant > 0.) {
      interpolant = (Eout - edist.x[i]) / interpolant;
      if (interpolant > 0.5)
        i += 1;
    }
    return i;
  }

  // Density of continuous cosine distribution i at mu; discrete ones have
  // no density (the integration routines treat them separately)
  NDPP_HD double adist_eval(std::size_t i, double mu) const
  {
    if (adists_type[i] == ADIST_TABULAR) {
      return tabular_eval(adists_x + i * max_points, adists_p + i * max_points,
        adists_dim[i] - 1, adists_interp[i], mu);
    } else if (adists_type[i] == ADIST_UNIFORM) {
      return 0.5;
    }
    return 0.;
  }

  // State at one outgoing energy: the outgoing energy PDF and the cosine
  // distribution in use
  struct Point {
    double f;
    std::size_t i;
  };

  NDPP_HD Point at_eout(double Eout) const
  {
    Point p;
    p.i = nearest_adist(Eout, &p.f);
    return p;
  }

  NDPP_HD double density(const Point& p, double mu) const
  {
    return p.f * adist_eval(p.i, mu);
  }

  NDPP_HD int cosine_points(const Point& p, const double** xs) const
  {
    if (adists_type[p.i] != ADIST_TABULAR) {
      *xs = nullptr;
      return 0;
    }
    *xs = adists_x + p.i * max_points;
    return adists_dim[p.i];
  }

  // The tabulated outgoing energies and the midpoints between them, where
  // the nearest cosine distribution changes
  NDPP_HD double next_break(double Eout) const
  {
    const std::size_t j = bisect(edist.x, Eout, 0, edist.n);
    if (j >= edist.n)
      return INFINITY;
    double next = edist.x[j];
    if (j > 0) {
      const double mid = 0.5 * (edist.x[j - 1] + edist.x[j]);
      if (mid > Eout)
        next = dmin(next, mid);
    }
    return next;
  }

  // Integral of the outgoing energy PDF over [a, b] within tabulated
  // interval j: exact for histogram and linear-linear data, Gauss-Legendre
  // quadrature for the (smooth) logarithmic laws
  NDPP_HD double edist_integral(std::size_t j, double a, double b) const
  {
    const double xi = edist.x[j], xi1 = edist.x[j + 1];
    const double pi = edist.p[j], pi1 = edist.p[j + 1];
    const double h = b - a;
    if (edist.interpolation == HISTOGRAM) {
      return pi * h;
    } else if (edist.interpolation == LINLIN) {
      // Trapezoid rule on the linear segment is exact
      return 0.5 * h *
             (pi + (a - xi) / (xi1 - xi) * (pi1 - pi) + pi +
               (b - xi) / (xi1 - xi) * (pi1 - pi));
    }
    double value = 0.;
    for (int q = 0; q < N_QUAD; ++q) {
      value += GL20_W[q] * interpolate(a + GL20_X[q] * h, xi, xi1, pi, pi1,
                             edist.interpolation);
    }
    return value * h;
  }

  // Integrate the outgoing energy PDF times each cosine distribution's values
  // (Legendre moments or bin probabilities, n_values per distribution, in
  // adist_values [n_adists x n_values]) over each outgoing group, adding to
  // out [(n_edges - 1) x n_values]. On each tabulated interval the cosine
  // distribution is that of its lower point up to the interval's midpoint
  // and of its upper point above it, so integrating piece by piece is exact
  // for histogram and linear-linear outgoing energy data.
  NDPP_HD void integrate_pieces(const double* Eouts, int n_edges,
    const double* adist_values, int n_values, double* out) const
  {
    const std::size_t n = edist.n;
    for (int g = 0; g < n_edges - 1; ++g) {
      const double lo = dmax(Eouts[g], Eout_min);
      const double hi = dmin(Eouts[g + 1], Eout_max);
      if (hi <= lo)
        continue;
      double* row = out + g * n_values;

      // First tabulated interval that overlaps the group
      std::size_t j = bisect(edist.x, lo, 0, n);
      j = j > 0 ? j - 1 : 0;
      while (j < n - 1 && edist.x[j] < hi) {
        const double a = dmax(edist.x[j], lo);
        const double b = dmin(edist.x[j + 1], hi);
        if (b > a) {
          const double mid = 0.5 * (edist.x[j] + edist.x[j + 1]);
          // Lower half: cosine distribution of point j
          if (a < mid) {
            const double w = edist_integral(j, a, dmin(b, mid));
            for (int m = 0; m < n_values; ++m) {
              row[m] += w * adist_values[j * n_values + m];
            }
          }
          // Upper half: cosine distribution of point j + 1
          if (b > mid) {
            const double w = edist_integral(j, dmax(a, mid), b);
            for (int m = 0; m < n_values; ++m) {
              row[m] += w * adist_values[(j + 1) * n_values + m];
            }
          }
        }
        j += 1;
      }
    }
  }

  // Legendre moments of each cosine distribution into moments
  // [n_adists x n_moments]: sums over the points of discrete distributions,
  // the Lagrange-Gauss quadrature (mus_grid, wgts) for continuous ones
  NDPP_HD void adist_moments(const double* mus_grid, int n_grid,
    const double* wgts, int n_moments, double* moments) const
  {
    for (std::size_t i = 0; i < n_adists; ++i) {
      double* row = moments + i * n_moments;
      for (int l = 0; l < n_moments; ++l)
        row[l] = 0.;
      if (adists_type[i] == ADIST_DISCRETE) {
        for (int k = 0; k < adists_dim[i]; ++k) {
          const double x = adists_x[i * max_points + k];
          const double p = adists_p[i * max_points + k];
          for (int l = 0; l < n_moments; ++l)
            row[l] += p * eval_legendre(l, x);
        }
      } else {
        for (int q = 0; q < n_grid; ++q) {
          const double value = adist_eval(i, mus_grid[q]);
          for (int l = 0; l < n_moments; ++l) {
            row[l] += value * wgts[q * n_moments + l];
          }
        }
      }
    }
  }

  // Probability of each cosine bin (n_mus - 1 of them) for each cosine
  // distribution into bins [n_adists x (n_mus - 1)]
  NDPP_HD void adist_bins(const double* mus, int n_mus, double* bins) const
  {
    const int n_bins = n_mus - 1;
    for (std::size_t i = 0; i < n_adists; ++i) {
      double* row = bins + i * n_bins;
      for (int l = 0; l < n_bins; ++l)
        row[l] = 0.;
      if (adists_type[i] == ADIST_DISCRETE) {
        // Put each discrete cosine's probability in its bin; a cosine on the
        // upper boundary goes in the last bin
        for (int k = 0; k < adists_dim[i]; ++k) {
          const double mu_k = adists_x[i * max_points + k];
          if (mu_k < mus[0] || mu_k > mus[n_bins])
            continue;
          int l = static_cast<int>(bisect(mus, mu_k, 0, n_mus)) - 1;
          if (l > n_bins - 1)
            l = n_bins - 1;
          row[l] += adists_p[i * max_points + k];
        }
      } else {
        for (int l = 0; l < n_bins; ++l) {
          double value = 0.;
          const double dmu = mus[l + 1] - mus[l];
          for (int p = 0; p < N_QUAD; ++p) {
            value += GL20_W[p] * adist_eval(i, GL20_X[p] * dmu + mus[l]);
          }
          row[l] = value * dmu;
        }
      }
    }
  }
};

// ---------------------------------------------------------------------------
// N-body phase space: the CM outgoing energy PDF of one of n particles is
//   f(E') = C sqrt(E') (Emax - E')^(3n/2 - 4)
// isotropic in the CM frame

struct NBody {
  double Emax;
  double Estar;
  double C;
  double exponent;
  double Eout_min;
  double Eout_max;

  // State at one outgoing energy: the density, isotropic in the CM frame
  struct Point {
    double f;
  };

  NDPP_HD Point at_eout(double Eout) const
  {
    if (Eout <= 0. || Eout >= Emax)
      return {0.};
    return {C * std::sqrt(Eout) * std::pow(Emax - Eout, exponent)};
  }

  NDPP_HD double density(const Point& p, double /*mu*/) const { return p.f; }

  NDPP_HD int cosine_points(const Point& /*p*/, const double** xs) const
  {
    *xs = nullptr;
    return 0;
  }

  NDPP_HD double next_break(double /*Eout*/) const { return INFINITY; }

  NDPP_HD double mu_min(double Eout) const
  {
    // The minimum lab cosine makes the inner brackets of the lab PDF zero
    double value = (Emax - Estar - Eout) / (2. * std::sqrt(Estar * Eout));
    if (value < -1.) {
      value = -1.;
    } else if (value > 1.) {
      value = 1.;
    }
    return value;
  }

  // Lab-frame density at (mu, Eout); zero where the corresponding CM energy
  // exceeds Emax
  NDPP_HD double lab_density(double mu, double Eout) const
  {
    const double base =
      Emax - (Estar + Eout - 2. * mu * std::sqrt(Estar * Eout));
    if (base <= 0.)
      return 0.;
    return C * std::sqrt(Eout) * std::pow(base, exponent);
  }

  // Exact integrals of the lab density over each cosine bin at Eout
  NDPP_HD void lab_bins(
    double Eout, const double* mus, int n_mus, double* integral) const
  {
    const double a = C * std::sqrt(Eout);
    const double b = Estar + Eout;
    const double d = 2. * std::sqrt(Estar * Eout);
    const double exp_p1 = exponent + 1.;
    const double mu_lo_min = mu_min(Eout);
    for (int i = 0; i < n_mus - 1; ++i) {
      double mu_lo = mus[i];
      if (mu_lo < mu_lo_min)
        mu_lo = mu_lo_min;
      const double mu_hi = mus[i + 1];
      if (mu_lo > mu_hi) {
        integral[i] = 0.;
        continue;
      }
      // The bases are non-negative for mu >= mu_min up to round-off
      integral[i] = a / (d * exponent + d) *
                    (std::pow(dmax(Emax - b + d * mu_hi, 0.), exp_p1) -
                      std::pow(dmax(Emax - b + d * mu_lo, 0.), exp_p1));
    }
  }

  // Lab-frame integration over each outgoing group with the composite
  // Simpson's 3/8 rule; with Legendre moments (n_mus == 0, n_values
  // moments) or cosine bins (n_values = n_mus - 1). grid holds n_values
  // values of scratch space.
  NDPP_HD void integrate_lab(const double* Eouts, int n_edges,
    const double* mus, int n_mus, int n_values, double* out, double* grid) const
  {
    double fmu[N_QUAD];
    for (int g = 0; g < n_edges - 1; ++g) {
      const double lo = Eouts[g];
      double hi = Eouts[g + 1];
      // Above the maximum energy we are done
      if (lo > Eout_max)
        break;
      hi = dmin(Eout_max, hi);
      const double dE = (hi - lo) / (static_cast<double>(N_EOUT) - 1.);
      double* row = out + g * n_values;
      for (int eo = 0; eo < N_EOUT; ++eo) {
        const double Eout = lo + static_cast<double>(eo) * dE;
        double mu_l_min = mu_min(Eout);
        if (mu_l_min < -1.) {
          mu_l_min = -1.;
        } else if (mu_l_min > 1.) {
          break;
        }
        if (n_mus == 0) {
          const double dmu = 1. - mu_l_min;
          for (int p = 0; p < N_QUAD; ++p) {
            const double u = GL20_X[p] * dmu + mu_l_min;
            fmu[p] = GL20_W[p] * lab_density(u, Eout);
          }
          for (int l = 0; l < n_values; ++l) {
            grid[l] = 0.;
            for (int p = 0; p < N_QUAD; ++p) {
              const double u = GL20_X[p] * dmu + mu_l_min;
              grid[l] += fmu[p] * eval_legendre(l, u);
            }
            grid[l] *= dmu;
          }
        } else {
          lab_bins(Eout, mus, n_mus, grid);
        }
        for (int l = 0; l < n_values; ++l)
          row[l] += simpson_weight(eo) * grid[l];
      }
      for (int l = 0; l < n_values; ++l)
        row[l] *= dE;
    }
  }
};

} // namespace ndpp
