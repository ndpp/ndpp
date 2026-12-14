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
// Analytic spectra: a Maxwell, evaporation or Watt outgoing energy spectrum
// at one incoming energy (ENDF-6 File 5 laws 7, 9 and 11), on [0, Emax] with
// Emax = Ein - U. Their integrals from zero have closed forms, so the
// probability of each outgoing group is exact:
//
//   Maxwell      f(E') = sqrt(E') exp(-E'/theta)
//                F(E') = theta^1.5 [sqrt(pi)/2 erf(sqrt(y)) - sqrt(y) e^-y]
//   evaporation  f(E') = E' exp(-E'/theta)
//                F(E') = theta^2 [1 - e^-y (1 + y)]
//   Watt         f(E') = exp(-E'/a) sinh(sqrt(b E'))
//                F(E') = a/2 sqrt(pi a b / 4) e^(ab/4) [erf(sqrt(y) - c)
//                        + erf(sqrt(y) + c)] - a e^-y sinh(sqrt(b E'))
//
// with y = E'/theta (or E'/a) and c = sqrt(ab/4). For y < ANALYTIC_SMALL_Y
// the closed forms lose digits to cancellation (each is a difference of
// terms much larger than F), so F is integrated there with the 20-point
// Gauss-Legendre rule in t = sqrt(E'), on which 2 t f(t^2) is a smooth,
// nearly polynomial function: the rule is exact to round-off.

// Below this y, the spectra are integrated by quadrature instead of the
// closed forms
inline constexpr double ANALYTIC_SMALL_Y = 0.1;

struct AnalyticSpectrum {
  // The same values as AnalyticEnergy::Law
  enum Law : int { NONE = 0, MAXWELL = 1, EVAPORATION = 2, WATT = 3 };
  int law {NONE};
  double theta {0.}; // theta (Maxwell, evaporation) or a (Watt) [eV]
  double b {0.};     // b (Watt) [1/eV]
  double Emax {0.};  // top of the outgoing energy domain [eV]
  double total {0.}; // F(Emax), the normalization

  // Set the parameters at one incoming energy and the normalization
  NDPP_HD void set(int law_, double theta_, double b_, double Emax_)
  {
    law = law_;
    theta = theta_;
    b = b_;
    Emax = dmax(Emax_, 0.);
    total = integral(Emax);
  }

  // Unnormalized density f(E')
  NDPP_HD double shape(double E) const
  {
    if (law == MAXWELL)
      return std::sqrt(E) * std::exp(-E / theta);
    if (law == EVAPORATION)
      return E * std::exp(-E / theta);
    return std::exp(-E / theta) * std::sinh(std::sqrt(b * E));
  }

  // F(E'), the integral of f from 0 to min(E', Emax)
  NDPP_HD double integral(double E) const
  {
    E = dmin(E, Emax);
    if (!(E > 0.))
      return 0.;
    const double y = E / theta;
    if (y < ANALYTIC_SMALL_Y) {
      // F(E) = int_0^sqrt(E) 2 t f(t^2) dt
      const double h = std::sqrt(E);
      double sum = 0.;
      for (int q = 0; q < GL20_X_N; ++q) {
        const double t = GL20_X[q] * h;
        sum += GL20_W[q] * 2. * t * shape(t * t);
      }
      return sum * h;
    }
    if (law == MAXWELL) {
      const double r = std::sqrt(y);
      return std::pow(theta, 1.5) *
             (0.5 * std::sqrt(PI) * std::erf(r) - r * std::exp(-y));
    }
    if (law == EVAPORATION)
      return theta * theta * (1. - std::exp(-y) * (1. + y));
    const double r = std::sqrt(y);
    const double ab_4 = 0.25 * theta * b;
    const double c = std::sqrt(ab_4);
    return 0.5 * theta * std::sqrt(PI * ab_4) * std::exp(ab_4) *
             (std::erf(r - c) + std::erf(r + c)) -
           theta * std::exp(-y) * std::sinh(std::sqrt(b * E));
  }

  // Probability of an outgoing energy in [lo, hi]
  NDPP_HD double probability(double lo, double hi) const
  {
    if (!(total > 0.) || hi <= lo)
      return 0.;
    return (integral(hi) - integral(lo)) / total;
  }
};

// ---------------------------------------------------------------------------
// Uncorrelated: f(E', mu) = f(E') g(mu)

struct Uncorrelated {
  Tabular adist;
  Tabular edist;
  // Used instead of edist in the lab frame when its law is not NONE
  AnalyticSpectrum spectrum;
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
      const double e = spectrum.law != AnalyticSpectrum::NONE
                         ? spectrum.probability(lo, hi)
                         : tabular_integral(edist, lo, hi);
      for (int l = 0; l < n_angle; ++l)
        out[g * n_angle + l] = angle[l] * e;
    }
  }

  // Legendre moments of the angular distribution, integrated exactly on
  // each tabulated interval (tabular_cosine_moments)
  NDPP_HD void angle_moments(int n_moments, double* moments) const
  {
    tabular_cosine_moments(adist, n_moments, moments);
  }

  // Integrals of the angular distribution over each cosine bin
  NDPP_HD void angle_bins(const double* mus, int n_mus, double* bins) const
  {
    tabular_cosine_bins(adist, mus, n_mus, bins);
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

  // Outgoing energy within tabulated interval j above which the cosine
  // distribution of point j + 1 applies, as OpenMC samples correlated data:
  // with histogram data the distribution of point j applies on the whole
  // interval (the result is its upper end); otherwise, that of the point
  // nearer in the CDF (r - c_j < c_j+1 - r), so the result splits the
  // interval's probability in half
  NDPP_HD double adist_switch(std::size_t j) const
  {
    const double x0 = edist.x[j], x1 = edist.x[j + 1];
    const double h = x1 - x0;
    if (edist.interpolation == HISTOGRAM || h <= 0.)
      return x1;
    const double p0 = edist.p[j], p1 = edist.p[j + 1];
    if (edist.interpolation == LINLIN) {
      // Root t of p0 t + s t^2 / 2 = dc / 2, with dc the interval's
      // probability and s the slope, in a form free of cancellation
      const double dc = 0.5 * (p0 + p1) * h;
      const double slope = (p1 - p0) / h;
      const double denominator = std::sqrt(dmax(0., p0 * p0 + slope * dc)) + p0;
      if (!(dc > 0.) || !(denominator > 0.))
        return x0 + 0.5 * h;
      return dmin(x1, dmax(x0, x0 + dc / denominator));
    }
    // Other laws: bisection on the integral of the PDF
    const double half = 0.5 * edist_integral(j, x0, x1);
    if (!(half > 0.))
      return x0 + 0.5 * h;
    double a = x0, b = x1;
    for (int it = 0; it < 100 && b - a > 1e-15 * x1; ++it) {
      const double m = 0.5 * (a + b);
      if (edist_integral(j, x0, m) < half) {
        a = m;
      } else {
        b = m;
      }
    }
    return 0.5 * (a + b);
  }

  // Outgoing energy PDF at Eout and the index of the cosine distribution to
  // use there (adist_switch; the lower one if two consecutive outgoing
  // energies are equal)
  NDPP_HD std::size_t nearest_adist(double Eout, double* f_Eout) const
  {
    std::size_t i;
    *f_Eout = tabular_eval(
      edist.x, edist.p, edist.n - 1, edist.interpolation, Eout, &i);
    // At (or within round-off of) the top tabulated energy the search
    // returns the last index, which has no upper neighbor to compare to
    if (i >= edist.n - 1)
      return edist.n - 1;
    if (edist.x[i + 1] > edist.x[i] && Eout > adist_switch(i))
      i += 1;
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

  // The tabulated outgoing energies and the points between them where the
  // cosine distribution in use changes (adist_switch)
  NDPP_HD double next_break(double Eout) const
  {
    const std::size_t j = bisect(edist.x, Eout, 0, edist.n);
    if (j >= edist.n)
      return INFINITY;
    double next = edist.x[j];
    if (j > 0) {
      const double mid = adist_switch(j - 1);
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
  // distribution is that of its lower point up to adist_switch and of its
  // upper point above it, so integrating piece by piece is exact for
  // histogram and linear-linear outgoing energy data.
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
          const double mid = adist_switch(j);
          // Lower part: cosine distribution of point j
          if (a < mid) {
            const double w = edist_integral(j, a, dmin(b, mid));
            for (int m = 0; m < n_values; ++m) {
              row[m] += w * adist_values[j * n_values + m];
            }
          }
          // Upper part: cosine distribution of point j + 1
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

  // Cosine distribution i as a tabular density
  NDPP_HD Tabular adist(std::size_t i) const
  {
    return {adists_x + i * max_points, adists_p + i * max_points,
      static_cast<std::size_t>(adists_dim[i]), adists_interp[i]};
  }

  // Legendre moments of each cosine distribution into moments
  // [n_adists x n_moments]: sums over the points of discrete distributions,
  // exact integrals on each tabulated interval of continuous ones
  // (tabular_cosine_moments)
  NDPP_HD void adist_moments(int n_moments, double* moments) const
  {
    for (std::size_t i = 0; i < n_adists; ++i) {
      double* row = moments + i * n_moments;
      if (adists_type[i] == ADIST_DISCRETE) {
        for (int l = 0; l < n_moments; ++l)
          row[l] = 0.;
        for (int k = 0; k < adists_dim[i]; ++k) {
          const double x = adists_x[i * max_points + k];
          const double p = adists_p[i * max_points + k];
          for (int l = 0; l < n_moments; ++l)
            row[l] += p * eval_legendre(l, x);
        }
      } else if (adists_type[i] == ADIST_UNIFORM) {
        for (int l = 0; l < n_moments; ++l)
          row[l] = l == 0 ? 1. : 0.;
      } else {
        tabular_cosine_moments(adist(i), n_moments, row);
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
      if (adists_type[i] == ADIST_DISCRETE) {
        for (int l = 0; l < n_bins; ++l)
          row[l] = 0.;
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
      } else if (adists_type[i] == ADIST_UNIFORM) {
        for (int l = 0; l < n_bins; ++l)
          row[l] = 0.5 * (mus[l + 1] - mus[l]);
      } else {
        tabular_cosine_bins(adist(i), mus, n_mus, row);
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
