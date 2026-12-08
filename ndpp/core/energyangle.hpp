// Integration of center-of-mass (CM) frame energy-angle distributions over
// lab-frame outgoing energy groups and cosines, common to the Kalbach-Mann,
// correlated, uncorrelated, and N-body distributions.
//
// For a CM-frame density f(E', mu'), the lab-frame density is
//
//   f_L(E, mu) = f(E', mu') J,  E' = E (1 + c^2 - 2 c mu),
//   mu' = J (mu - c),  J = (1 + c^2 - 2 c mu)^(-1/2)
//
// with c = sqrt(Ein / E) / (A + 1). Only lab cosines that map to CM energies
// in [Eout_min, Eout_max] contribute.
//
// A distribution type D provides the members Eout_min and Eout_max and
//   double eval(double mu, double Eout) const
// the joint density in its frame. The routines are templates on D (rather
// than virtual functions) so that they can run on GPUs.
#pragma once

#include "common.hpp"
#include "special.hpp"

namespace ndpp {

// CM-frame density at the CM point of a lab cosine and outgoing energy,
// without the Jacobian
template <class D>
NDPP_HD inline double eval_cm(const D& d, double mu_l, double Eo_l, double c,
                              double J) {
  const double Eo_cm = Eo_l / (J * J);
  const double mu_cm = J * (mu_l - c);
  return d.eval(mu_cm, Eo_cm);
}

// Lab cosines that map to valid CM outgoing energies at a lab energy; sets c
// and the range and returns whether it is non-empty
template <class D>
NDPP_HD inline bool lab_mu_range(const D& d, double Ein, double Eout,
                                 double inv_awrp1, double* c, double* mu_lo,
                                 double* mu_hi) {
  if (Eout <= 0.) return false;
  *c = inv_awrp1 * std::sqrt(Ein / Eout);
  // E' = E (1 + c^2 - 2 c mu) decreases with mu, so the largest CM energy
  // gives the lowest lab cosine and vice versa
  *mu_lo = dmax(-1., (1. + *c * *c - d.Eout_max / Eout) / (2. * *c));
  *mu_hi = dmin(1., (1. + *c * *c - d.Eout_min / Eout) / (2. * *c));
  return *mu_lo < *mu_hi;
}

// Legendre moments 0..n_moments-1 of the lab-frame density at one lab
// outgoing energy; fmu is scratch space of N_QUAD values
template <class D>
NDPP_HD inline void lab_legendre_moments(const D& d, double Ein, double Eout,
                                         double inv_awrp1, int n_moments,
                                         double* y, double* fmu) {
  double c, mu_lo, mu_hi;
  for (int l = 0; l < n_moments; ++l) y[l] = 0.;
  if (!lab_mu_range(d, Ein, Eout, inv_awrp1, &c, &mu_lo, &mu_hi)) return;

  const double dmu = mu_hi - mu_lo;
  for (int p = 0; p < N_QUAD; ++p) {
    const double u = GL20_X[p] * dmu + mu_lo;
    const double J = 1. / std::sqrt(1. + c * c - 2. * c * u);
    fmu[p] = GL20_W[p] * eval_cm(d, u, Eout, c, J) * J;
  }
  for (int l = 0; l < n_moments; ++l) {
    for (int p = 0; p < N_QUAD; ++p) {
      const double u = GL20_X[p] * dmu + mu_lo;
      y[l] += fmu[p] * eval_legendre(l, u);
    }
    y[l] *= dmu;
  }
}

// Integrals of the lab-frame density over each lab cosine bin (n_mus - 1 of
// them) at one lab outgoing energy
template <class D>
NDPP_HD inline void lab_histogram_bins(const D& d, double Ein, double Eout,
                                       double inv_awrp1, const double* mus,
                                       int n_mus, double* y) {
  double c, mu_lo, mu_hi;
  for (int l = 0; l < n_mus - 1; ++l) y[l] = 0.;
  if (!lab_mu_range(d, Ein, Eout, inv_awrp1, &c, &mu_lo, &mu_hi)) return;

  for (int l = 0; l < n_mus - 1; ++l) {
    const double lo = dmax(mus[l], mu_lo);
    const double hi = dmin(mus[l + 1], mu_hi);
    if (hi <= lo) continue;
    const double dmu = hi - lo;
    double value = 0.;
    for (int p = 0; p < N_QUAD; ++p) {
      const double u = GL20_X[p] * dmu + lo;
      const double J = 1. / std::sqrt(1. + c * c - 2. * c * u);
      value += GL20_W[p] * eval_cm(d, u, Eout, c, J) * J;
    }
    y[l] = value * dmu;
  }
}

// Range of lab-frame outgoing energies, limited to the group structure
template <class D>
NDPP_HD inline bool lab_energy_range(const D& d, double Ein, double awr,
                                     const double* Eouts, int n_edges,
                                     double* lo, double* hi) {
  const double inv_awrp1 = 1. / (awr + 1.);
  const double s_lo = std::sqrt(d.Eout_min / Ein) - inv_awrp1;
  const double s_hi = std::sqrt(d.Eout_max / Ein) + inv_awrp1;
  *lo = Ein * (s_lo * s_lo);
  *hi = Ein * (s_hi * s_hi);
  // When Eout_min is below the CM-frame energy of the lab-frame rest point,
  // a lab energy of zero is reachable
  if (std::sqrt(d.Eout_min / Ein) < inv_awrp1 &&
      std::sqrt(d.Eout_max / Ein) >= inv_awrp1) {
    *lo = 0.;
  }
  *lo = dmax(Eouts[0], *lo);
  *hi = dmin(Eouts[n_edges - 1], *hi);
  return *lo < *hi;
}

// Integrate a CM-frame distribution over each lab outgoing group, expanding
// the lab angular dependence in Legendre polynomials. out holds
// (n_edges - 1) x (order + 1) values, zeroed by the caller. Within each group
// the outgoing energy integral uses the composite Simpson's 3/8 rule on
// N_EOUT points. y holds order + 1 values of scratch space.
template <class D>
NDPP_HD inline void integrate_cm_legendre(const D& d, double Ein,
                                          const double* Eouts, int n_edges,
                                          double awr, int order, double* out,
                                          double* y) {
  const int n = order + 1;
  const double inv_awrp1 = 1. / (awr + 1.);
  double fmu[N_QUAD];
  double El_min, El_max;
  if (!lab_energy_range(d, Ein, awr, Eouts, n_edges, &El_min, &El_max)) return;

  for (int g = 0; g < n_edges - 1; ++g) {
    const double lo = dmax(Eouts[g], El_min);
    const double hi = dmin(Eouts[g + 1], El_max);
    if (hi <= lo) continue;
    const double dE = (hi - lo) / (static_cast<double>(N_EOUT) - 1.);
    double* row = out + g * n;
    for (int eo = 0; eo < N_EOUT; ++eo) {
      const double Eout = eo == N_EOUT - 1 ? hi : lo + eo * dE;
      lab_legendre_moments(d, Ein, Eout, inv_awrp1, n, y, fmu);
      for (int l = 0; l < n; ++l) row[l] += simpson_weight(eo) * y[l];
    }
    for (int l = 0; l < n; ++l) row[l] *= dE;
  }
}

// As integrate_cm_legendre, but over lab cosine bins: out holds
// (n_edges - 1) x (n_mus - 1) values and y n_mus - 1 values of scratch space
template <class D>
NDPP_HD inline void integrate_cm_histogram(const D& d, double Ein,
                                           const double* Eouts, int n_edges,
                                           double awr, const double* mus,
                                           int n_mus, double* out, double* y) {
  const int n = n_mus - 1;
  const double inv_awrp1 = 1. / (awr + 1.);
  double El_min, El_max;
  if (!lab_energy_range(d, Ein, awr, Eouts, n_edges, &El_min, &El_max)) return;

  for (int g = 0; g < n_edges - 1; ++g) {
    const double lo = dmax(Eouts[g], El_min);
    const double hi = dmin(Eouts[g + 1], El_max);
    if (hi <= lo) continue;
    const double dE = (hi - lo) / (static_cast<double>(N_EOUT) - 1.);
    double* row = out + g * n;
    for (int eo = 0; eo < N_EOUT; ++eo) {
      const double Eout = eo == N_EOUT - 1 ? hi : lo + eo * dE;
      lab_histogram_bins(d, Ein, Eout, inv_awrp1, mus, n_mus, y);
      for (int l = 0; l < n; ++l) row[l] += simpson_weight(eo) * y[l];
    }
    for (int l = 0; l < n; ++l) row[l] *= dE;
  }
}

}  // namespace ndpp
