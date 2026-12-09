// Integration of center-of-mass (CM) frame energy-angle distributions over
// lab-frame outgoing energy groups and cosines, common to the Kalbach-Mann,
// correlated, uncorrelated, and N-body distributions.
//
// The integral is done in the CM outgoing energy E' and cosine w, where the
// distribution is given. With a = sqrt(Ein) / (A + 1) and t = sqrt(E'), the
// lab outgoing energy and cosine are
//
//   E = t^2 + a^2 + 2 a t w,   mu = (t w + a) / sqrt(E)
//
// and the lab density times dE dmu is the CM density times dE' dw, so no
// Jacobian is needed. E is linear in w, so the range of w that lands in each
// lab group is known exactly at every E'.
//
// The inner integral over w is split at the tabulated CM cosines and, for
// lab cosine bins, at the w where the lab cosine crosses a bin boundary, so
// that each piece is smooth and a Gauss-Legendre rule on it converges
// quickly. Near E = 0 (t close to a) the lab cosine changes rapidly with w;
// there the pieces are also split so their lab energies grow geometrically.
//
// The outer integral is over theta, with E' = Eout_max sin^2(theta), on
// panels whose ends are the points where the w integral is not smooth in E':
//
//  - the distribution's own breakpoints: its tabulated outgoing energies
//    and, for correlated data, the points where the nearest cosine table
//    changes (D::next_break);
//  - the E' at which a group boundary is first or last reached, at w = -1
//    or +1: t = |sqrt(E_g) - a| and t = sqrt(E_g) + a;
//  - the E' at which two of the curves that split the w integral meet (a
//    group boundary or a lab cosine bin boundary, whose w change with E',
//    and a tabulated CM cosine; or a group boundary and a bin boundary),
//    where the integral over a piece of w has a kink;
//  - for lab cosine bins, the E' at which the minimum lab cosine (for
//    t < a) reaches a bin boundary, above which the bin integrals go like
//    sqrt(E' - E_c): the panels near one use the variable
//    sqrt(theta - theta_c), in which they are smooth.
//
// The variable theta makes sqrt(E') = sqrt(Eout_max) sin(theta) and
// sqrt(Eout_max - E') = sqrt(Eout_max) cos(theta) smooth, which removes the
// square root behavior of the N-body phase space at E' = 0 and of the
// 3-body phase space at Eout_max; it is harmless for densities that are
// smooth there.
//
// A distribution type D provides the members Eout_min and Eout_max and
//
//   struct Point;                 // its state at one outgoing energy, with
//                                 // the outgoing energy PDF as member f
//   Point at_eout(double Eout) const;
//   double density(const Point& p, double mu) const;   // f(E', mu)
//   int cosine_points(const Point& p, const double** xs) const;
//   double next_break(double Eout) const;
//
// cosine_points gives the ascending tabulated CM cosines (none for an
// analytic cosine distribution) and next_break the smallest breakpoint above
// Eout (infinity if none). The angular representation is a Score type
// (LegendreScore or HistogramScore) with the breakpoints it adds. The
// routines are templates on D and Score (rather than virtual functions) so
// that they can run on GPUs; they use no heap memory.
#pragma once

#include "common.hpp"
#include "interp.hpp"
#include "special.hpp"

namespace ndpp {

// Legendre moments of the lab cosine: n_values() = order + 1
struct LegendreScore {
  int n;

  NDPP_HD int n_values() const { return n; }

  // The moments are smooth in the lab cosine, so they add no breakpoints in
  // w (boundaries) or E' (next_break, next_cosine_break, sqrt_point); see
  // HistogramScore for what these give
  NDPP_HD int boundaries(double /*t*/, double /*a*/, double* /*ws*/) const
  {
    return 0;
  }

  NDPP_HD double next_break(
    const double* /*Eouts*/, int /*n_edges*/, double /*a*/, double /*E0*/) const
  {
    return INFINITY;
  }

  NDPP_HD double next_cosine_break(
    double /*x*/, double /*a*/, double /*E0*/, double E1) const
  {
    return E1;
  }

  NDPP_HD double sqrt_point(double /*a*/, double /*E0*/) const { return -1.; }

  NDPP_HD void add(double mu, double f, double* row) const
  {
    add_legendre_moments(n, mu, f, row);
  }
};

// Integrals over lab cosine bins: n_values() = n_mus - 1, at most
// MAX_ANGULAR
struct HistogramScore {
  const double* mus;
  int n_mus;

  // Space for the w of the bin boundaries: two per boundary
  static constexpr int MAX_BOUNDARIES = 2 * (MAX_ANGULAR + 1);

  NDPP_HD int n_values() const { return n_mus - 1; }

  // The CM cosines w in (-1, 1), ascending, where the lab cosine equals a
  // bin boundary m. From mu = (t w + a) / sqrt(E),
  //   t^2 w^2 + 2 a t (1 - m^2) w + a^2 - m^2 (t^2 + a^2) = 0,
  // whose roots are w = (-a (1 - m^2) +- m sqrt(t^2 - a^2 (1 - m^2))) / t;
  // a root is a crossing of m (and not of -m) where t w + a has the sign
  // of m. Two roots of one boundary occur when t < a, where the lab cosine
  // has a minimum at w = -t / a.
  NDPP_HD int boundaries(double t, double a, double* ws) const
  {
    int n = 0;
    for (int i = 0; i < n_mus; ++i) {
      const double m = mus[i];
      if (m <= -1. || m >= 1.)
        continue;
      const double q = 1. - m * m;
      const double disc = t * t - a * a * q;
      if (disc < 0.)
        continue;
      const double root = m * std::sqrt(disc);
      for (int sign = -1; sign <= 1; sign += 2) {
        const double w = (-a * q + sign * root) / t;
        if (w <= -1. || w >= 1. || (t * w + a) * m < 0.)
          continue;
        // Insert in order, skipping a repeated root
        int j = n;
        while (j > 0 && ws[j - 1] > w) {
          ws[j] = ws[j - 1];
          --j;
        }
        if (j > 0 && ws[j - 1] == w) {
          for (int k = j; k < n; ++k)
            ws[k] = ws[k + 1];
          continue;
        }
        ws[j] = w;
        ++n;
      }
    }
    return n;
  }

  // Smallest E' above E0 at which a group boundary E_g is reached at a bin
  // boundary m (the CM velocity is the lab one less the center of mass
  // velocity, so E' = E_g + a^2 - 2 a sqrt(E_g) m), or at which the minimum
  // lab cosine reaches a bin boundary m > 0 (see sqrt_start)
  NDPP_HD double next_break(
    const double* Eouts, int n_edges, double a, double E0) const
  {
    double next = INFINITY;
    for (int i = 1; i < n_mus - 1; ++i) {
      const double Ep = tangent_energy(a, mus[i]);
      if (Ep > E0)
        next = dmin(next, Ep);
    }
    for (int g = 0; g < n_edges; ++g) {
      const double s = std::sqrt(Eouts[g]);
      for (int i = 1; i < n_mus - 1; ++i) {
        const double Ep = Eouts[g] + a * a - 2. * a * s * mus[i];
        if (Ep > E0)
          next = dmin(next, Ep);
      }
    }
    return next;
  }

  // For t < a the lab cosine has a minimum, sqrt(1 - t^2 / a^2) at
  // w = -t / a. It equals a bin boundary m > 0 at E' = a^2 (1 - m^2) (zero
  // for other m), above which the bin boundary is crossed twice, at w that
  // separate like sqrt(E' - a^2 (1 - m^2)).
  NDPP_HD static double tangent_energy(double a, double m)
  {
    return m > 0. ? a * a * (1. - m * m) : 0.;
  }

  // The largest of the energies of tangent_energy that is at most E0, or
  // -1 if there is none: above it the integrand behaves like
  // sqrt(E' - E_c), which slows the convergence of a quadrature rule on
  // nearby panels, not just on the one that starts there
  NDPP_HD double sqrt_point(double a, double E0) const
  {
    double E_c = -1.;
    for (int i = 1; i < n_mus - 1; ++i) {
      const double Ep = tangent_energy(a, mus[i]);
      if (mus[i] > 0. && Ep <= E0)
        E_c = dmax(E_c, Ep);
    }
    return E_c;
  }

  // Smallest E' in (E0, E1) at which the lab cosine at the CM cosine x is a
  // bin boundary m, or E1. From m^2 (t^2 + a^2 + 2 a t x) = (t x + a)^2,
  //   (m^2 - x^2) t^2 + 2 a x (m^2 - 1) t + a^2 (m^2 - 1) = 0
  // with t x + a of the sign of m.
  NDPP_HD double next_cosine_break(
    double x, double a, double E0, double E1) const
  {
    for (int i = 1; i < n_mus - 1; ++i) {
      const double m = mus[i];
      const double A = m * m - x * x;
      const double B = 2. * a * x * (m * m - 1.);
      const double C = a * a * (m * m - 1.);
      double ts[2];
      int n = 0;
      if (A == 0.) {
        if (B != 0.)
          ts[n++] = -C / B;
      } else {
        const double disc = B * B - 4. * A * C;
        if (disc >= 0.) {
          const double root = std::sqrt(disc);
          ts[n++] = (-B + root) / (2. * A);
          ts[n++] = (-B - root) / (2. * A);
        }
      }
      for (int k = 0; k < n; ++k) {
        const double t = ts[k];
        if (t <= 0. || (t * x + a) * m < 0.)
          continue;
        if (t * t > E0 && t * t < E1)
          E1 = t * t;
      }
    }
    return E1;
  }

  NDPP_HD void add(double mu, double f, double* row) const
  {
    // The pieces of w lie within one bin, so the quadrature points are not
    // on a bin boundary; a cosine of exactly 1 goes in the last bin
    if (mu < mus[0] || mu > mus[n_mus - 1])
      return;
    int l = static_cast<int>(bisect(mus, mu, 0, n_mus)) - 1;
    if (l > n_mus - 2)
      l = n_mus - 2;
    row[l] += f;
  }
};

// Smallest E' above Eout at which a group boundary Eouts[g] is first or last
// reached, at a lab cosine of w = -1 or +1, or infinity
NDPP_HD inline double next_group_crossing(
  const double* Eouts, int n_edges, double a, double Eout)
{
  double next = INFINITY;
  for (int g = 0; g < n_edges; ++g) {
    const double s = std::sqrt(Eouts[g]);
    const double lo = (s - a) * (s - a);
    const double hi = (s + a) * (s + a);
    if (lo > Eout)
      next = dmin(next, lo);
    if (hi > Eout)
      next = dmin(next, hi);
  }
  return next;
}

// Smallest E' in (E0, E1) at which the integral over a piece of w has a
// kink because a tabulated CM cosine x (other than -1 and 1) meets a group
// boundary E_g, where t^2 + 2 a x t + a^2 = E_g, or a lab cosine bin
// boundary; or E1
template<class Score>
NDPP_HD inline double next_cosine_break(const double* xs, int n_xs,
  const double* Eouts, int n_edges, double a, const Score& score, double E0,
  double E1)
{
  for (int k = 0; k < n_xs; ++k) {
    const double x = xs[k];
    if (x <= -1. || x >= 1.)
      continue;
    for (int g = 0; g < n_edges; ++g) {
      // A group boundary is only within the range of w on
      // ((sqrt(E_g) - a)^2, (sqrt(E_g) + a)^2)
      const double s = std::sqrt(Eouts[g]);
      if ((s + a) * (s + a) <= E0 || (s - a) * (s - a) >= E1)
        continue;
      const double disc = a * a * (x * x - 1.) + Eouts[g];
      if (disc < 0.)
        continue;
      const double root = std::sqrt(disc);
      for (int sign = -1; sign <= 1; sign += 2) {
        const double t = -a * x + sign * root;
        if (t > 0. && t * t > E0 && t * t < E1)
          E1 = t * t;
      }
    }
    E1 = score.next_cosine_break(x, a, E0, E1);
  }
  return E1;
}

// Lab energies of the pieces of w are split geometrically, by this factor,
// toward E = 0, up to MAX_GRADING times
inline constexpr double GRADING = 0.1;
inline constexpr int MAX_GRADING = 15;

// Add the integral over w in [w0, w1] at the CM outgoing energy E' = t^2,
// with state p and outer weight dEp, to row
template<class D, class Score>
NDPP_HD inline void integrate_cm_piece(const D& d, const typename D::Point& p,
  double t, double a, double w0, double w1, double dEp, const Score& score,
  double* row)
{
  const double base = t * t + a * a;
  const double c = 2. * a * t;
  const double h = w1 - w0;
  for (int q = 0; q < N_QUAD; ++q) {
    const double w = w0 + h * GL20_X[q];
    const double E = base + c * w;
    const double mu = dmax(-1., dmin(1., (t * w + a) / std::sqrt(E)));
    score.add(mu, dEp * h * GL20_W[q] * d.density(p, w), row);
  }
}

// As integrate_cm_piece, splitting [w0, w1] where its lab energies span
// more than a factor 1 / GRADING. The lab cosine (E - t^2 + a^2) /
// (2 a sqrt(E)) has a branch point at E = 0, which near t = a is close to
// the low lab energies: pieces whose lab energies grow geometrically keep
// it at a fixed relative distance, where the Gauss-Legendre rule converges
// quickly.
template<class D, class Score>
NDPP_HD inline void integrate_cm_graded(const D& d, const typename D::Point& p,
  double t, double a, double w0, double w1, double dEp, const Score& score,
  double* row)
{
  const double base = t * t + a * a;
  const double c = 2. * a * t;
  const double E0 = base + c * w0;
  double E = base + c * w1;
  double w = w1;
  for (int k = 0; k < MAX_GRADING && GRADING * E > E0; ++k) {
    E *= GRADING;
    const double w_next = (E - base) / c;
    if (w_next <= w0)
      break;
    integrate_cm_piece(d, p, t, a, w_next, w, dEp, score, row);
    w = w_next;
  }
  integrate_cm_piece(d, p, t, a, w0, w, dEp, score, row);
}

// Add the contributions of the CM outgoing energy E' = t^2, with weight
// dEp (the quadrature weight of the outer integral), to out
template<class D, class Score>
NDPP_HD inline void integrate_cm_energy(const D& d, double t, double a,
  double dEp, const double* Eouts, int n_edges, const Score& score, double* out)
{
  const double Ep = t * t;
  const typename D::Point p = d.at_eout(Ep);
  if (p.f == 0.)
    return;

  // Breakpoints in w: tabulated CM cosines and lab cosine bin boundaries
  const double* xs;
  const int n_xs = d.cosine_points(p, &xs);
  double roots[HistogramScore::MAX_BOUNDARIES];
  const int n_roots = score.boundaries(t, a, roots);

  // Lab energies run from (t - a)^2 at w = -1 to (t + a)^2 at w = 1
  const double c = 2. * a * t;
  const double base = Ep + a * a;
  const double E_lo = (t - a) * (t - a);
  const double E_hi = (t + a) * (t + a);
  const int n_values = score.n_values();
  int g = static_cast<int>(bisect(Eouts, E_lo, 0, n_edges)) - 1;
  if (g < 0)
    g = 0;
  for (; g < n_edges - 1 && Eouts[g] < E_hi; ++g) {
    const double w_lo = dmax(-1., (Eouts[g] - base) / c);
    const double w_hi = dmin(1., (Eouts[g + 1] - base) / c);
    double* row = out + g * n_values;
    double w = w_lo;
    while (w < w_hi) {
      double w_next = w_hi;
      if (n_xs > 0)
        w_next = dmin(w_next, next_point(xs, n_xs, w));
      if (n_roots > 0)
        w_next = dmin(w_next, next_point(roots, n_roots, w));
      integrate_cm_graded(d, p, t, a, w, w_next, dEp, score, row);
      w = w_next;
    }
  }
}

// Integrate a CM-frame distribution over each lab outgoing group into out,
// (n_edges - 1) x score.n_values() values zeroed by the caller
template<class D, class Score>
NDPP_HD inline void integrate_cm(const D& d, double Ein, const double* Eouts,
  int n_edges, double awr, const Score& score, double* out)
{
  const double a = std::sqrt(Ein) / (awr + 1.);

  // CM energies that reach the groups: lab energies (t - a)^2 to (t + a)^2
  double lower = d.Eout_min;
  const double s_first = std::sqrt(Eouts[0]);
  if (s_first > a)
    lower = dmax(lower, (s_first - a) * (s_first - a));
  const double s_last = std::sqrt(Eouts[n_edges - 1]);
  const double upper = dmin(d.Eout_max, (s_last + a) * (s_last + a));

  // Outer variable theta, with E' = Eout_max sin^2(theta)
  const double s_max = std::sqrt(d.Eout_max);
  double E0 = lower;
  while (E0 < upper) {
    double E1 = dmin(upper, d.next_break(E0));
    E1 = dmin(E1, next_group_crossing(Eouts, n_edges, a, E0));
    E1 = dmin(E1, score.next_break(Eouts, n_edges, a, E0));
    // The tabulated CM cosines are those in use on (E0, E1)
    const double* xs;
    const int n_xs = d.cosine_points(d.at_eout(0.5 * (E0 + E1)), &xs);
    if (n_xs > 0) {
      E1 = next_cosine_break(xs, n_xs, Eouts, n_edges, a, score, E0, E1);
    }
    const double theta0 = std::asin(dmin(1., std::sqrt(E0) / s_max));
    const double theta1 = std::asin(dmin(1., std::sqrt(E1) / s_max));
    // Above a square root behavior at E_c that is closer than the panel's
    // width, theta = theta_c + v^2 makes the integrand smooth in v
    const double E_c = score.sqrt_point(a, E0);
    const bool graded = E_c >= 0. && E0 - E_c < E1 - E0;
    double v0 = theta0, v1 = theta1, theta_c = 0.;
    if (graded) {
      theta_c = std::asin(dmin(1., std::sqrt(E_c) / s_max));
      v0 = std::sqrt(theta0 - theta_c);
      v1 = std::sqrt(theta1 - theta_c);
    }
    const double h = v1 - v0;
    for (int q = 0; q < N_QUAD; ++q) {
      const double v = v0 + h * GL20_X[q];
      const double theta = graded ? theta_c + v * v : v;
      const double dtheta = (graded ? 2. * v : 1.) * h * GL20_W[q];
      const double t = s_max * std::sin(theta);
      // dE' = 2 t dt = 2 t s_max cos(theta) dtheta
      const double dEp = 2. * t * s_max * std::cos(theta) * dtheta;
      integrate_cm_energy(d, t, a, dEp, Eouts, n_edges, score, out);
    }
    E0 = E1;
  }
}

} // namespace ndpp
