// Binary search and evaluation of tabulated functions and distributions,
// with the ENDF interpolation laws.
#pragma once

#include "common.hpp"

namespace ndpp {

// Like Python's bisect.bisect_right on a[lo:hi]
template<class T>
NDPP_HD inline std::size_t bisect(
  const T* a, T x, std::size_t lo, std::size_t hi)
{
  while (lo < hi) {
    std::size_t mid = (lo + hi) / 2;
    if (x < a[mid]) {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  return lo;
}

// Smallest of the n ascending values xs greater than x, or infinity if
// there is none
NDPP_HD inline double next_point(const double* xs, std::size_t n, double x)
{
  const std::size_t i = bisect(xs, x, 0, n);
  return i < n ? xs[i] : INFINITY;
}

// Interpolate between (xi, yi) and (xi1, yi1) with an interpolation law. A
// zero-width interval (a discontinuity) has nothing to interpolate: the lower
// value is returned rather than dividing by zero.
NDPP_HD inline double interpolate(
  double x, double xi, double xi1, double yi, double yi1, int law)
{
  if (law == HISTOGRAM || xi1 <= xi) {
    return yi;
  } else if (law == LINLIN) {
    return yi + (x - xi) / (xi1 - xi) * (yi1 - yi);
  } else if (law == LINLOG) {
    return yi + std::log(x / xi) / std::log(xi1 / xi) * (yi1 - yi);
  } else if (law == LOGLIN) {
    return yi * std::exp((x - xi) / (xi1 - xi) * std::log(yi1 / yi));
  }
  return yi *
         std::exp(std::log(x / xi) / std::log(xi1 / xi) * std::log(yi1 / yi));
}

// Probability of a discrete distribution at x (zero unless x is a point)
NDPP_HD inline double discrete_eval(
  const double* xs, const double* ps, std::size_t end_x, double x)
{
  for (std::size_t i = 0; i <= end_x; ++i) {
    if (x == xs[i])
      return ps[i];
  }
  return 0.;
}

// Density of a tabular distribution with points 0..end_x at x; also sets
// *i to the interval found (0 outside the data, end_x at the top point)
NDPP_HD inline double tabular_eval(const double* xs, const double* ps,
  std::size_t end_x, int law, double x, std::size_t* i)
{
  if (x < xs[0] || x > xs[end_x]) {
    *i = 0;
    return 0.;
  }
  if (xs[0] - 1e-14 <= x && x <= xs[0] + 1e-14) {
    *i = 0;
    return ps[0];
  } else if (xs[end_x] - 1e-14 <= x && x <= xs[end_x] + 1e-14) {
    *i = end_x;
    return ps[end_x];
  }
  *i = bisect(xs, x, 0, end_x + 1) - 1;
  return interpolate(x, xs[*i], xs[*i + 1], ps[*i], ps[*i + 1], law);
}

NDPP_HD inline double tabular_eval(
  const double* xs, const double* ps, std::size_t end_x, int law, double x)
{
  std::size_t i;
  return tabular_eval(xs, ps, end_x, law, x, &i);
}

NDPP_HD inline double tabular_eval(const Tabular& t, double x)
{
  return tabular_eval(t.x, t.p, t.n - 1, t.interpolation, x);
}

// Value of a tabulated function at x (extrapolated from the end intervals
// outside its range); also sets *idx to the interval and *law to its
// interpolation law
NDPP_HD inline double tabulated1d_eval(
  const Tabulated1D& f, double x, std::size_t* idx, int* law)
{
  const std::size_t end_x = f.n - 1;
  if (f.x[0] - 1e-14 <= x && x <= f.x[0] + 1e-14) {
    *idx = 0;
    *law = static_cast<int>(f.interpolation[0]);
    return f.y[0];
  } else if (f.x[end_x] - 1e-14 <= x && x <= f.x[end_x] + 1e-14) {
    *idx = end_x;
    *law = static_cast<int>(f.interpolation[f.n_regions - 1]);
    return f.y[end_x];
  }
  if (x <= f.x[0]) {
    *idx = 0;
  } else if (x >= f.x[end_x]) {
    *idx = end_x - 1;
  } else {
    *idx = bisect(f.x, x, 0, end_x + 1) - 1;
  }
  // The breakpoints are the 1-based indices of the last point of each
  // region (as in openmc.data.Tabulated1D), so interval idx, which ends at
  // the 1-based point idx + 2, lies in the first region whose breakpoint is
  // past idx + 1
  std::size_t k = 0;
  if (f.n_regions != 1) {
    k = bisect(f.breakpoints, static_cast<long>(*idx) + 1, 0, f.n_regions);
    if (k > f.n_regions - 1)
      k = f.n_regions - 1;
  }
  *law = static_cast<int>(f.interpolation[k]);
  return interpolate(
    x, f.x[*idx], f.x[*idx + 1], f.y[*idx], f.y[*idx + 1], *law);
}

NDPP_HD inline double tabulated1d_eval(const Tabulated1D& f, double x)
{
  std::size_t idx;
  int law;
  return tabulated1d_eval(f, x, &idx, &law);
}

// Value of a tabulated function at a scalar x, as
// openmc.data.Tabulated1D._interpolate_scalar: zero outside the data except
// within 1e-14 of either end, and the interval found with
// searchsorted(side='right')
NDPP_HD inline double tabulated1d_scalar(const Tabulated1D& f, double x)
{
  const std::size_t n = f.n;
  if (x < f.x[0])
    return std::fabs(x - f.x[0]) <= 1e-14 ? f.y[0] : 0.;
  if (x > f.x[n - 1])
    return std::fabs(x - f.x[n - 1]) <= 1e-14 ? f.y[n - 1] : 0.;
  if (x == f.x[0])
    return f.y[0];
  if (x == f.x[n - 1])
    return f.y[n - 1];

  const std::size_t idx = bisect(f.x, x, 0, n) - 1;
  // The region is the first whose breakpoint is past idx + 1, or the last
  long law = f.interpolation[f.n_regions - 1];
  for (std::size_t k = 0; k < f.n_regions; ++k) {
    if (static_cast<long>(idx) < f.breakpoints[k] - 1) {
      law = f.interpolation[k];
      break;
    }
  }
  const double xi = f.x[idx], xi1 = f.x[idx + 1];
  const double yi = f.y[idx], yi1 = f.y[idx + 1];
  switch (law) {
  case HISTOGRAM:
    return yi;
  case LINLIN:
    return yi + (x - xi) / (xi1 - xi) * (yi1 - yi);
  case LINLOG:
    return yi + std::log(x / xi) / std::log(xi1 / xi) * (yi1 - yi);
  case LOGLIN:
    return yi * std::exp((x - xi) / (xi1 - xi) * std::log(yi1 / yi));
  default:
    return yi *
           std::exp(std::log(x / xi) / std::log(xi1 / xi) * std::log(yi1 / yi));
  }
}

// Density of a tabular distribution with the conventions of
// ndpp.distributions.pdf (zero outside the data; the last
// interval's law at the top point; a zero-width interval gives its lower
// value; non-finite results of the logarithmic laws become zero)
NDPP_HD inline double tabular_pdf_in(const Tabular& t, std::size_t i, double x);

NDPP_HD inline double tabular_pdf(const Tabular& t, double x)
{
  if (!(x >= t.x[0] && x <= t.x[t.n - 1]))
    return 0.;
  std::size_t i = bisect(t.x, x, 0, t.n);
  i = i == 0 ? 0 : i - 1;
  if (i > t.n - 2)
    i = t.n - 2;
  return tabular_pdf_in(t, i, x);
}

// As tabular_pdf, on the known interval i (0 <= i <= n - 2) that holds x
NDPP_HD inline double tabular_pdf_in(const Tabular& t, std::size_t i, double x)
{
  const double x0 = t.x[i], x1 = t.x[i + 1], p0 = t.p[i], p1 = t.p[i + 1];
  double y;
  switch (t.interpolation) {
  case HISTOGRAM:
    return p0;
  case LINLIN:
    y = p0 + (x1 > x0 ? (x - x0) / (x1 - x0) : 0.) * (p1 - p0);
    break;
  case LINLOG:
    y = p0 + (x1 > x0 ? std::log(x / x0) / std::log(x1 / x0) : 0.) * (p1 - p0);
    break;
  case LOGLIN:
    y =
      p0 * std::exp((x1 > x0 ? (x - x0) / (x1 - x0) : 0.) * std::log(p1 / p0));
    break;
  default:
    y = p0 * std::exp((x1 > x0 ? std::log(x / x0) / std::log(x1 / x0) : 0.) *
                      std::log(p1 / p0));
  }
  if (std::isnan(y))
    return 0.;
  if (std::isinf(y))
    return y > 0 ? 1.7976931348623157e308 : -1.7976931348623157e308;
  return y;
}

// Legendre moments P_0 .. P_{n_moments - 1} of a tabular cosine density,
// integrated interval by interval with the 20-point Gauss-Legendre rule. On
// each interval a histogram or linear-linear density times P_l is a
// polynomial of degree at most l + 1, which the rule integrates exactly (to
// order 38); the smooth logarithmic laws are integrated to round-off. Kinks
// at the tabulated points therefore cost no accuracy.
NDPP_HD inline void tabular_cosine_moments(
  const Tabular& t, int n_moments, double* moments)
{
  for (int l = 0; l < n_moments; ++l)
    moments[l] = 0.;
  for (std::size_t i = 0; i + 1 < t.n; ++i) {
    const double a = t.x[i];
    const double h = t.x[i + 1] - a;
    if (!(h > 0.))
      continue;
    for (int q = 0; q < GL20_X_N; ++q) {
      const double mu = a + GL20_X[q] * h;
      const double w = GL20_W[q] * h * tabular_pdf_in(t, i, mu);
      // P_l(mu) by the three-term recurrence
      double p_prev = 1.;
      double p_l = mu;
      moments[0] += w;
      if (n_moments > 1)
        moments[1] += w * mu;
      for (int l = 2; l < n_moments; ++l) {
        const double p_next = ((2 * l - 1) * mu * p_l - (l - 1) * p_prev) / l;
        p_prev = p_l;
        p_l = p_next;
        moments[l] += w * p_l;
      }
    }
  }
}

// Integrals of a tabular cosine density over each cosine bin [mus[k],
// mus[k + 1]], split at the tabulated points inside the bin by
// tabular_integral: exact for histogram and linear-linear laws.
NDPP_HD inline double tabular_integral(
  const Tabular& t, double lo, double hi);

NDPP_HD inline void tabular_cosine_bins(
  const Tabular& t, const double* mus, int n_mus, double* bins)
{
  for (int k = 0; k < n_mus - 1; ++k)
    bins[k] = tabular_integral(t, mus[k], mus[k + 1]);
}

// Integral of a tabular density over [lo, hi]: histogram and linear-linear
// laws exactly,
// logarithmic laws with 8-point Gauss-Legendre quadrature per interval
NDPP_HD inline double tabular_integral(const Tabular& t, double lo, double hi)
{
  if (hi <= lo)
    return 0.;
  lo = dmax(lo, t.x[0]);
  hi = dmin(hi, t.x[t.n - 1]);
  if (hi <= lo)
    return 0.;

  double total = 0.;
  double a = lo;
  std::size_t j = 0;
  // Walk the interval edges: lo, the points strictly inside, then hi
  while (true) {
    while (j < t.n && !(t.x[j] > a && t.x[j] > lo))
      ++j;
    double b = (j < t.n && t.x[j] < hi) ? t.x[j] : hi;
    if (t.interpolation == HISTOGRAM) {
      total += tabular_pdf(t, a) * (b - a);
    } else if (t.interpolation == LINLIN) {
      total += 0.5 * (tabular_pdf(t, a) + tabular_pdf(t, b)) * (b - a);
    } else {
      const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
      for (int q = 0; q < GL8_X_N; ++q) {
        total += half * GL8_W[q] * tabular_pdf(t, mid + half * GL8_X[q]);
      }
    }
    if (b >= hi)
      break;
    a = b;
  }
  return total;
}

//==============================================================================
// Functions of incoming energy
//==============================================================================

// A function of incoming energy: an openmc.data.Tabulated1D or an
// openmc.data.Polynomial (a numpy Polynomial, evaluated as numpy does:
// the argument mapped by off + scl * x, then Horner's rule)
struct Function1D {
  enum Kind : int { TABULATED = 0, POLYNOMIAL = 1 };
  int kind;
  Tabulated1D tabulated;
  const double* coef; // polynomial coefficients, lowest order first
  std::size_t n_coef;
  double off;
  double scl;

  NDPP_HD double operator()(double x) const
  {
    if (kind == TABULATED)
      return tabulated1d_scalar(tabulated, x);
    x = off + scl * x;
    double c0 = coef[n_coef - 1] + x * 0.;
    for (std::size_t i = 2; i <= n_coef; ++i)
      c0 = coef[n_coef - i] + c0 * x;
    return c0;
  }
};

} // namespace ndpp
