// Interpolation of tabulated distributions between two incoming energies.
//
// Secondary distributions are tabulated at a set of incoming energies. To
// integrate at an incoming energy between two tables, the distribution is
// built from the bounding tables with unit-base interpolation: both tables'
// outgoing domains are mapped to [0, 1], the result is the mixture of the
// two tables (weights 1 - f and f) on the union of the mapped grids, and it
// is mapped back to an interpolated domain. Sums are taken in NumPy's
// pairwise order, as the Python implementation that these routines replaced
// did, so that results are reproducible to the last bit across versions.
//
// Every routine writes its result into caller-provided arrays; an output of
// a merge of tables with n1 and n2 points needs room for n1 + n2 points.
#pragma once

#include "common.hpp"
#include "interp.hpp"

namespace ndpp {

//==============================================================================
// Constants
//==============================================================================

// Unit-base points closer than this are the same point up to round-off
inline constexpr double UNIT_BASE_TOLERANCE = 1e-12;

//==============================================================================
// Summation
//==============================================================================

// Sum of n values spaced by stride in the order NumPy's add.reduce uses
// (pairwise summation with 8 accumulators over blocks of at most 128
// values), so that sums agree bit for bit with numpy.sum. The pairwise
// splitting is done with an explicit stack instead of recursion.
NDPP_HD inline double pairwise_sum(
  const double* a, std::size_t n, std::size_t stride = 1)
{
  // Blocks are visited in the order of NumPy's recursion: a block of more
  // than 128 values is split into a left part with a multiple of 8 values
  // and a right part, and their sums are added once both are known. Each
  // halving at least halves the length, so the stacks stay small.
  struct Block {
    std::size_t start;
    std::size_t len;
    bool combine; // true: add the two sums on top of the value stack
  };
  constexpr int MAX_STACK = 2 * 64 + 1;
  Block blocks[MAX_STACK];
  double values[MAX_STACK];
  int n_blocks = 0, n_values = 0;
  blocks[n_blocks++] = {0, n, false};

  while (n_blocks > 0) {
    const Block b = blocks[--n_blocks];
    if (b.combine) {
      const double right = values[--n_values];
      const double left = values[--n_values];
      values[n_values++] = left + right;
    } else if (b.len > 128) {
      std::size_t n2 = b.len / 2;
      n2 -= n2 % 8;
      // Pushed in reverse so that the left part is summed first
      blocks[n_blocks++] = {b.start, b.len, true};
      blocks[n_blocks++] = {b.start + n2, b.len - n2, false};
      blocks[n_blocks++] = {b.start, n2, false};
    } else {
      const double* x = a + b.start * stride;
      const std::size_t m = b.len;
      double r;
      if (m < 8) {
        r = -0.;
        for (std::size_t i = 0; i < m; ++i)
          r += x[i * stride];
      } else {
        // Eight accumulators, combined pairwise
        double acc[8];
        for (int j = 0; j < 8; ++j)
          acc[j] = x[j * stride];
        std::size_t i = 8;
        for (; i < m - (m % 8); i += 8) {
          for (int j = 0; j < 8; ++j)
            acc[j] += x[(i + j) * stride];
        }
        r = ((acc[0] + acc[1]) + (acc[2] + acc[3])) +
            ((acc[4] + acc[5]) + (acc[6] + acc[7]));
        for (; i < m; ++i)
          r += x[i * stride];
      }
      values[n_values++] = r;
    }
  }
  return values[0];
}

//==============================================================================
// Evaluation of tabulated functions on arrays
//==============================================================================

// Value of a tabulated function at x, as openmc.data.Tabulated1D.__call__
// evaluates an array: the interval is found with searchsorted(side='right'),
// points outside the data are zero, and points within 1e-14 of either end
// take the end value.
NDPP_HD inline double tabulated1d_call(const Tabulated1D& f, double x)
{
  const std::size_t n = f.n;
  if (std::fabs(x - f.x[0]) <= 1e-14)
    return f.y[0];
  if (std::fabs(x - f.x[n - 1]) <= 1e-14)
    return f.y[n - 1];

  // idx = searchsorted(x, side='right') - 1, as a signed value
  const long idx = static_cast<long>(bisect(f.x, x, 0, n)) - 1;
  for (std::size_t k = 0; k < f.n_regions; ++k) {
    const long i_begin = k > 0 ? f.breakpoints[k - 1] - 1 : 0;
    const long i_end = f.breakpoints[k] - 1;
    if (idx >= i_begin && idx < i_end) {
      const double xi = f.x[idx], xi1 = f.x[idx + 1];
      const double yi = f.y[idx], yi1 = f.y[idx + 1];
      switch (f.interpolation[k]) {
      case HISTOGRAM:
        return yi;
      case LINLIN:
        return yi + (x - xi) / (xi1 - xi) * (yi1 - yi);
      case LINLOG:
        return yi + std::log(x / xi) / std::log(xi1 / xi) * (yi1 - yi);
      case LOGLIN:
        return yi * std::exp((x - xi) / (xi1 - xi) * std::log(yi1 / yi));
      default:
        return yi * std::exp(std::log(x / xi) / std::log(xi1 / xi) *
                             std::log(yi1 / yi));
      }
    }
  }
  // Outside every region (below the data or at or past its last point)
  return 0.;
}

//==============================================================================
// Unit-base grids
//==============================================================================

// Map sorted points to [0, 1]: inv_dx * (x - x[0]), with inv_dx = 0 for a
// table of zero width
NDPP_HD inline double unit_base_inverse_width(const double* x, std::size_t n)
{
  const double dx = x[n - 1] - x[0];
  return dx > 0. ? 1. / dx : 0.;
}

// Sorted union of the unit-base maps of two sorted grids, without the points
// that are within UNIT_BASE_TOLERANCE of the next one (mapping a shared
// endpoint can give two values an ulp apart, which would map back to a
// zero-width interval). Writes at most n1 + n2 values to
// ub and returns how many.
NDPP_HD inline std::size_t unit_base_union(const double* x1, std::size_t n1,
  const double* x2, std::size_t n2, double* ub)
{
  const double inv1 = unit_base_inverse_width(x1, n1);
  const double inv2 = unit_base_inverse_width(x2, n2);

  // Merge the two sorted maps, dropping exact duplicates
  std::size_t i = 0, j = 0, n = 0;
  while (i < n1 || j < n2) {
    double v;
    if (j >= n2) {
      v = inv1 * (x1[i++] - x1[0]);
    } else if (i >= n1) {
      v = inv2 * (x2[j++] - x2[0]);
    } else {
      const double a = inv1 * (x1[i] - x1[0]);
      const double b = inv2 * (x2[j] - x2[0]);
      if (a <= b) {
        v = a;
        ++i;
      } else {
        v = b;
        ++j;
      }
    }
    if (n == 0 || v != ub[n - 1])
      ub[n++] = v;
  }

  // Of each cluster of points within round-off, keep the last
  std::size_t m = 0;
  for (std::size_t k = 0; k < n; ++k) {
    if (k == n - 1 || ub[k + 1] - ub[k] > UNIT_BASE_TOLERANCE)
      ub[m++] = ub[k];
  }
  return m;
}

//==============================================================================
// Unit-base interpolation
//==============================================================================

// Interpolation factor between two incoming energies, or 0 for a zero-width
// interval
NDPP_HD inline double interpolation_factor(double e, double e_lo, double e_hi)
{
  return e_hi - e_lo > 0. ? (e - e_lo) / (e_hi - e_lo) : 0.;
}

// Density of a tabular distribution at unit-base coordinate u (mapped with
// inv = unit_base_inverse_width). The interval is found by comparing u with
// the table's own mapped points, computed as unit_base_union computes them,
// rather than from the point mapped back: that can land an ulp below a
// tabulated point and, for histogram data, take the density of the interval
// below for the whole interval.
NDPP_HD inline double unit_base_pdf(const Tabular& t, double inv, double u)
{
  if (t.n < 2)
    return 0.;
  // Last i with mapped x[i] <= u, limited to the intervals
  std::size_t lo = 0, hi = t.n;
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (u < inv * (t.x[mid] - t.x[0])) {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  if (lo == 0 || u > 1.)
    return 0.;
  std::size_t i = lo - 1;
  if (i > t.n - 2)
    i = t.n - 2;
  // Clamp the mapped-back point into the interval
  const double x =
    dmin(dmax(t.x[0] + u * (t.x[t.n - 1] - t.x[0]), t.x[i]), t.x[i + 1]);
  return tabular_pdf_in(t, i, x);
}

// Unit-base interpolation of two tabular densities with factor f. The
// result is the mixture of the two tables, each mapped linearly onto the
// interpolated domain [(1 - f) a_lo + f a_hi, (1 - f) b_lo + f b_hi], with
// weights 1 - f and f: at unit-base coordinate u its density is
// ((1 - f) dx_lo p_lo + f dx_hi p_hi) / dx, with dx_lo, dx_hi and dx the
// widths of the lower, upper and interpolated domains. This is how OpenMC
// samples these tables. The result has the lower table's interpolation law
// and is renormalized. A table of zero width contributes nothing (its delta
// function cannot be held by a tabular density). x and p need room for
// lo.n + hi.n points, and scratch for as many again; returns the number of
// points.
NDPP_HD inline std::size_t interpolate_tabular_unit_base(const Tabular& lo,
  const Tabular& hi, double f, double* x, double* p, double* scratch)
{
  const std::size_t n = unit_base_union(lo.x, lo.n, hi.x, hi.n, scratch);
  const double dx_lo = lo.x[lo.n - 1] - lo.x[0];
  const double dx_hi = hi.x[hi.n - 1] - hi.x[0];
  const double inv_lo = unit_base_inverse_width(lo.x, lo.n);
  const double inv_hi = unit_base_inverse_width(hi.x, hi.n);
  // Weights of the two densities on the unit interval, divided by the
  // interpolated width so that the result is a density in x. For tables of
  // equal width this is (1 - f) p_lo + f p_hi.
  const double dx = (1. - f) * dx_lo + f * dx_hi;
  const double w_lo = inv_lo > 0. && dx > 0. ? (1. - f) * dx_lo / dx : 0.;
  const double w_hi = inv_hi > 0. && dx > 0. ? f * dx_hi / dx : 0.;
  for (std::size_t k = 0; k < n; ++k) {
    const double x_lo = lo.x[0] + scratch[k] * dx_lo;
    const double x_hi = hi.x[0] + scratch[k] * dx_hi;
    p[k] = w_lo * unit_base_pdf(lo, inv_lo, scratch[k]) +
           w_hi * unit_base_pdf(hi, inv_hi, scratch[k]);
    x[k] = (1. - f) * x_lo + f * x_hi;
    // Densities made negative by round-off are zero
    if (p[k] < 0.)
      p[k] = 0.;
  }

  // Renormalize: the terms of the area are formed as NumPy forms them
  // (np.diff(x) * p[:-1], or np.trapezoid's d * (p[1:] + p[:-1]) / 2.0)
  // and summed in NumPy's order
  for (std::size_t k = 0; k + 1 < n; ++k) {
    const double d = x[k + 1] - x[k];
    scratch[k] =
      lo.interpolation == HISTOGRAM ? d * p[k] : d * (p[k + 1] + p[k]) / 2.0;
  }
  const double area = n > 1 ? pairwise_sum(scratch, n - 1) : 0.;
  if (area > 0.) {
    for (std::size_t k = 0; k < n; ++k)
      p[k] = p[k] / area;
  }
  return n;
}

// Unit-base interpolation of two tabulated functions with factor f. The
// result keeps the lower function's interpolation regions. x and y need room
// for lo.n + hi.n points, and scratch for as many again; returns the number
// of points.
NDPP_HD inline std::size_t interpolate_tabulated1d_unit_base(
  const Tabulated1D& lo, const Tabulated1D& hi, double f, double* x, double* y,
  double* scratch)
{
  const std::size_t n = unit_base_union(lo.x, lo.n, hi.x, hi.n, scratch);
  const double dx_lo = lo.x[lo.n - 1] - lo.x[0];
  const double dx_hi = hi.x[hi.n - 1] - hi.x[0];
  for (std::size_t k = 0; k < n; ++k) {
    const double x_lo = lo.x[0] + scratch[k] * dx_lo;
    const double x_hi = hi.x[0] + scratch[k] * dx_hi;
    y[k] =
      (1. - f) * tabulated1d_call(lo, x_lo) + f * tabulated1d_call(hi, x_hi);
    x[k] = (1. - f) * x_lo + f * x_hi;
  }
  return n;
}

// Interpolation of two discrete distributions with factor f: the
// probability-weighted mixture of
// both tables' points, with f limited to [0, 1], coincident points merged,
// and the probabilities renormalized. x and p need room for lo_n + hi_n
// points; returns the number of points.
NDPP_HD inline std::size_t interpolate_discrete(const double* lo_x,
  const double* lo_p, std::size_t lo_n, const double* hi_x, const double* hi_p,
  std::size_t hi_n, double f, double* x, double* p)
{
  f = dmin(dmax(f, 0.), 1.);

  // Sorted, unique points of both tables (numpy.unique)
  std::size_t n = 0;
  for (std::size_t k = 0; k < lo_n + hi_n; ++k) {
    const double v = k < lo_n ? lo_x[k] : hi_x[k - lo_n];
    std::size_t i = bisect(x, v, 0, n);
    if (i > 0 && x[i - 1] == v)
      continue;
    for (std::size_t m = n; m > i; --m)
      x[m] = x[m - 1];
    x[i] = v;
    ++n;
  }

  // Accumulate the weighted probabilities in input order (numpy.bincount)
  for (std::size_t i = 0; i < n; ++i)
    p[i] = 0.;
  for (std::size_t k = 0; k < lo_n + hi_n; ++k) {
    const double v = k < lo_n ? lo_x[k] : hi_x[k - lo_n];
    const double w = k < lo_n ? (1. - f) * lo_p[k] : f * hi_p[k - lo_n];
    p[bisect(x, v, 0, n) - 1] += w;
  }

  const double total = pairwise_sum(p, n);
  if (total > 0.) {
    for (std::size_t i = 0; i < n; ++i)
      p[i] = p[i] / total;
  }
  return n;
}

} // namespace ndpp
