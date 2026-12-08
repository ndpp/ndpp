// Energy-dependent secondary distributions: the tables of a distribution at
// every tabulated incoming energy, and their interpolation to an arbitrary
// incoming energy (the C++ counterpart of ndpp/interpolators.py).
//
// The tables of all incoming energies are stored end to end in flat arrays,
// with offsets marking where each table starts, so that a distribution is a
// handful of pointers that can be copied to a GPU as they are. Interpolating
// to an incoming energy writes the result into caller-provided workspace and
// returns the single-energy view (distributions.hpp) that the integration
// routines take.
#pragma once

#include "common.hpp"
#include "distributions.hpp"
#include "interp.hpp"
#include "unitbase.hpp"

namespace ndpp {

//==============================================================================
// Sets of tables
//==============================================================================

// Tabular densities stored end to end: table i has the points
// offset[i] .. offset[i + 1] - 1 of x and p
struct TabularSet {
  const std::size_t* offset; // number of tables + 1 entries
  const double* x;
  const double* p;
  const int* interpolation; // one law per table

  NDPP_HD Tabular operator[](std::size_t i) const
  {
    return {x + offset[i], p + offset[i], offset[i + 1] - offset[i],
      interpolation[i]};
  }
};

// Tabulated functions stored end to end: function i has the points
// offset[i] .. offset[i + 1] - 1 of x and y, and the interpolation regions
// region_offset[i] .. region_offset[i + 1] - 1 of breakpoints and
// interpolation
struct Tabulated1DSet {
  const std::size_t* offset;
  const double* x;
  const double* y;
  const std::size_t* region_offset;
  const long* breakpoints;
  const long* interpolation;

  NDPP_HD Tabulated1D operator[](std::size_t i) const
  {
    return {x + offset[i], y + offset[i], offset[i + 1] - offset[i],
      breakpoints + region_offset[i], interpolation + region_offset[i],
      region_offset[i + 1] - region_offset[i]};
  }
};

// Largest combined size of two consecutive tables of a set, which bounds the
// size of a table interpolated between them
NDPP_HD inline std::size_t max_pair_size(
  const std::size_t* offset, std::size_t n_tables)
{
  std::size_t m = offset[1] - offset[0];
  for (std::size_t i = 0; i + 1 < n_tables; ++i) {
    const std::size_t s = offset[i + 2] - offset[i];
    if (s > m)
      m = s;
  }
  return m;
}

//==============================================================================
// Incoming energy interval
//==============================================================================

// Index i of the tables to interpolate between, energy[i] and energy[i + 1],
// for incoming energy Ein: the first or last interval outside the data, and
// otherwise searchsorted(energy, Ein) - 1 (so an Ein equal to an interior
// tabulated energy uses the interval below it), as in ndpp/interpolators.py
NDPP_HD inline std::size_t energy_interval(
  const double* energy, std::size_t n, double Ein)
{
  if (Ein >= energy[n - 1])
    return n - 2;
  if (Ein <= energy[0])
    return 0;
  // bisect_left
  std::size_t lo = 0, hi = n;
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (energy[mid] < Ein) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  return lo - 1;
}

//==============================================================================
// Kalbach-Mann
//==============================================================================

// Kalbach-Mann data (ENDF law 44) at every tabulated incoming energy: the
// outgoing energy density, angular slope, and precompound fraction of each
// incoming energy. The slope and precompound fraction of one incoming energy
// share an outgoing energy grid.
struct KalbachMannTable {
  const double* energy;
  std::size_t n_energy;
  TabularSet edist;
  Tabulated1DSet slope;
  Tabulated1DSet precompound;

  // Number of doubles of workspace that at() needs
  NDPP_HD std::size_t workspace_size() const
  {
    const std::size_t ne = max_pair_size(edist.offset, n_energy);
    const std::size_t ns = max_pair_size(slope.offset, n_energy);
    return 2 * ne + 4 * ns + (ne > ns ? ne : ns);
  }

  // The distribution at incoming energy Ein, built with unit-base
  // interpolation between the bounding tables (interpolate_kalbach). Its
  // arrays point into work, which needs workspace_size() doubles and must
  // outlive the returned view.
  NDPP_HD KalbachMann at(double Ein, double* work) const
  {
    const std::size_t ne = max_pair_size(edist.offset, n_energy);
    const std::size_t ns = max_pair_size(slope.offset, n_energy);
    double* ex = work;
    double* ep = ex + ne;
    double* sx = ep + ne;
    double* sy = sx + ns;
    double* px = sy + ns;
    double* py = px + ns;
    double* scratch = py + ns;

    const std::size_t i = energy_interval(energy, n_energy, Ein);
    const double f = interpolation_factor(Ein, energy[i], energy[i + 1]);
    // The tabulated functions are interpolated without the guard against a
    // zero-width incoming energy interval, as in Python
    const double f1 = (Ein - energy[i]) / (energy[i + 1] - energy[i]);

    const Tabular e_lo = edist[i];
    const std::size_t n_e =
      interpolate_tabular_unit_base(e_lo, edist[i + 1], f, ex, ep, scratch);
    const Tabulated1D s_lo = slope[i];
    const std::size_t n_s = interpolate_tabulated1d_unit_base(
      s_lo, slope[i + 1], f1, sx, sy, scratch);
    interpolate_tabulated1d_unit_base(
      precompound[i], precompound[i + 1], f1, px, py, scratch);

    KalbachMann d;
    d.edist = {ex, ep, n_e, e_lo.interpolation};
    // The interpolated slope keeps the lower table's interpolation regions
    d.slope = {
      sx, sy, n_s, s_lo.breakpoints, s_lo.interpolation, s_lo.n_regions};
    d.precompound = py;
    d.Eout_min = ex[0];
    d.Eout_max = ex[n_e - 1];
    return d;
  }
};

} // namespace ndpp
