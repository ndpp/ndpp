// Energy-dependent secondary distributions: the tables of a distribution at
// every tabulated incoming energy, and their interpolation to an arbitrary
// incoming energy.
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
#include "twobody_tar.hpp"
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
// size of a table interpolated between them (zero for an empty set, whose
// offset array may be null)
NDPP_HD inline std::size_t max_pair_size(
  const std::size_t* offset, std::size_t n_tables)
{
  if (n_tables == 0)
    return 0;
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
// tabulated energy uses the interval below it)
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
// Mixture components
//==============================================================================

// One of the two tables that bound an incoming energy, as a component of
// their unit-base mixture. OpenMC samples data tabulated in incoming energy
// (continuous tabular, Kalbach-Mann and correlated) by choosing the lower
// table with probability 1 - f or the upper one with probability f, sampling
// the outgoing energy E' (and cosine) from that table, and mapping E'
// linearly from the table's domain [a_l, b_l] onto the interpolated domain
// [E_1, E_K] = (1 - f) [a_i, b_i] + f [a_i+1, b_i+1]. The distribution at Ein
// is therefore exactly the sum of the two tables, each mapped onto [E_1,
// E_K] with its density scaled by b_l - a_l over E_K - E_1 and by its
// probability; the cosine distributions (or Kalbach-Mann parameters) at each
// mapped outgoing energy are the table's own.
struct MixtureComponent {
  std::size_t l; // table index
  double weight; // probability of the table, 1 - f or f
  double E_1;    // interpolated domain
  double E_K;
};

// The component on side (0 lower, 1 upper) of the incoming energy interval
// holding Ein, for tables tabulated at energy with outgoing energy densities
// edist
NDPP_HD inline MixtureComponent mixture_component(const double* energy,
  std::size_t n_energy, const TabularSet& edist, double Ein, int side)
{
  const std::size_t i = energy_interval(energy, n_energy, Ein);
  const double f = interpolation_factor(Ein, energy[i], energy[i + 1]);
  const Tabular lo = edist[i], hi = edist[i + 1];
  MixtureComponent c;
  c.l = i + static_cast<std::size_t>(side);
  c.weight = side == 0 ? 1. - f : f;
  c.E_1 = (1. - f) * lo.x[0] + f * hi.x[0];
  c.E_K = (1. - f) * lo.x[lo.n - 1] + f * hi.x[hi.n - 1];
  return c;
}

// Map a table's outgoing energies x (n points, in place) from its own domain
// onto [c.E_1, c.E_K], scaling its density p (in place; may be null) so that
// it integrates to c.weight times its integral. Also maps the n_extra points
// of extra (in place; may be null) with the same map. A table or domain of
// zero width is left on its own domain, only weighted.
NDPP_HD inline void map_component(const MixtureComponent& c, double* x,
  double* p, std::size_t n, double* extra = nullptr, std::size_t n_extra = 0)
{
  const double x0 = x[0];
  const double width = x[n - 1] - x0;
  const double new_width = c.E_K - c.E_1;
  const bool mapped = width > 0. && new_width > 0.;
  const double scale = mapped ? new_width / width : 1.;
  if (mapped) {
    for (std::size_t k = 0; k < n; ++k)
      x[k] = c.E_1 + (x[k] - x0) * scale;
    for (std::size_t k = 0; k < n_extra; ++k)
      extra[k] = c.E_1 + (extra[k] - x0) * scale;
  }
  if (p) {
    for (std::size_t k = 0; k < n; ++k)
      p[k] *= c.weight / scale;
  }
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
  // This single interpolated distribution approximates the cosine
  // distributions between the tables; integration uses the exact mixture of
  // the two tables instead (component()).
  NDPP_HD KalbachMann at(double Ein, double* work) const
  {
    const std::size_t i = energy_interval(energy, n_energy, Ein);
    const double f = interpolation_factor(Ein, energy[i], energy[i + 1]);
    // The tabulated functions are interpolated without the guard against a
    // zero-width incoming energy interval
    const double f1 = (Ein - energy[i]) / (energy[i + 1] - energy[i]);
    return build(i, i + 1, f, f1, work);
  }

  // Component side (0 lower, 1 upper) of the mixture of the two tables that
  // bound Ein (MixtureComponent): the table mapped onto the interpolated
  // domain, its density weighted by its probability. The distribution at
  // Ein is the sum of the two components, which is how OpenMC samples it.
  // Uses work as at() does.
  NDPP_HD KalbachMann component(double Ein, int side, double* work) const
  {
    const MixtureComponent c =
      mixture_component(energy, n_energy, edist, Ein, side);
    KalbachMann d = build(c.l, c.l, 0., 0., work);
    const std::size_t ne = max_pair_size(edist.offset, n_energy);
    double* ex = work;
    double* ep = ex + ne;
    double* sx = ep + ne;
    map_component(c, ex, ep, d.edist.n, sx, d.slope.n);
    d.Eout_min = ex[0];
    d.Eout_max = ex[d.edist.n - 1];
    return d;
  }

private:
  // Unit-base interpolation between tables i_lo and i_hi with factors f
  // (densities) and f1 (slope and precompound fraction); with i_lo == i_hi,
  // a copy of that table
  NDPP_HD KalbachMann build(
    std::size_t i_lo, std::size_t i_hi, double f, double f1, double* work) const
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
    const std::size_t i = i_lo;

    const Tabular e_lo = edist[i];
    const std::size_t n_e =
      interpolate_tabular_unit_base(e_lo, edist[i_hi], f, ex, ep, scratch);
    const Tabulated1D s_lo = slope[i];
    const std::size_t n_s =
      interpolate_tabulated1d_unit_base(s_lo, slope[i_hi], f1, sx, sy, scratch);
    interpolate_tabulated1d_unit_base(
      precompound[i], precompound[i_hi], f1, px, py, scratch);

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

//==============================================================================
// Correlated angle-energy
//==============================================================================

// Correlated tabular data (ENDF law 61) at every tabulated incoming energy:
// an outgoing energy density per incoming energy, and a cosine distribution
// per tabulated outgoing energy of each. The cosine distributions of
// incoming energy i are tables mu_offset[i] .. mu_offset[i + 1] - 1 of mu;
// all are tabular (uniform ones given as two-point histograms) or all are
// discrete, as mu_type says.
struct CorrelatedTable {
  const double* energy;
  std::size_t n_energy;
  TabularSet edist;
  const std::size_t* mu_offset; // n_energy + 1 entries
  TabularSet mu;
  int mu_type;               // ADIST_TABULAR or ADIST_DISCRETE
  std::size_t max_mu_points; // largest number of points of a mu table

  // Most outgoing energies of an interpolated outgoing energy density
  NDPP_HD std::size_t max_eout() const
  {
    return max_pair_size(edist.offset, n_energy);
  }

  // Most points of an interpolated cosine distribution: interpolated in
  // outgoing energy in both incoming energy tables, then between them
  NDPP_HD std::size_t max_adist_points() const { return 4 * max_mu_points; }

  // Numbers of doubles and ints of workspace that at() needs
  NDPP_HD std::size_t workspace_size() const
  {
    const std::size_t ne = max_eout(), na = max_adist_points();
    return 2 * ne + 4 * (na / 2) + (ne > na ? ne : na) + 2 * ne * na;
  }
  NDPP_HD std::size_t int_workspace_size() const { return 3 * max_eout(); }

  // The distribution at incoming energy Ein (interpolate_corr). Its arrays
  // point into work and iwork, which need workspace_size() doubles and
  // int_workspace_size() ints and must outlive the returned view.
  // This single interpolated distribution approximates the cosine
  // distributions between the tables; integration uses the exact mixture of
  // the two tables instead (component()).
  NDPP_HD Correlated at(double Ein, double* work, int* iwork) const
  {
    const std::size_t i = energy_interval(energy, n_energy, Ein);
    return build(i, i + 1, interpolation_factor(Ein, energy[i], energy[i + 1]),
      work, iwork);
  }

  // Table l as it is tabulated (no interpolation). Uses work and iwork as
  // at() does.
  NDPP_HD Correlated table(std::size_t l, double* work, int* iwork) const
  {
    return build(l, l, 0., work, iwork);
  }

  // Component side (0 lower, 1 upper) of the mixture of the two tables that
  // bound Ein (MixtureComponent): the table mapped onto the interpolated
  // domain, its density weighted by its probability, with its own cosine
  // distributions. The distribution at Ein is the sum of the two
  // components, which is how OpenMC samples it. Uses work and iwork as at()
  // does.
  NDPP_HD Correlated component(
    double Ein, int side, double* work, int* iwork) const
  {
    const MixtureComponent c =
      mixture_component(energy, n_energy, edist, Ein, side);
    Correlated d = build(c.l, c.l, 0., work, iwork);
    double* ex = work;
    double* ep = ex + max_eout();
    map_component(c, ex, ep, d.edist.n);
    d.Eout_min = ex[0];
    d.Eout_max = ex[d.edist.n - 1];
    return d;
  }

private:
  // Unit-base interpolation between tables i_lo and i_hi with factor f; with
  // i_lo == i_hi, a copy of that table
  NDPP_HD Correlated build(std::size_t i_lo, std::size_t i_hi, double f,
    double* work, int* iwork) const
  {
    const std::size_t ne = max_eout(), na = max_adist_points();
    double* ex = work;
    double* ep = ex + ne;
    double* lo_x = ep + ne;
    double* lo_p = lo_x + na / 2;
    double* hi_x = lo_p + na / 2;
    double* hi_p = hi_x + na / 2;
    double* scratch = hi_p + na / 2;
    double* ax = scratch + (ne > na ? ne : na);
    double* ap = ax + ne * na;
    int* types = iwork;
    int* interps = types + ne;
    int* dims = interps + ne;

    // Outgoing energy density
    const std::size_t i = i_lo;
    const Tabular e_lo = edist[i], e_hi = edist[i_hi];
    const std::size_t n_e =
      interpolate_tabular_unit_base(e_lo, e_hi, f, ex, ep, scratch);

    // Outgoing energy domains of the two tables and of the interpolation
    const double dE_lo = e_lo.x[e_lo.n - 1] - e_lo.x[0];
    const double dE_hi = e_hi.x[e_hi.n - 1] - e_hi.x[0];
    const double dE = ex[n_e - 1] - ex[0];

    for (std::size_t k = 0; k < n_e; ++k) {
      // The same unit-base position in the lower and upper tables
      const double u = (ex[k] - ex[0]) / dE;
      const double E_lo = u * dE_lo + e_lo.x[0];
      const double E_hi = u * dE_hi + e_hi.x[0];
      const std::size_t j_lo = energy_interval(e_lo.x, e_lo.n, E_lo);
      const std::size_t j_hi = energy_interval(e_hi.x, e_hi.n, E_hi);
      const std::size_t m_lo = mu_offset[i] + j_lo;
      const std::size_t m_hi = mu_offset[i_hi] + j_hi;

      // Cosine distribution there in each table, then between the tables
      double* x = ax + k * na;
      double* p = ap + k * na;
      std::size_t n;
      if (mu_type == ADIST_DISCRETE) {
        const Tabular a = mu[m_lo], b = mu[m_lo + 1];
        const std::size_t n_lo = interpolate_discrete(a.x, a.p, a.n, b.x, b.p,
          b.n, interpolation_factor(E_lo, e_lo.x[j_lo], e_lo.x[j_lo + 1]), lo_x,
          lo_p);
        const Tabular c = mu[m_hi], d = mu[m_hi + 1];
        const std::size_t n_hi = interpolate_discrete(c.x, c.p, c.n, d.x, d.p,
          d.n, interpolation_factor(E_hi, e_hi.x[j_hi], e_hi.x[j_hi + 1]), hi_x,
          hi_p);
        n = interpolate_discrete(lo_x, lo_p, n_lo, hi_x, hi_p, n_hi, f, x, p);
        interps[k] = LINLIN;
      } else {
        const Tabular a = mu[m_lo];
        const std::size_t n_lo = interpolate_tabular_unit_base(a, mu[m_lo + 1],
          interpolation_factor(E_lo, e_lo.x[j_lo], e_lo.x[j_lo + 1]), lo_x,
          lo_p, scratch);
        const Tabular c = mu[m_hi];
        const std::size_t n_hi = interpolate_tabular_unit_base(c, mu[m_hi + 1],
          interpolation_factor(E_hi, e_hi.x[j_hi], e_hi.x[j_hi + 1]), hi_x,
          hi_p, scratch);
        n = interpolate_tabular_unit_base({lo_x, lo_p, n_lo, a.interpolation},
          {hi_x, hi_p, n_hi, c.interpolation}, f, x, p, scratch);
        interps[k] = a.interpolation;
      }
      types[k] = mu_type;
      dims[k] = static_cast<int>(n);
    }

    Correlated d;
    d.edist = {ex, ep, n_e, e_lo.interpolation};
    d.n_adists = n_e;
    d.max_points = na;
    d.adists_x = ax;
    d.adists_p = ap;
    d.adists_type = types;
    d.adists_interp = interps;
    d.adists_dim = dims;
    d.Eout_min = ex[0];
    d.Eout_max = ex[n_e - 1];
    return d;
  }
};

//==============================================================================
// Uncorrelated angle-energy
//==============================================================================

//==============================================================================
// Analytic outgoing energy distributions
//==============================================================================

// Maximum number of points of a linearized analytic energy distribution
inline constexpr std::size_t ANALYTIC_MAX_POINTS = 32768;

// Relative tolerance of the linearization
inline constexpr double ANALYTIC_TOLERANCE = 1e-5;

// Lower end of the linearization of a distribution starting at zero [eV]
inline constexpr double ANALYTIC_LOW_ENERGY = 1e-5;

// An analytic outgoing energy distribution (openmc.data.MaxwellEnergy,
// Evaporation, WattEnergy or GeneralEvaporation) whose parameters are
// functions of the incoming energy, on the outgoing energy domain
// [0, Ein - u]. In the lab frame the first three are integrated over each
// group in closed form (AnalyticSpectrum); in the center-of-mass frame, which
// evaluated data do not use for them, they are linearized at each incoming
// energy to a relative tolerance of ANALYTIC_TOLERANCE. A general
// evaporation spectrum, g(E'/theta(E)) / theta(E), is already piecewise in
// E' and is tabulated at the points of g directly.
struct AnalyticEnergy {
  enum Law : int {
    NONE = 0,
    MAXWELL = 1,
    EVAPORATION = 2,
    WATT = 3,
    GENERAL_EVAPORATION = 4
  };
  int law;
  Function1D theta; // theta (Maxwell, evaporation) or a (Watt) [eV]
  Function1D b;     // b (Watt) [1/eV]
  Tabulated1D g;    // g(x), x = E'/theta (general evaporation)
  double u;         // restriction energy [eV]

  // Whether the spectrum has a closed-form integral (AnalyticSpectrum)
  NDPP_HD bool has_closed_form() const
  {
    return law == MAXWELL || law == EVAPORATION || law == WATT;
  }

  // Doubles of workspace of linearize(): output and stack
  NDPP_HD static std::size_t workspace_size()
  {
    return 4 * ANALYTIC_MAX_POINTS;
  }

  // Density at Eout for incoming energy Ein, normalized over the outgoing
  // energy domain (the general evaporation density is g(Eout / theta) /
  // theta, normalized when g is)
  NDPP_HD double pdf(double Eout, double Ein) const
  {
    const double hi = dmax(Ein - u, 0.);
    if (!(Eout > 0. && Eout <= hi))
      return 0.;
    const double sqrt_pi = std::sqrt(PI);
    if (law == MAXWELL) {
      const double th = theta(Ein);
      const double x = (Ein - u) / th;
      const double norm =
        std::pow(th, 1.5) *
        (0.5 * sqrt_pi * std::erf(std::sqrt(x)) - std::sqrt(x) * std::exp(-x));
      return std::sqrt(Eout) / norm * std::exp(-Eout / th);
    } else if (law == EVAPORATION) {
      const double th = theta(Ein);
      const double x = (Ein - u) / th;
      const double norm = th * th * (1. - std::exp(-x) * (1. + x));
      return Eout / norm * std::exp(-Eout / th);
    } else if (law == GENERAL_EVAPORATION) {
      const double th = theta(Ein);
      return tabulated1d_scalar(g, Eout / th) / th;
    }
    const double a = theta(Ein);
    const double bb = b(Ein);
    const double x = (Ein - u) / a;
    const double root_x = std::sqrt(x);
    const double ab_4 = 0.25 * a * bb;
    const double root_ab_4 = std::sqrt(ab_4);
    const double norm =
      0.5 * a * std::sqrt(PI * a * bb / 4.) * std::exp(ab_4) *
        (std::erf(root_x - root_ab_4) + std::erf(root_x + root_ab_4)) -
      a * std::exp(-x) * std::sinh(std::sqrt(bb * (Ein - u)));
    return std::exp(-Eout / a) / norm * std::sinh(std::sqrt(bb * Eout));
  }

  // The general evaporation density at Ein as a tabular distribution with
  // g's interpolation law: g's points scaled by theta(Ein), cut at the top
  // of the outgoing energy domain and normalized to one over it. Its arrays
  // are the first 2 * ANALYTIC_MAX_POINTS doubles of work; it has no points
  // if g has more than ANALYTIC_MAX_POINTS - 1 or the domain is empty.
  NDPP_HD Tabular tabulate_general(double Ein, double* work) const
  {
    double* x_out = work;
    double* y_out = x_out + ANALYTIC_MAX_POINTS;
    Tabular t {x_out, y_out, 0, static_cast<int>(g.interpolation[0])};
    const double hi = dmax(Ein - u, 0.);
    const double th = theta(Ein);
    if (!(hi > 0.) || !(th > 0.) || g.n + 1 > ANALYTIC_MAX_POINTS)
      return t;
    std::size_t n = 0;
    for (std::size_t i = 0; i < g.n && g.x[i] * th < hi; ++i) {
      x_out[n] = g.x[i] * th;
      y_out[n] = g.y[i] / th;
      ++n;
    }
    // Cut g at the top of the domain, if it reaches past it
    if (n > 0 && x_out[n - 1] < hi && hi < g.x[g.n - 1] * th) {
      x_out[n] = hi;
      y_out[n] = tabulated1d_scalar(g, hi / th) / th;
      ++n;
    }
    if (n < 2)
      return t;
    t.n = n;
    const double total = tabular_integral(t, x_out[0], x_out[n - 1]);
    if (!(total > 0.)) {
      t.n = 0;
      return t;
    }
    for (std::size_t i = 0; i < n; ++i)
      y_out[i] /= total;
    return t;
  }

  // Linearize the density at Ein into a linear-linear tabular distribution
  // whose arrays are the first 2 * ANALYTIC_MAX_POINTS doubles of work, as
  // openmc.data.linearize from the ends of the outgoing energy domain.
  // Returns a distribution with no points if the linearization needs more
  // than ANALYTIC_MAX_POINTS points or meets a zero density at a midpoint
  // (where the relative error is undefined).
  NDPP_HD Tabular linearize(double Ein, double* work) const
  {
    if (law == GENERAL_EVAPORATION)
      return tabulate_general(Ein, work);
    double* x_out = work;
    double* y_out = x_out + ANALYTIC_MAX_POINTS;
    double* x_stack = y_out + ANALYTIC_MAX_POINTS;
    double* y_stack = x_stack + ANALYTIC_MAX_POINTS;
    Tabular t {x_out, y_out, 0, LINLIN};

    const double lo = ANALYTIC_LOW_ENERGY;
    const double hi = dmax(Ein - u, 0.);
    if (hi <= lo) {
      // No outgoing energies: a zero density on a tiny interval
      x_out[0] = lo;
      x_out[1] = lo * (1. + 1.e-8);
      y_out[0] = 0.;
      y_out[1] = 0.;
      t.n = 2;
      return t;
    }

    // The stack holds the points still to check, the lowest energy last
    std::size_t n_stack = 2, n_out = 0;
    x_stack[0] = hi;
    y_stack[0] = pdf(hi, Ein);
    x_stack[1] = lo;
    y_stack[1] = pdf(lo, Ein);
    while (true) {
      const double x_high = x_stack[n_stack - 2], x_low = x_stack[n_stack - 1];
      const double y_high = y_stack[n_stack - 2], y_low = y_stack[n_stack - 1];
      const double x_mid = 0.5 * (x_low + x_high);
      const double y_mid = pdf(x_mid, Ein);
      const double y_interp =
        y_low + (y_high - y_low) / (x_high - x_low) * (x_mid - x_low);
      if (y_mid == 0.)
        return t;
      const double error = std::fabs((y_interp - y_mid) / y_mid);
      if (error > ANALYTIC_TOLERANCE) {
        if (n_stack == ANALYTIC_MAX_POINTS)
          return t;
        // Insert the midpoint below the top of the stack
        x_stack[n_stack] = x_low;
        y_stack[n_stack] = y_low;
        x_stack[n_stack - 1] = x_mid;
        y_stack[n_stack - 1] = y_mid;
        ++n_stack;
      } else {
        if (n_out == ANALYTIC_MAX_POINTS - 1)
          return t;
        x_out[n_out] = x_low;
        y_out[n_out] = y_low;
        ++n_out;
        --n_stack;
        if (n_stack == 1)
          break;
      }
    }
    x_out[n_out] = x_stack[0];
    y_out[n_out] = y_stack[0];
    t.n = n_out + 1;
    return t;
  }
};

// Uncorrelated data at every tabulated incoming energy: tabular outgoing
// energy densities (openmc.data.ContinuousTabular) and tabular cosine
// densities (openmc.data.AngleDistribution, with uniform tables given as
// two-point histograms), each on its own incoming energy grid. Without
// cosine tables (n_angle_energy == 0) scattering is isotropic.
struct UncorrelatedTable {
  AnalyticEnergy analytic;     // used instead of the tables unless law is NONE
  const double* energy_energy; // incoming energies of the energy tables
  std::size_t n_energy_energy;
  TabularSet edist;
  bool energy_histogram; // histogram in incoming energy: use the lower table
  const double* angle_energy; // incoming energies of the cosine tables
  std::size_t n_angle_energy;
  TabularSet adist;

  // Number of doubles of workspace that at() needs
  NDPP_HD std::size_t workspace_size() const
  {
    const std::size_t na =
      n_angle_energy > 0 ? max_pair_size(adist.offset, n_angle_energy) : 2;
    // Analytic spectra have no energy tables
    if (analytic.law != AnalyticEnergy::NONE)
      return AnalyticEnergy::workspace_size() + 3 * na;
    const std::size_t ne = max_pair_size(edist.offset, n_energy_energy);
    return 3 * ne + 3 * na;
  }

  // The distribution at incoming energy Ein (interpolate_uncorr). Its arrays
  // point into the tables and into work, which needs workspace_size()
  // doubles and must outlive the returned view. With lab (lab-frame data
  // only), a Maxwell, evaporation or Watt spectrum is not linearized: the
  // distribution carries it as an AnalyticSpectrum, integrated exactly over
  // each group, and has no edist points.
  NDPP_HD Uncorrelated at(double Ein, double* work, bool lab = false) const
  {
    const std::size_t na =
      n_angle_energy > 0 ? max_pair_size(adist.offset, n_angle_energy) : 2;
    const bool is_analytic = analytic.law != AnalyticEnergy::NONE;
    const std::size_t ne =
      is_analytic ? 0 : max_pair_size(edist.offset, n_energy_energy);
    double* ex = work;
    double* ep = ex + ne;
    double* e_scratch = ep + ne;
    double* ax =
      is_analytic ? work + AnalyticEnergy::workspace_size() : e_scratch + ne;
    double* ap = ax + na;
    double* a_scratch = ap + na;

    Uncorrelated d;
    const bool exact = lab && analytic.has_closed_form();
    if (exact) {
      d.spectrum.set(analytic.law, analytic.theta(Ein),
        analytic.law == AnalyticEnergy::WATT ? analytic.b(Ein) : 0.,
        Ein - analytic.u);
    } else if (is_analytic) {
      // A distribution with no points marks a failed linearization
      d.edist = analytic.linearize(Ein, work);
      if (d.edist.n == 0)
        return d;
    } else if (energy_histogram) {
      const std::size_t i =
        energy_interval(energy_energy, n_energy_energy, Ein);
      d.edist = edist[i];
    } else {
      const std::size_t i =
        energy_interval(energy_energy, n_energy_energy, Ein);
      const Tabular lo = edist[i];
      const std::size_t n = interpolate_tabular_unit_base(lo, edist[i + 1],
        interpolation_factor(Ein, energy_energy[i], energy_energy[i + 1]), ex,
        ep, e_scratch);
      d.edist = {ex, ep, n, lo.interpolation};
    }

    if (n_angle_energy > 0) {
      const std::size_t j = energy_interval(angle_energy, n_angle_energy, Ein);
      const Tabular lo = adist[j];
      const std::size_t n = interpolate_tabular_unit_base(lo, adist[j + 1],
        interpolation_factor(Ein, angle_energy[j], angle_energy[j + 1]), ax, ap,
        a_scratch);
      d.adist = {ax, ap, n, lo.interpolation};
    } else {
      // Isotropic: a two-point histogram on [-1, 1]
      ax[0] = -1.;
      ax[1] = 1.;
      ap[0] = 0.5;
      ap[1] = 0.5;
      d.adist = {ax, ap, 2, HISTOGRAM};
    }
    if (exact) {
      d.Eout_min = 0.;
      d.Eout_max = d.spectrum.Emax;
    } else {
      d.Eout_min = d.edist.x[0];
      d.Eout_max = d.edist.x[d.edist.n - 1];
    }
    return d;
  }
};

//==============================================================================
// Two-body scattering from a target at rest
//==============================================================================

// Two-body scattering (elastic or discrete level inelastic) with tabular or
// uniform center-of-mass cosine densities at a set of incoming energies, or
// none (n_energy == 0) for isotropic scattering
struct TwoBodyTARTable {
  const double* energy;
  std::size_t n_energy;
  TabularSet adist;
  double awr;
  double q_value;

  // Number of doubles of workspace that at() needs
  NDPP_HD std::size_t workspace_size() const
  {
    return 3 * (n_energy > 0 ? max_pair_size(adist.offset, n_energy) : 2);
  }

  // The distribution at incoming energy Ein. Its
  // arrays point into work, which needs workspace_size() doubles and must
  // outlive the returned view.
  NDPP_HD TwoBodyTAR at(double Ein, double* work) const
  {
    const std::size_t na =
      n_energy > 0 ? max_pair_size(adist.offset, n_energy) : 2;
    double* ax = work;
    double* ap = ax + na;
    double* scratch = ap + na;

    TwoBodyTAR d;
    if (n_energy > 0) {
      const std::size_t j = energy_interval(energy, n_energy, Ein);
      const Tabular lo = adist[j];
      const std::size_t n = interpolate_tabular_unit_base(lo, adist[j + 1],
        interpolation_factor(Ein, energy[j], energy[j + 1]), ax, ap, scratch);
      d.adist = {ax, ap, n, lo.interpolation};
    } else {
      ax[0] = -1.;
      ax[1] = 1.;
      ap[0] = 0.5;
      ap[1] = 0.5;
      d.adist = {ax, ap, 2, HISTOGRAM};
    }
    d.awr = awr;
    d.R = awr * std::sqrt((1. + q_value * (awr + 1.) / (awr * Ein)));
    return d;
  }
};

//==============================================================================
// N-body phase space
//==============================================================================

// N-body phase space (ENDF law 6), whose parameters depend on the incoming
// energy through the kinematics only
struct NBodyTable {
  double total_mass; // total mass of the particles, in neutron masses
  double awr;
  double q_value;
  int n_particles; // 3, 4, or 5

  // The distribution at incoming energy Ein
  NDPP_HD NBody at(double Ein) const
  {
    const double Ap = total_mass;
    NBody d;
    d.Emax = (Ap - 1.) / Ap * (awr / (awr + 1.) * Ein + q_value);
    d.Estar = Ein * (1. / (awr + 1.));
    if (n_particles == 3) {
      d.C = 4. / (PI * (d.Emax * d.Emax));
      d.exponent = 0.5;
    } else if (n_particles == 4) {
      d.C = 105. / (32. * std::sqrt(std::pow(d.Emax, 7.)));
      d.exponent = 2.;
    } else {
      d.C = 256. / (14. * PI * std::pow(d.Emax, 5.));
      d.exponent = 3.5;
    }
    d.Eout_min = 0.;
    d.Eout_max = d.Emax;
    return d;
  }
};

} // namespace ndpp
