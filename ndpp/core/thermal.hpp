// Thermal scattering (S(alpha,beta)) results at an incoming energy.
//
// A ThermalTable holds the inelastic data of one temperature, either as
// discrete equiprobable outgoing energies and cosines or as continuous
// (correlated) energy-angle tables, and the elastic components (coherent
// Bragg edges, or incoherent discrete or analytic cosines).
#pragma once

#include "common.hpp"
#include "interp.hpp"
#include "reaction.hpp"
#include "special.hpp"
#include "unitbase.hpp"

namespace ndpp {

// Like numpy.searchsorted(a[lo:hi], x, side='left'), offset by lo
NDPP_HD inline std::size_t bisect_left(
  const double* a, double x, std::size_t lo, std::size_t hi)
{
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (a[mid] < x) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  return lo;
}

//==============================================================================
// Elastic components
//==============================================================================

// Lab cosine bin of a cosine, with a cosine on the upper boundary of the
// last bin (mu = 1) in that bin
NDPP_HD inline int clipped_bin(const Settings& s, double mu)
{
  int k = static_cast<int>(bisect(s.mus, mu, 0, s.n_mus)) - 1;
  const int na = s.n_mus - 1;
  return k < 0 ? 0 : (k > na - 1 ? na - 1 : k);
}

//==============================================================================
// Smeared discrete cosines
//==============================================================================

// Below this width, the moments of a smeared cosine are found by quadrature
// rather than from the antiderivatives of the Legendre polynomials, whose
// difference cancels
inline constexpr double SMEAR_QUADRATURE_WIDTH = 1e-3;

// Legendre polynomials P_0 .. P_n at x into p (n + 1 values)
NDPP_HD inline void legendre_values(int n, double x, double* p)
{
  p[0] = 1.;
  if (n >= 1)
    p[1] = x;
  for (int l = 2; l <= n; ++l)
    p[l] = ((2 * l - 1) * x * p[l - 1] - (l - 1) * p[l - 2]) / l;
}

// Width of the interval over which OpenMC smears cosine k of the n
// equiprobable cosines mu (sorted): the smaller of the distances to its
// neighbors, with mirror images of the first and last cosines in -1 and 1
// standing in for the missing neighbors (IncoherentElasticAEDiscrete and
// IncoherentInelasticAE). The cosine is then uniform on [mu_k - h/2,
// mu_k + h/2], which stays within [-1, 1].
NDPP_HD inline double smear_width(const double* mu, int n, int k)
{
  const double left = k == 0 ? 2. * (mu[0] + 1.) : mu[k] - mu[k - 1];
  const double right = k == n - 1 ? 2. * (1. - mu[n - 1]) : mu[k + 1] - mu[k];
  return dmax(0., dmin(left, right));
}

// Add w times the Legendre moments (or lab cosine bin probabilities) of a
// cosine uniform on [mu - h/2, mu + h/2] (for h = 0, the cosine mu itself)
// to out (n_angle values)
NDPP_HD inline void add_smeared_cosine(
  const Settings& s, double mu, double h, double w, double* out)
{
  const int na = s.n_angle();
  const double a = mu - 0.5 * h, b = mu + 0.5 * h;
  if (!s.legendre) {
    if (!(h > 0.)) {
      out[clipped_bin(s, mu)] += w;
      return;
    }
    for (int k = 0; k < na; ++k) {
      const double lo = dmax(a, s.mus[k]), hi = dmin(b, s.mus[k + 1]);
      if (hi > lo)
        out[k] += w * (hi - lo) / h;
    }
    return;
  }
  double pa[MAX_ANGULAR + 2], pb[MAX_ANGULAR + 2];
  if (h < SMEAR_QUADRATURE_WIDTH) {
    // Gauss-Legendre quadrature, exact for these polynomials
    for (int q = 0; q < N_QUAD; ++q) {
      legendre_values(na - 1, a + h * GL20_X[q], pa);
      for (int l = 0; l < na; ++l)
        out[l] += w * GL20_W[q] * pa[l];
    }
    return;
  }
  // The integral of P_l is (P_l+1 - P_l-1) / (2l + 1)
  legendre_values(na, a, pa);
  legendre_values(na, b, pb);
  out[0] += w;
  for (int l = 1; l < na; ++l) {
    out[l] += w * ((pb[l + 1] - pb[l - 1]) - (pa[l + 1] - pa[l - 1])) /
              ((2 * l + 1) * h);
  }
}

// One elastic component of a thermal scattering table, with its cross
// section (see ndpp.thermal.sab_elastic_parts)
struct ThermalElastic {
  enum Kind : int {
    COHERENT = 0,            // Bragg edges (openmc.data.CoherentElasticAE)
    INCOHERENT_DISCRETE = 1, // equiprobable cosines versus incoming energy
    INCOHERENT = 2           // the analytic angular distribution
  };
  int kind;

  // COHERENT: Bragg edges [eV] and cumulative structure factors
  // [eV-b] (openmc.data.CoherentElastic)
  const double* bragg_edges;
  const double* factors;
  int n_bragg;

  // INCOHERENT_DISCRETE and INCOHERENT: the cross section, either tabulated
  // or (INCOHERENT only, xs_analytic) openmc.data.IncoherentElastic
  Tabulated1D xs;
  bool xs_analytic;
  double bound_xs;        // characteristic bound cross section [b]
  double xs_debye_waller; // Debye-Waller integral of the cross section [1/eV]

  // INCOHERENT_DISCRETE: cosines indexed by [xs.x index, cosine]
  const double* mu_out;
  int n_mu;

  // INCOHERENT: Debye-Waller integral of the distribution [1/eV] and the
  // Gauss-Legendre rule of the Legendre moments (ndpp.thermal.IE_POINTS and
  // IE_WEIGHTS)
  double debye_waller;
  const double* gl_x;
  const double* gl_w;
  int n_gl;

  // Values of scratch space needed by moments()
  NDPP_HD int workspace_size() const
  {
    switch (kind) {
    case COHERENT:
      return 3 * n_bragg;
    case INCOHERENT_DISCRETE:
      return 2 * n_mu;
    default:
      return n_gl;
    }
  }

  // Cross section-weighted moments (or bin values) of the component at Ein
  // into out (n_angle values, overwritten); returns an EvalStatus
  NDPP_HD int moments(
    double Ein, const Settings& s, double* work, double* out) const
  {
    const int na = s.n_angle();
    for (int l = 0; l < na; ++l)
      out[l] = 0.;
    switch (kind) {
    case COHERENT:
      coherent(Ein, s, work, out);
      return EVAL_OK;
    case INCOHERENT_DISCRETE:
      incoherent_discrete(Ein, s, work, out);
      return EVAL_OK;
    default:
      incoherent(Ein, s, work, out);
      return EVAL_OK;
    }
  }

private:
  // Coherent elastic scattering: each Bragg edge below Ein scatters to the
  // lab cosine 1 - 2 E_i / Ein without a change of energy
  NDPP_HD void coherent(
    double Ein, const Settings& s, double* work, double* out) const
  {
    // The kept cosines and their weights
    double* mu = work;
    double* b = work + n_bragg;
    int n = 0;
    for (int i = 0; i < n_bragg; ++i) {
      const double mu_i = 1. - 2. * bragg_edges[i] / Ein;
      if (mu_i >= -1.) {
        const double s_i = factors[i] - (i == 0 ? 0. : factors[i - 1]);
        mu[n] = mu_i;
        b[n] = s_i / Ein;
        ++n;
      }
    }
    if (n == 0)
      return;
    if (s.legendre) {
      double* terms = work + 2 * n_bragg;
      for (int l = 0; l <= s.order; ++l) {
        for (int i = 0; i < n; ++i)
          terms[i] = eval_legendre(l, mu[i]) * b[i];
        out[l] = pairwise_sum(terms, n);
      }
    } else {
      for (int i = 0; i < n; ++i)
        out[clipped_bin(s, mu[i])] += b[i];
    }
  }

  // Discrete incoherent elastic scattering: equiprobable cosines,
  // interpolated linearly between the tabulated incoming energies, each
  // smeared uniformly over the smaller of the gaps to its neighbors as
  // OpenMC samples them (smear_width)
  NDPP_HD void incoherent_discrete(
    double Ein, const Settings& s, double* work, double* out) const
  {
    const std::size_t ne = xs.n;
    if (Ein < xs.x[0] || Ein > xs.x[ne - 1])
      return;
    std::size_t j = bisect(xs.x, Ein, 0, ne) - 1;
    if (j > ne - 2)
      j = ne - 2;
    const double f = (Ein - xs.x[j]) / (xs.x[j + 1] - xs.x[j]);
    double* mus = work;
    for (int u = 0; u < n_mu; ++u)
      mus[u] = (1. - f) * mu_out[j * n_mu + u] + f * mu_out[(j + 1) * n_mu + u];
    const double wgt = 1.0 / static_cast<double>(n_mu);
    for (int u = 0; u < n_mu; ++u)
      add_smeared_cosine(s, mus[u], smear_width(mus, n_mu, u), wgt, out);
    const double x = tabulated1d_scalar(xs, Ein);
    for (int l = 0; l < s.n_angle(); ++l)
      out[l] = out[l] * x;
  }

  // Cross section of an INCOHERENT component, as
  // openmc.data.IncoherentElastic.__call__ when it is analytic
  NDPP_HD double incoherent_xs(double E) const
  {
    if (!xs_analytic)
      return tabulated1d_scalar(xs, E);
    const double W = xs_debye_waller;
    return bound_xs / 2.0 * (1 - std::exp(-4 * E * W)) / (2 * E * W);
  }

  // Analytic incoherent elastic scattering: cosine density proportional to
  // exp(-2 Ein W (1 - mu))
  NDPP_HD void incoherent(
    double Ein, const Settings& s, double* work, double* out) const
  {
    const int na = s.n_angle();
    const double a = 2. * Ein * debye_waller;
    if (a <= 0.) {
      // Isotropic limit
      if (s.legendre) {
        out[0] = 1.;
      } else {
        for (int k = 0; k < na; ++k)
          out[k] = (s.mus[k + 1] - s.mus[k]) / 2.;
      }
    } else {
      // Normalized PDF: a exp(a (mu - 1)) / (1 - exp(-2a))
      const double norm = -std::expm1(-2. * a);
      if (s.legendre) {
        double* terms = work;
        for (int l = 0; l < na; ++l) {
          for (int i = 0; i < n_gl; ++i) {
            const double p = a * std::exp(a * (gl_x[i] - 1.)) / norm;
            terms[i] = gl_w[i] * p * eval_legendre(l, gl_x[i]);
          }
          out[l] = pairwise_sum(terms, n_gl);
        }
      } else {
        for (int k = 0; k < na; ++k)
          out[k] = (std::exp(a * (s.mus[k + 1] - 1.)) -
                     std::exp(a * (s.mus[k] - 1.))) /
                   norm;
      }
    }
    const double x = incoherent_xs(Ein);
    for (int l = 0; l < na; ++l)
      out[l] = out[l] * x;
  }
};

//==============================================================================
// Thermal scattering tables
//==============================================================================

// The thermal scattering data of one temperature
struct ThermalTable {
  // Inelastic cross section, tabulated on the incoming energies of the
  // discrete data
  Tabulated1D inelastic_xs;
  bool continuous;

  // Discrete inelastic data: outgoing
  // energies [eV] indexed by [incoming energy, outgoing energy], cosines by
  // [incoming energy, outgoing energy, cosine], and the weight of each
  // outgoing energy divided by the number of cosines
  const double* Eout_data;
  const double* mu_data;
  const double* wgt;
  int n_eout;
  int n_mu;

  // Continuous inelastic data: the tabulated incoming energies [eV], whether
  // the nearest table is used between them (else the results of the two
  // bounding tables are interpolated linearly), and the energy-angle tables
  // (a linear-linear outgoing energy density at each tabulated incoming
  // energy, with equiprobable discrete cosines at each outgoing energy)
  const double* energy;
  int n_table;
  bool nearest;
  CorrelatedTable distribution;

  // Elastic components, used below energy_max [eV]
  const ThermalElastic* elastic;
  int n_elastic;
  double energy_max;

  NDPP_HD int n_angle(const Settings& s) const { return s.n_angle(); }
  NDPP_HD bool legendre(const Settings& s) const { return s.legendre; }

  NDPP_HD std::size_t workspace_size(const Settings& s) const
  {
    std::size_t m = 0;
    for (int c = 0; c < n_elastic; ++c) {
      const std::size_t w = elastic[c].workspace_size();
      if (w > m)
        m = w;
    }
    const std::size_t na = static_cast<std::size_t>(s.n_angle());
    // Elastic row and one component's moments, or the discrete cosines
    const std::size_t inel = static_cast<std::size_t>(n_mu);
    const std::size_t elastic_size = 2 * na + (m > inel ? m : inel);
    // Continuous data: the mapped group boundaries, or the results of the
    // upper table
    const std::size_t ng = static_cast<std::size_t>(s.n_groups());
    const std::size_t table_size =
      continuous ? static_cast<std::size_t>(s.n_edges) + ng * na : 0;
    return elastic_size > table_size ? elastic_size : table_size;
  }
  NDPP_HD std::size_t int_workspace_size() const { return 0; }

  // Results at Ein into out (n_groups x n_angle values): the sum of the
  // inelastic and elastic components
  NDPP_HD int evaluate(
    double Ein, const Settings& s, double* work, int*, double* out) const
  {
    const int ng = s.n_groups(), na = s.n_angle(), n = ng * na;
    for (int i = 0; i < n; ++i)
      out[i] = 0.;

    double* row = work;
    double* part = work + na;
    double* scratch = work + 2 * na;

    // The inelastic part is written into out before the workspace is used
    // for the elastic components
    int status;
    if (!continuous) {
      status = inelastic_discrete(Ein, s, scratch, out);
    } else if (nearest) {
      status = inelastic_nearest(Ein, s, work, out);
    } else {
      status = inelastic_linear(Ein, s, work, out);
    }
    if (status != EVAL_OK || n_elastic == 0)
      return status;

    // Elastic scattering keeps the incoming energy, so it all lands in the
    // group of Ein (the lower one on a boundary)
    if (Ein > energy_max || Ein < s.Eouts[0] || Ein > s.Eouts[ng])
      return EVAL_OK;
    long g = static_cast<long>(bisect_left(s.Eouts, Ein, 0, ng + 1)) - 1;
    if (g < 0)
      g = 0;
    for (int l = 0; l < na; ++l)
      row[l] = 0.;
    for (int c = 0; c < n_elastic; ++c) {
      const int st = elastic[c].moments(Ein, s, scratch, part);
      if (st != EVAL_OK)
        return st;
      for (int l = 0; l < na; ++l)
        row[l] += part[l];
    }
    for (int l = 0; l < na; ++l)
      out[g * na + l] = out[g * na + l] + row[l];
    return EVAL_OK;
  }

private:
  // Continuous inelastic data with the nearest table, as OpenMC samples it
  // (IncoherentInelasticAE): the outgoing energy E' is sampled from the
  // table of the tabulated incoming energy E_l nearest to Ein (the lower one
  // at a midpoint), and then moved to Ein by
  //
  //   E = E' + (Ein - E_l)                 for E' >= E_l / 2,
  //   E = E' (2 Ein / E_l - 1)             for E' <  E_l / 2.
  //
  // The two branches meet at E = Ein - E_l / 2, and the map increases with
  // E' when Ein > E_l / 2 (else the lower branch gives E <= 0, below every
  // group). So the group probabilities and moments at Ein are those of
  // table l integrated between the group boundaries mapped back to E'
  // (integrate_table). The results are normalized so that the P0 moments
  // (or all bins) sum to one.
  NDPP_HD int inelastic_nearest(
    double Ein, const Settings& s, double* work, double* out) const
  {
    long l;
    if (Ein <= energy[0]) {
      l = 0;
    } else if (Ein >= energy[n_table - 1]) {
      l = n_table - 1;
    } else {
      const long i = static_cast<long>(bisect(energy, Ein, 0, n_table)) - 1;
      const double f = (Ein - energy[i]) / (energy[i + 1] - energy[i]);
      l = f > 0.5 ? i + 1 : i;
    }
    const double E_l = energy[l];

    double* edges = work;
    const double scale = 2. * Ein / E_l - 1.;
    const double knee = Ein - 0.5 * E_l;
    for (int g = 0; g < s.n_edges; ++g) {
      const double E = s.Eouts[g];
      edges[g] = (E < knee && scale > 0.) ? E / scale : E - (Ein - E_l);
    }
    integrate_table(static_cast<std::size_t>(l), edges, s, out);
    normalize(s, tabulated1d_scalar(inelastic_xs, Ein), out);
    return EVAL_OK;
  }

  // Continuous inelastic data between the tabulated incoming energies,
  // interpolated linearly between the normalized results of the bounding
  // tables (the legacy Fortran NDPP's treatment)
  NDPP_HD int inelastic_linear(
    double Ein, const Settings& s, double* work, double* out) const
  {
    const int n = s.n_groups() * s.n_angle();
    long i;
    double f;
    if (Ein <= energy[0]) {
      i = 0;
      f = 0.;
    } else if (Ein >= energy[n_table - 1]) {
      i = n_table - 2;
      f = 1.;
    } else {
      i = static_cast<long>(bisect(energy, Ein, 0, n_table)) - 1;
      f = (Ein - energy[i]) / (energy[i + 1] - energy[i]);
    }
    double* hi = work + s.n_edges;
    for (int k = 0; k < n; ++k)
      hi[k] = 0.;
    integrate_table(static_cast<std::size_t>(i), s.Eouts, s, out);
    integrate_table(static_cast<std::size_t>(i + 1), s.Eouts, s, hi);
    normalize(s, 1., out);
    normalize(s, 1., hi);
    const double x = tabulated1d_scalar(inelastic_xs, Ein);
    for (int k = 0; k < n; ++k)
      out[k] = ((1. - f) * out[k] + f * hi[k]) * x;
    return EVAL_OK;
  }

  // Scale results so that their P0 moments (or all bins) sum to x
  NDPP_HD static void normalize(const Settings& s, double x, double* out)
  {
    const int ng = s.n_groups(), na = s.n_angle(), n = ng * na;
    const double total =
      s.legendre ? pairwise_sum(out, ng, na) : pairwise_sum(out, n);
    const double c = total > 0. ? x / total : 0.;
    for (int k = 0; k < n; ++k)
      out[k] *= c;
  }

  // Add the group-wise moments (or lab cosine bins) of continuous table l,
  // between group boundaries edges given in its outgoing energy E', to out.
  // This follows how OpenMC samples the table (IncoherentInelasticAE): an
  // outgoing energy bin j is chosen and E' sampled in it from the
  // linear-linear density, with f in [0, 1] its fraction of the bin's
  // probability; then cosine k of n equiprobable ones is chosen, its value
  // interpolated between the bin's two outgoing energies with f, and the
  // result smeared uniformly over the smaller of the gaps to its
  // (interpolated) neighbors (smear_width). Within a bin, the probability of
  // E' in [a, b] is the change of f, so each group is an integral over f,
  // done with Gauss-Legendre quadrature between the breaks of the
  // integrand.
  NDPP_HD void integrate_table(
    std::size_t l, const double* edges, const Settings& s, double* out) const
  {
    const Tabular e = distribution.edist[l];
    const std::size_t m0 = distribution.mu_offset[l];
    const int na = s.n_angle();
    for (std::size_t j = 0; j + 1 < e.n; ++j) {
      const double x0 = e.x[j], x1 = e.x[j + 1];
      const double p0 = e.p[j], p1 = e.p[j + 1];
      const double dx = x1 - x0;
      const double dc = 0.5 * (p0 + p1) * dx;
      if (!(dx > 0.) || !(dc > 0.))
        continue;
      const double slope = (p1 - p0) / dx;
      const Tabular mu_lo = distribution.mu[m0 + j];
      const Tabular mu_hi = distribution.mu[m0 + j + 1];
      const int n_mu = static_cast<int>(mu_lo.n < mu_hi.n ? mu_lo.n : mu_hi.n);
      if (n_mu == 0)
        continue;
      for (int g = 0; g < s.n_edges - 1; ++g) {
        const double a = dmax(edges[g], x0), b = dmin(edges[g + 1], x1);
        if (!(b > a))
          continue;
        const double ta = a - x0, tb = b - x0;
        const double fa = (p0 * ta + 0.5 * slope * ta * ta) / dc;
        const double fb = (p0 * tb + 0.5 * slope * tb * tb) / dc;
        for (int k = 0; k < n_mu; ++k) {
          integrate_cosine(mu_lo.x, mu_hi.x, n_mu, k, dmax(fa, 0.),
            dmin(fb, 1.), dc / n_mu, s, out + g * na);
        }
      }
    }
  }

  // Add w times the integral over f in [fa, fb] of the moments of cosine k
  // of n, interpolated with f between mu_lo and mu_hi and smeared
  // (integrate_table), to row. The smearing width is the smaller of two
  // gaps that are linear in f, so the integrand has a kink where they are
  // equal; for lab cosine bins, it also has kinks where an end of the
  // smearing interval crosses a bin boundary. Between these breaks the
  // integrand is smooth and GL20 quadrature is accurate to round-off.
  NDPP_HD static void integrate_cosine(const double* mu_lo,
    const double* mu_hi, int n, int k, double fa, double fb, double w,
    const Settings& s, double* row)
  {
    if (!(fb > fa))
      return;
    // Cosine k and its gaps at f = 0 and f = 1
    auto gap_left = [&](const double* mu) {
      return k == 0 ? 2. * (mu[0] + 1.) : mu[k] - mu[k - 1];
    };
    auto gap_right = [&](const double* mu) {
      return k == n - 1 ? 2. * (1. - mu[n - 1]) : mu[k + 1] - mu[k];
    };
    const double m0 = mu_lo[k], m1 = mu_hi[k];
    const double L0 = gap_left(mu_lo), L1 = gap_left(mu_hi);
    const double R0 = gap_right(mu_lo), R1 = gap_right(mu_hi);

    // Breaks of the integrand, sorted
    constexpr int MAX_BREAKS = 2 * MAX_ANGULAR + 6;
    double breaks[MAX_BREAKS];
    int nb = 0;
    breaks[nb++] = fa;
    breaks[nb++] = fb;
    auto add_break = [&](double f) {
      if (f > fa && f < fb && nb < MAX_BREAKS)
        breaks[nb++] = f;
    };
    // Where the two gaps are equal
    const double dg = (L1 - L0) - (R1 - R0);
    if (dg != 0.)
      add_break((R0 - L0) / dg);
    if (!s.legendre) {
      // Where an end of the smearing interval, mu -/+ h/2 with h the left or
      // right gap, crosses a bin boundary (only crossings with the gap in
      // use matter, but extra breaks are harmless)
      for (int i = 1; i < s.n_mus - 1; ++i) {
        const double c = s.mus[i];
        for (int side = 0; side < 2; ++side) {
          const double h0 = side == 0 ? L0 : R0, h1 = side == 0 ? L1 : R1;
          for (int sign = -1; sign <= 1; sign += 2) {
            // m(f) + sign h(f) / 2 = c
            const double v0 = m0 + 0.5 * sign * h0 - c;
            const double v1 = m1 + 0.5 * sign * h1 - c;
            if (v0 != v1)
              add_break(v0 / (v0 - v1));
          }
        }
      }
    }
    for (int i = 1; i < nb; ++i) {
      const double v = breaks[i];
      int j = i;
      while (j > 0 && breaks[j - 1] > v) {
        breaks[j] = breaks[j - 1];
        --j;
      }
      breaks[j] = v;
    }

    for (int i = 0; i + 1 < nb; ++i) {
      const double f0 = breaks[i], df = breaks[i + 1] - f0;
      if (!(df > 0.))
        continue;
      for (int q = 0; q < N_QUAD; ++q) {
        const double f = f0 + GL20_X[q] * df;
        const double mu = (1. - f) * m0 + f * m1;
        const double h = dmax(
          0., dmin((1. - f) * L0 + f * L1, (1. - f) * R0 + f * R1));
        add_smeared_cosine(s, mu, h, w * df * GL20_W[q], row);
      }
    }
  }

  // Discrete inelastic data: outgoing energies and cosines interpolated
  // linearly between the tabulated incoming energies
  NDPP_HD int inelastic_discrete(
    double Ein, const Settings& s, double* mus, double* out) const
  {
    const long ne = static_cast<long>(inelastic_xs.n);
    const double* x = inelastic_xs.x;
    if (Ein < x[0] || Ein > x[ne - 1])
      return EVAL_OK;

    // The interval holding Ein (the interval below a tabulated energy, and
    // the first one at the first point)
    long j = static_cast<long>(bisect_left(x, Ein, 0, ne)) - 1;
    const long j0 = j < 0 ? 0 : j;
    const long j1 = j0 + 1;
    const double f = (Ein - x[j0]) / (x[j1] - x[j0]);
    const double xs_val = tabulated1d_scalar(inelastic_xs, Ein);

    const int ng = s.n_groups(), na = s.n_angle();
    for (int eo = 0; eo < n_eout; ++eo) {
      const double Eout = (1. - f) * Eout_data[j0 * n_eout + eo] +
                          f * Eout_data[j1 * n_eout + eo];
      if (Eout < s.Eouts[0] || Eout >= s.Eouts[ng])
        continue;
      const long g = static_cast<long>(bisect(s.Eouts, Eout, 0, ng + 1)) - 1;

      const double* mu_lo = mu_data + (j0 * n_eout + eo) * n_mu;
      const double* mu_hi = mu_data + (j1 * n_eout + eo) * n_mu;
      for (int u = 0; u < n_mu; ++u)
        mus[u] = (1. - f) * mu_lo[u] + f * mu_hi[u];

      const double wgt_xs = wgt[eo] * xs_val;
      double* r = out + g * na;
      if (!s.legendre) {
        for (int u = 0; u < n_mu; ++u)
          r[clipped_bin(s, mus[u])] += wgt_xs;
      } else {
        for (int u = 0; u < n_mu; ++u) {
          for (int l = 0; l < na; ++l)
            r[l] += wgt_xs * eval_legendre(l, mus[u]);
        }
      }
    }
    return EVAL_OK;
  }
};

} // namespace ndpp
