// Thermal scattering (S(alpha,beta)) results at an incoming energy: the C++
// counterpart of ndpp.evaluators.do_sab and the functions it calls.
//
// A ThermalTable holds the inelastic data of one temperature, either as
// discrete equiprobable outgoing energies and cosines or as results already
// integrated at each tabulated incoming energy (continuous data), and the
// elastic components (coherent Bragg edges, or incoherent discrete or
// analytic cosines). evaluate() follows the Python operation by operation, so
// its results are those of the Python driver; the analytic incoherent elastic
// kernel differs only by the last-bit differences of NumPy's and the C
// library's exponentials.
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

// One elastic component of a thermal scattering table, with its cross
// section (see ndpp.evaluators.sab_elastic_parts)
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
  // Gauss-Legendre rule of the Legendre moments (evaluators._IE_POINTS and
  // _IE_WEIGHTS)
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
  // Bin of a cosine, as numpy.clip(numpy.digitize(mu, mus) - 1, 0, n - 1)
  NDPP_HD static int clipped_bin(const Settings& s, double mu)
  {
    int k = static_cast<int>(bisect(s.mus, mu, 0, s.n_mus)) - 1;
    const int na = s.n_mus - 1;
    return k < 0 ? 0 : (k > na - 1 ? na - 1 : k);
  }

  // As evaluators._coherent_elastic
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

  // As evaluators._incoherent_elastic_discrete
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
    if (s.legendre) {
      double* p = work + n_mu;
      for (int l = 0; l <= s.order; ++l) {
        for (int u = 0; u < n_mu; ++u)
          p[u] = eval_legendre(l, mus[u]);
        out[l] = wgt * pairwise_sum(p, n_mu);
      }
    } else {
      for (int u = 0; u < n_mu; ++u)
        out[clipped_bin(s, mus[u])] += wgt;
    }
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

  // As evaluators._incoherent_elastic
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

// The thermal scattering data of one temperature, as the arguments of
// evaluators.do_sab
struct ThermalTable {
  // Inelastic cross section, tabulated on the incoming energies of the
  // discrete data
  Tabulated1D inelastic_xs;
  bool continuous;

  // Discrete inelastic data (evaluators._do_sab_inelastic): outgoing
  // energies [eV] indexed by [incoming energy, outgoing energy], cosines by
  // [incoming energy, outgoing energy, cosine], and the weight of each
  // outgoing energy divided by the number of cosines
  const double* Eout_data;
  const double* mu_data;
  const double* wgt;
  int n_eout;
  int n_mu;

  // Continuous inelastic data (evaluators.sab_table_results): the
  // normalized results at each tabulated incoming energy [eV], indexed by
  // [table, outgoing group, order or bin]
  const double* energy;
  const double* tables;
  int n_table;
  bool nearest;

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
    return 2 * na + (m > inel ? m : inel);
  }
  NDPP_HD std::size_t int_workspace_size() const { return 0; }

  // Results at Ein into out (n_groups x n_angle values), as
  // evaluators.do_sab
  NDPP_HD int evaluate(
    double Ein, const Settings& s, double* work, int*, double* out) const
  {
    const int ng = s.n_groups(), na = s.n_angle(), n = ng * na;
    for (int i = 0; i < n; ++i)
      out[i] = 0.;

    double* row = work;
    double* part = work + na;
    double* scratch = work + 2 * na;

    const int status = continuous ? inelastic_tables(Ein, s, out)
                                  : inelastic_discrete(Ein, s, scratch, out);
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
  // As evaluators.sab_table_results
  NDPP_HD int inelastic_tables(double Ein, const Settings& s, double* out) const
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
    const double x = tabulated1d_scalar(inelastic_xs, Ein);
    const double* lo = tables + i * n;
    const double* hi = lo + n;
    if (nearest) {
      const double* t = f > 0.5 ? hi : lo;
      for (int k = 0; k < n; ++k)
        out[k] = t[k] * x;
    } else {
      for (int k = 0; k < n; ++k)
        out[k] = ((1. - f) * lo[k] + f * hi[k]) * x;
    }
    return EVAL_OK;
  }

  // As evaluators._do_sab_inelastic
  NDPP_HD int inelastic_discrete(
    double Ein, const Settings& s, double* mus, double* out) const
  {
    const long ne = static_cast<long>(inelastic_xs.n);
    const double* x = inelastic_xs.x;
    if (Ein < x[0] || Ein > x[ne - 1])
      return EVAL_OK;

    // numpy.searchsorted(x, Ein) - 1, which is -1 (the last point, as
    // numpy indexes) when Ein is the first point
    long j = static_cast<long>(bisect_left(x, Ein, 0, ne)) - 1;
    const long j0 = j < 0 ? ne - 1 : j;
    const long j1 = j + 1;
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
        for (int u = 0; u < n_mu; ++u) {
          long k = static_cast<long>(bisect(s.mus, mus[u], 0, s.n_mus)) - 1;
          // numpy indexes -1 as the last bin; past the last one it raises
          if (k < 0)
            k += na;
          if (k >= na)
            return EVAL_UNSUPPORTED;
          r[k] += wgt_xs;
        }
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
