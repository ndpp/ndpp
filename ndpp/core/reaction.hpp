// Group-wise scattering results of one reaction product at an incoming
// energy, and the adaptive incoming energy grid on which they are tabulated.
//
// A ReactionTable gathers what the results need: the reaction cross section,
// the product yield, and the product's distributions (each with its
// applicability) as the tables of tables.hpp. A ChiTable does the same for
// the prompt and delayed fission neutrons of a fission reaction.
#pragma once

#include "common.hpp"
#include "energyangle.hpp"
#include "freegas_sab.hpp"
#include "tables.hpp"
#include "unitbase.hpp"

#include <vector>

namespace ndpp {

//==============================================================================
// Settings of a calculation
//==============================================================================

// Group structure, angular representation, and kinematics shared by every
// incoming energy
struct Settings {
  const double* Eouts; // outgoing group boundaries [eV]
  int n_edges;
  bool legendre;     // Legendre moments (else lab cosine bins)
  int order;         // Legendre order
  const double* mus; // lab cosine bin boundaries (histogram)
  int n_mus;
  double awr;
  double kT;
  double freegas_cutoff;    // incoming energy below which free gas is used
  double freegas_tolerance; // relative tolerance of the free-gas kernel

  NDPP_HD int n_groups() const { return n_edges - 1; }
  NDPP_HD int n_angle() const { return legendre ? order + 1 : n_mus - 1; }
};

// Outcome of an evaluation
enum EvalStatus : int {
  EVAL_OK = 0,
  EVAL_NONFINITE = 1,  // an integrated distribution has a NaN or infinity
  EVAL_UNSUPPORTED = 2 // the data cannot be evaluated at this energy
};

//==============================================================================
// Distributions
//==============================================================================

// One distribution of a reaction product, as the table of its law.
// Two-body distributions (elastic or discrete level scattering) use the
// free-gas kernel below Settings::freegas_cutoff when the Q-value is zero,
// and the target-at-rest kernel otherwise.
struct DistributionTable {
  enum Kind : int {
    KALBACH_MANN = 0,
    CORRELATED = 1,
    UNCORRELATED = 2,
    TWO_BODY = 3,
    N_BODY = 4
  };
  int kind;
  KalbachMannTable kalbach_mann;
  CorrelatedTable correlated;
  UncorrelatedTable uncorrelated;
  TwoBodyTARTable two_body;
  NBodyTable n_body;

  // Doubles and ints of workspace for interpolation and integration
  NDPP_HD std::size_t workspace_size(const Settings& s) const
  {
    const std::size_t na = static_cast<std::size_t>(s.n_angle());
    switch (kind) {
    case KALBACH_MANN:
      return kalbach_mann.workspace_size();
    case CORRELATED:
      return correlated.workspace_size() + correlated.max_eout() * na + na;
    case UNCORRELATED:
      return uncorrelated.workspace_size() + na;
    case N_BODY:
      return na;
    default:
      return two_body.workspace_size() +
             static_cast<std::size_t>(TwoBodyTAR::max_points(s.n_mus));
    }
  }
  NDPP_HD std::size_t int_workspace_size() const
  {
    return kind == CORRELATED ? correlated.int_workspace_size() : 0;
  }

  // Integrate at Ein into out (n_groups x n_angle values, overwritten):
  // two-body scattering with the target at rest or, below the free-gas
  // cutoff, in motion; other distributions in the center-of-mass or lab
  // frame as their reaction gives them
  NDPP_HD int integrate(double Ein, bool cm, double q_value, const Settings& s,
    double* work, int* iwork, double* out) const
  {
    const int ng = s.n_groups(), na = s.n_angle();
    for (int i = 0; i < ng * na; ++i)
      out[i] = 0.;
    // ndpp.Ndpp limits the number of lab cosine bins up front
    if (cm && kind != TWO_BODY && !s.legendre && na > MAX_ANGULAR)
      return EVAL_UNSUPPORTED;

    switch (kind) {
    case TWO_BODY: {
      const TwoBodyTAR d = two_body.at(Ein, work);
      double* scratch = work + two_body.workspace_size();
      if (Ein <= s.freegas_cutoff && q_value == 0.)
        return integrate_free_gas(Ein, d, s, out);
      if (s.legendre) {
        d.integrate_legendre(Ein, s.Eouts, s.n_edges, s.order, out);
      } else {
        d.integrate_histogram(
          Ein, s.Eouts, s.n_edges, s.mus, s.n_mus, out, scratch);
      }
      return EVAL_OK;
    }
    case KALBACH_MANN: {
      // Kalbach-Mann data is always in the center-of-mass frame
      if (!cm)
        return EVAL_UNSUPPORTED;
      // The sum of the two bounding tables, each mapped onto the
      // interpolated domain and weighted by its probability (as OpenMC
      // samples the data: a mixture of two Kalbach-Mann distributions is
      // not itself one, so the tables are integrated separately)
      for (int side = 0; side < 2; ++side) {
        const KalbachMann d = kalbach_mann.component(Ein, side, work);
        if (d.edist.n > 0 && has_weight(d.edist))
          integrate_cm(d, Ein, s, out);
      }
      return EVAL_OK;
    }
    case CORRELATED: {
      // Discrete cosines are only handled in the lab frame
      if (cm && correlated.mu_type == ADIST_DISCRETE)
        return EVAL_UNSUPPORTED;
      // The sum of the two bounding tables, each mapped onto the
      // interpolated domain and weighted by its probability, with its own
      // cosine distributions (as OpenMC samples the data)
      double* y = work + correlated.workspace_size();
      for (int side = 0; side < 2; ++side) {
        const Correlated d = correlated.component(Ein, side, work, iwork);
        if (!has_weight(d.edist))
          continue;
        if (cm) {
          integrate_cm(d, Ein, s, out);
        } else {
          if (s.legendre) {
            d.adist_moments(na, y);
          } else {
            d.adist_bins(s.mus, s.n_mus, y);
          }
          d.integrate_pieces(s.Eouts, s.n_edges, y, na, out);
        }
      }
      return EVAL_OK;
    }
    case N_BODY: {
      const NBody d = n_body.at(Ein);
      if (cm) {
        integrate_cm(d, Ein, s, out);
      } else if (s.legendre) {
        d.integrate_lab(s.Eouts, s.n_edges, nullptr, 0, na, out, work);
      } else {
        d.integrate_lab(s.Eouts, s.n_edges, s.mus, s.n_mus, na, out, work);
      }
      return EVAL_OK;
    }
    default: {
      const Uncorrelated d = uncorrelated.at(Ein, work, !cm);
      if (d.edist.n == 0 && d.spectrum.law == AnalyticSpectrum::NONE)
        return EVAL_UNSUPPORTED; // a failed linearization
      double* y = work + uncorrelated.workspace_size();
      if (cm) {
        integrate_cm(d, Ein, s, out);
      } else {
        if (s.legendre) {
          d.angle_moments(na, y);
        } else {
          d.angle_bins(s.mus, s.n_mus, y);
        }
        d.integrate_lab(s.Eouts, s.n_edges, y, na, out);
      }
      return EVAL_OK;
    }
    }
  }

private:
  // Whether a mixture component's density is not all zero (a table of
  // weight zero is skipped)
  NDPP_HD static bool has_weight(const Tabular& t)
  {
    for (std::size_t k = 0; k < t.n; ++k) {
      if (t.p[k] != 0.)
        return true;
    }
    return false;
  }

  // Center-of-mass distributions (energyangle.hpp)
  template<class D>
  NDPP_HD static void integrate_cm(
    const D& d, double Ein, const Settings& s, double* out)
  {
    if (s.legendre) {
      ::ndpp::integrate_cm(
        d, Ein, s.Eouts, s.n_edges, s.awr, LegendreScore {s.order + 1}, out);
    } else {
      ::ndpp::integrate_cm(d, Ein, s.Eouts, s.n_edges, s.awr,
        HistogramScore {s.mus, s.n_mus}, out);
    }
  }

  // Free-gas scattering with the center-of-mass cosine data of d
  // (freegas_sab.hpp), normalized so that the P0 moments (or all bins) sum
  // to one
  NDPP_HD static int integrate_free_gas(
    double Ein, const TwoBodyTAR& d, const Settings& s, double* out)
  {
    const int na = s.n_angle();
    // ndpp.Ndpp limits the moments or bins, and the tables of the cosine
    // data (ndpp.tables.check_free_gas_angles), up front
    if (na > freegas_sab::MAX_MOMENTS)
      return EVAL_UNSUPPORTED;

    // The cosine data must be a histogram or linear-linear table on
    // [-1, 1]; a constant one is isotropic
    const Tabular& a = d.adist;
    if (a.interpolation != HISTOGRAM && a.interpolation != LINLIN)
      return EVAL_UNSUPPORTED;
    if (a.x[0] != -1. || a.x[a.n - 1] != 1.)
      return EVAL_UNSUPPORTED;
    const std::size_t n_check = a.interpolation == HISTOGRAM ? a.n - 1 : a.n;
    bool constant = true;
    for (std::size_t i = 1; i < n_check; ++i) {
      if (a.p[i] != a.p[0])
        constant = false;
    }

    freegas_sab::Kernel k {};
    k.Ein = Ein;
    k.awr = s.awr;
    k.kT = s.kT;
    k.n_moments = na;
    k.mus = s.legendre ? nullptr : s.mus;
    k.n_cm = constant ? 0 : static_cast<int>(a.n);
    k.cm_histogram = a.interpolation == HISTOGRAM;
    k.cm_mu = constant ? nullptr : a.x;
    k.cm_pdf = constant ? nullptr : a.p;
    freegas_sab::integrate_groups(
      k, s.Eouts, s.n_edges, s.freegas_tolerance, out);

    const int ng = s.n_groups();
    const double norm =
      s.legendre ? pairwise_sum(out, ng, na) : pairwise_sum(out, ng * na);
    if (norm > 0.) {
      for (int i = 0; i < ng * na; ++i)
        out[i] = out[i] / norm;
    }
    return EVAL_OK;
  }
};

//==============================================================================
// Reactions
//==============================================================================

// A reaction product: the reaction cross section, the product yield, and
// the product's distributions with their applicabilities
struct ReactionTable {
  Tabulated1D xs;
  Function1D yield;
  const DistributionTable* distribution;
  const Function1D* applicability; // used when there is more than one
  int n_distribution;
  bool center_of_mass;
  double q_value;

  // Shape of the results and their angular representation
  NDPP_HD int n_angle(const Settings& s) const { return s.n_angle(); }
  NDPP_HD bool legendre(const Settings& s) const { return s.legendre; }

  NDPP_HD std::size_t workspace_size(const Settings& s) const
  {
    std::size_t m = 0;
    for (int d = 0; d < n_distribution; ++d) {
      const std::size_t w = distribution[d].workspace_size(s);
      if (w > m)
        m = w;
    }
    // Plus room for one distribution's integral
    return m + static_cast<std::size_t>(s.n_groups() * s.n_angle());
  }

  NDPP_HD std::size_t int_workspace_size() const
  {
    std::size_t m = 0;
    for (int d = 0; d < n_distribution; ++d) {
      const std::size_t w = distribution[d].int_workspace_size();
      if (w > m)
        m = w;
    }
    return m;
  }

  // Results at Ein into out (n_groups x n_angle values): the cross section
  // times the yield times the applicability-weighted integrals of the
  // distributions. On EVAL_NONFINITE or EVAL_UNSUPPORTED the contents of
  // out are undefined.
  NDPP_HD int evaluate(
    double Ein, const Settings& s, double* work, int* iwork, double* out) const
  {
    const int ng = s.n_groups(), na = s.n_angle(), n = ng * na;
    for (int i = 0; i < n; ++i)
      out[i] = 0.;

    // Below the threshold, or where the cross section is zero, there is
    // nothing to integrate
    if (Ein < xs.x[0])
      return EVAL_OK;
    const double xs_value = tabulated1d_scalar(xs, Ein);
    if (xs_value <= 0.)
      return EVAL_OK;

    double* unnorm = work;
    double* dist_work = work + n;
    for (int d = 0; d < n_distribution; ++d) {
      const double app = n_distribution > 1 ? applicability[d](Ein) : 1.;
      const int status = distribution[d].integrate(
        Ein, center_of_mass, q_value, s, dist_work, iwork, unnorm);
      if (status != EVAL_OK)
        return status;

      const double norm =
        s.legendre ? pairwise_sum(unnorm, ng, na) : pairwise_sum(unnorm, n);
      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(unnorm[i]))
          return EVAL_NONFINITE;
      }
      if (norm > 0.) {
        for (int i = 0; i < n; ++i)
          out[i] += app * unnorm[i] / norm;
      }
    }

    const double y = yield(Ein);
    for (int i = 0; i < n; ++i)
      out[i] = out[i] * y * xs_value;
    return EVAL_OK;
  }
};

//==============================================================================
// Fission spectra
//==============================================================================

// One fission neutron product: its yield, its distributions with their
// applicabilities, and the column of the results it adds to (1 for prompt or
// total, 2 + i for delayed group i)
struct ChiProduct {
  int column;
  Function1D yield;
  const DistributionTable* distribution;
  const Function1D* applicability; // used when there is more than one
  int n_distribution;
};

// The fission neutron spectra of a reaction: results
// are indexed by [outgoing group, spectrum] with the spectra ordered total,
// prompt, then each delayed group, and each spectrum integrated over all lab
// cosines
struct ChiTable {
  const ChiProduct* product;
  int n_product;
  int n_delayed;
  bool center_of_mass;
  double q_value;

  NDPP_HD int n_angle(const Settings&) const { return 2 + n_delayed; }
  NDPP_HD bool legendre(const Settings&) const { return false; }

  NDPP_HD std::size_t workspace_size(const Settings& s) const
  {
    const Settings h = histogram(s, nullptr);
    std::size_t m = 0;
    for (int p = 0; p < n_product; ++p) {
      for (int d = 0; d < product[p].n_distribution; ++d) {
        const std::size_t w = product[p].distribution[d].workspace_size(h);
        if (w > m)
          m = w;
      }
    }
    return m + static_cast<std::size_t>(s.n_groups());
  }

  NDPP_HD std::size_t int_workspace_size() const
  {
    std::size_t m = 0;
    for (int p = 0; p < n_product; ++p) {
      for (int d = 0; d < product[p].n_distribution; ++d) {
        const std::size_t w = product[p].distribution[d].int_workspace_size();
        if (w > m)
          m = w;
      }
    }
    return m;
  }

  NDPP_HD int evaluate(
    double Ein, const Settings& s, double* work, int* iwork, double* out) const
  {
    // The distributions are integrated over the single cosine bin [-1, 1]
    const double all_mu[2] = {-1., 1.};
    const Settings h = histogram(s, all_mu);
    const int ng = s.n_groups(), nc = 2 + n_delayed;
    for (int i = 0; i < ng * nc; ++i)
      out[i] = 0.;

    double* unnorm = work;
    double* dist_work = work + ng;
    for (int p = 0; p < n_product; ++p) {
      const ChiProduct& prod = product[p];
      const int c = prod.column;
      for (int d = 0; d < prod.n_distribution; ++d) {
        const double app =
          prod.n_distribution > 1 ? prod.applicability[d](Ein) : 1.;
        const int status = prod.distribution[d].integrate(
          Ein, center_of_mass, q_value, h, dist_work, iwork, unnorm);
        if (status != EVAL_OK)
          return status;
        const double norm = pairwise_sum(unnorm, ng);
        for (int g = 0; g < ng; ++g) {
          if (!std::isfinite(unnorm[g]))
            return EVAL_NONFINITE;
        }
        if (norm > 0.) {
          for (int g = 0; g < ng; ++g)
            out[g * nc + c] += app * unnorm[g] / norm;
        }
      }
      // Weight the spectrum (all of the product's distributions, and any
      // earlier product of the same column) by the yield
      const double y = prod.yield(Ein);
      for (int g = 0; g < ng; ++g)
        out[g * nc + c] *= y;
    }
    // The total is the sum of the prompt and delayed spectra
    for (int g = 0; g < ng; ++g)
      out[g * nc] = pairwise_sum(out + g * nc + 1, nc - 1);
    return EVAL_OK;
  }

private:
  // The settings for integrating over all lab cosines
  NDPP_HD static Settings histogram(const Settings& s, const double* all_mu)
  {
    Settings h = s;
    h.legendre = false;
    h.mus = all_mu;
    h.n_mus = 2;
    return h;
  }
};

//==============================================================================
// Adaptive incoming energy grid
//==============================================================================

// Zero the outgoing groups whose results are below a fraction of the total,
// as ndpp.sparsescatter.SparseScatter does when it is constructed
NDPP_HD inline void apply_threshold(
  double* m, int ng, int na, bool legendre, double min_rel_threshold)
{
  if (legendre) {
    const double threshold = pairwise_sum(m, ng, na) * min_rel_threshold;
    for (int g = 0; g < ng; ++g) {
      if (m[g * na] < threshold) {
        for (int l = 0; l < na; ++l)
          m[g * na + l] = 0.;
      }
    }
  } else {
    const double threshold = pairwise_sum(m, ng * na) * min_rel_threshold;
    for (int g = 0; g < ng; ++g) {
      if (pairwise_sum(m + g * na, na) < threshold) {
        for (int l = 0; l < na; ++l)
          m[g * na + l] = 0.;
      }
    }
  }
}

// Scale against which interpolation errors of a result are measured: the
// total of its row, the sum of the P0 moments (Legendre) or of all bins
// (histogram, fission spectrum) over the outgoing groups. Measuring every
// element against its row's total, instead of against itself, bounds what a
// grid point dropped can change in a scattering matrix by the tolerance
// times the scattering rate, without keeping points only for elements that
// are a negligible part of the row (far tails, high-order moments that cross
// zero).
NDPP_HD inline double row_scale(const double* r, int ng, int na, bool legendre)
{
  double scale = 0.;
  for (int g = 0; g < ng; ++g) {
    if (legendre) {
      scale += std::fabs(r[g * na]);
    } else {
      for (int l = 0; l < na; ++l)
        scale += std::fabs(r[g * na + l]);
    }
  }
  return scale;
}

// Whether linear interpolation between low and high misses mid by more than
// the tolerance times mid's row total (see row_scale) anywhere
NDPP_HD inline bool interpolation_fails(const double* low, const double* high,
  const double* mid, double E_low, double E_high, double E_mid, int ng, int na,
  bool legendre, double tolerance)
{
  const double scale = row_scale(mid, ng, na, legendre);
  for (int g = 0; g < ng; ++g) {
    for (int l = 0; l < na; ++l) {
      const int i = g * na + l;
      const double interp =
        low[i] + (high[i] - low[i]) / (E_high - E_low) * (E_mid - E_low);
      const double e = (interp - mid[i]) / scale;
      // NaN (0 / 0) counts as no error, an infinity as a large one
      if (!std::isnan(e) && std::fabs(e) > tolerance)
        return true;
    }
  }
  return false;
}

// Minimum relative spacing of the adaptive grid
inline constexpr double DE_REL_THRESHOLD = 1e-5;

// Tabulate a reaction (ReactionTable or ChiTable) on [E_lo, E_hi], bisecting
// intervals until linear interpolation is within the tolerance at their
// midpoints and quarter points. Appends the
// energies (increasing) to energy and their results to results. Host code: it
// allocates as the grid grows.
template<class R>
inline int linearize(const R& r, const Settings& s, double E_lo, double E_hi,
  double tolerance, double min_rel_threshold, std::vector<double>& energy,
  std::vector<double>& results)
{
  const int ng = s.n_groups(), na = r.n_angle(s);
  const bool legendre = r.legendre(s);
  const std::size_t n = static_cast<std::size_t>(ng * na);
  std::vector<double> work(r.workspace_size(s));
  std::vector<int> iwork(r.int_workspace_size() + 1);

  // The stack holds energies and results, the lowest energy last
  std::vector<double> E_stack;
  std::vector<std::vector<double>> R_stack;
  auto eval = [&](double E, std::vector<double>& out) {
    out.assign(n, 0.);
    const int status = r.evaluate(E, s, work.data(), iwork.data(), out.data());
    if (status == EVAL_OK)
      apply_threshold(out.data(), ng, na, legendre, min_rel_threshold);
    return status;
  };

  std::vector<double> buffer;
  int status = eval(E_lo, buffer);
  if (status != EVAL_OK)
    return status;
  E_stack.push_back(E_lo);
  R_stack.push_back(buffer);

  status = eval(E_hi, buffer);
  if (status != EVAL_OK)
    return status;
  E_stack.insert(E_stack.begin(), E_hi);
  R_stack.insert(R_stack.begin(), buffer);

  auto pop_to_output = [&]() {
    energy.push_back(E_stack.back());
    results.insert(results.end(), R_stack.back().begin(), R_stack.back().end());
    E_stack.pop_back();
    R_stack.pop_back();
  };

  std::vector<double> mid, q1, q3;
  while (true) {
    const double E_high = E_stack[E_stack.size() - 2];
    const double E_low = E_stack.back();
    if ((E_high - E_low) / E_low < DE_REL_THRESHOLD) {
      pop_to_output();
      if (E_stack.size() == 1)
        break;
      continue;
    }
    const double E_mid = 0.5 * (E_low + E_high);
    status = eval(E_mid, mid);
    if (status != EVAL_OK)
      return status;
    bool fails = interpolation_fails(R_stack.back().data(),
      R_stack[R_stack.size() - 2].data(), mid.data(), E_low, E_high, E_mid, ng,
      na, legendre, tolerance);
    if (fails) {
      E_stack.insert(E_stack.end() - 1, E_mid);
      R_stack.insert(R_stack.end() - 1, mid);
      continue;
    }
    // The midpoint alone can agree with the line by chance (a kink or a
    // narrow feature on either side of it), so the quarter points are
    // checked too. If either fails, the three points are kept: the
    // subintervals then test their own midpoints against them
    const double E_q1 = 0.5 * (E_low + E_mid);
    const double E_q3 = 0.5 * (E_mid + E_high);
    status = eval(E_q1, q1);
    if (status != EVAL_OK)
      return status;
    status = eval(E_q3, q3);
    if (status != EVAL_OK)
      return status;
    {
      const std::vector<double>& high = R_stack[R_stack.size() - 2];
      const std::vector<double>& low = R_stack.back();
      fails = interpolation_fails(low.data(), high.data(), q1.data(), E_low,
                E_high, E_q1, ng, na, legendre, tolerance) ||
              interpolation_fails(low.data(), high.data(), q3.data(), E_low,
                E_high, E_q3, ng, na, legendre, tolerance);
    }
    if (fails) {
      // Insert from the highest energy down, each above the lowest point
      E_stack.insert(E_stack.end() - 1, E_q3);
      R_stack.insert(R_stack.end() - 1, q3);
      E_stack.insert(E_stack.end() - 1, E_mid);
      R_stack.insert(R_stack.end() - 1, mid);
      E_stack.insert(E_stack.end() - 1, E_q1);
      R_stack.insert(R_stack.end() - 1, q1);
    } else {
      pop_to_output();
      if (E_stack.size() == 1)
        break;
    }
  }
  pop_to_output();
  return EVAL_OK;
}

} // namespace ndpp
