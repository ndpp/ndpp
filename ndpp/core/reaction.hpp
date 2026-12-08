// Group-wise scattering results of one reaction product at an incoming
// energy, and the adaptive incoming energy grid on which they are tabulated:
// the C++ counterparts of ndpp.evaluators.do_by_rxn and _linearizer.
//
// A ReactionTable gathers what do_by_rxn needs: the reaction cross section,
// the product yield, and the product's distributions (each with its
// applicability) as the tables of tables.hpp. evaluate() follows the Python
// operation by operation, so results are bit-for-bit those of the Python
// driver.
#pragma once

#include "common.hpp"
#include "energyangle.hpp"
#include "freegas_sab.hpp"
#include "tables.hpp"
#include "unitbase.hpp"

#include <vector>

namespace ndpp {

//==============================================================================
// Functions of incoming energy
//==============================================================================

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
  const double* mus_grid; // Legendre quadrature of lab-frame integrals
  int n_grid;
  const double* wgts; // n_grid x (order + 1) quadrature weights
  double awr;
  double kT;
  double freegas_cutoff;    // incoming energy below which free gas is used
  bool freegas_exact;       // the accurate kernel (freegas_method 'cxs')
  double freegas_tolerance; // relative tolerance of the free-gas kernel

  NDPP_HD int n_groups() const { return n_edges - 1; }
  NDPP_HD int n_angle() const { return legendre ? order + 1 : n_mus - 1; }
};

// Outcome of an evaluation
enum EvalStatus : int {
  EVAL_OK = 0,
  EVAL_NONFINITE = 1,  // an integrated distribution has a NaN or infinity
  EVAL_UNSUPPORTED = 2 // the data needs the Python path at this energy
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
      return kalbach_mann.workspace_size() + na;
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

  // Integrate at Ein into out (n_groups x n_angle values, overwritten), as
  // ndpp.integrators.integrate does for this distribution
  NDPP_HD int integrate(double Ein, bool cm, double q_value, const Settings& s,
    double* work, int* iwork, double* out) const
  {
    const int ng = s.n_groups(), na = s.n_angle();
    for (int i = 0; i < ng * na; ++i)
      out[i] = 0.;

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
      const KalbachMann d = kalbach_mann.at(Ein, work);
      double* y = work + kalbach_mann.workspace_size();
      integrate_cm(d, Ein, s, out, y);
      return EVAL_OK;
    }
    case CORRELATED: {
      // Discrete cosines are only handled in the lab frame
      if (cm && correlated.mu_type == ADIST_DISCRETE)
        return EVAL_UNSUPPORTED;
      if (!cm && s.legendre && s.n_grid == 0 &&
          correlated.mu_type != ADIST_DISCRETE)
        return EVAL_UNSUPPORTED;
      const Correlated d = correlated.at(Ein, work, iwork);
      double* y = work + correlated.workspace_size();
      if (cm) {
        integrate_cm(d, Ein, s, out, y);
      } else {
        if (s.legendre) {
          d.adist_moments(s.mus_grid, s.n_grid, s.wgts, na, y);
        } else {
          d.adist_bins(s.mus, s.n_mus, y);
        }
        d.integrate_pieces(s.Eouts, s.n_edges, y, na, out);
      }
      return EVAL_OK;
    }
    case N_BODY: {
      const NBody d = n_body.at(Ein);
      if (cm) {
        integrate_cm(d, Ein, s, out, work);
      } else if (s.legendre) {
        d.integrate_lab(s.Eouts, s.n_edges, nullptr, 0, na, out, work);
      } else {
        d.integrate_lab(s.Eouts, s.n_edges, s.mus, s.n_mus, na, out, work);
      }
      return EVAL_OK;
    }
    default: {
      const Uncorrelated d = uncorrelated.at(Ein, work);
      double* y = work + uncorrelated.workspace_size();
      if (cm) {
        integrate_cm(d, Ein, s, out, y);
      } else {
        if (s.legendre) {
          d.angle_moments(s.mus_grid, s.n_grid, s.wgts, na, y);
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
  template<class D>
  NDPP_HD static void integrate_cm(
    const D& d, double Ein, const Settings& s, double* out, double* y)
  {
    if (s.legendre) {
      integrate_cm_legendre(d, Ein, s.Eouts, s.n_edges, s.awr, s.order, out, y);
    } else {
      integrate_cm_histogram(
        d, Ein, s.Eouts, s.n_edges, s.awr, s.mus, s.n_mus, out, y);
    }
  }

  // Free-gas scattering with the center-of-mass cosine data of d, as
  // integrators.integrate_twobody_cm_freegas with the accurate kernel
  // (freegas_sab), normalized as freegas_legendre and freegas_histogram do
  NDPP_HD static int integrate_free_gas(
    double Ein, const TwoBodyTAR& d, const Settings& s, double* out)
  {
    const int na = s.n_angle();
    // The Sanchez kernel ('doppler') is only in Python
    if (!s.freegas_exact || na > freegas_sab::MAX_MOMENTS)
      return EVAL_UNSUPPORTED;

    // The cosine data must be a histogram or linear-linear table on
    // [-1, 1] (interpolators._cm_table); a constant one is isotropic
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

  // Results at Ein into out (n_groups x n_angle values), as
  // ndpp.evaluators.do_by_rxn. On EVAL_NONFINITE or EVAL_UNSUPPORTED the
  // contents of out are undefined.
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

// The fission neutron spectra of a reaction, as evaluators.do_chi: results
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
    h.mus_grid = nullptr;
    h.n_grid = 0;
    h.wgts = nullptr;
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

// Whether linear interpolation between low and high misses mid by more than
// the relative tolerance anywhere (Legendre moments are measured relative to
// their group's P0 moment)
NDPP_HD inline bool interpolation_fails(const double* low, const double* high,
  const double* mid, double E_low, double E_high, double E_mid, int ng, int na,
  bool legendre, double tolerance)
{
  for (int g = 0; g < ng; ++g) {
    for (int l = 0; l < na; ++l) {
      const int i = g * na + l;
      const double interp =
        low[i] + (high[i] - low[i]) / (E_high - E_low) * (E_mid - E_low);
      const double scale = std::fabs(legendre ? mid[g * na] : mid[i]);
      const double e = (interp - mid[i]) / scale;
      // NaN (0 / 0) counts as no error, an infinity as a large one
      if (!std::isnan(e) && std::fabs(e) > tolerance)
        return true;
    }
  }
  return false;
}

// Minimum relative spacing of the adaptive grid
// (evaluators._DE_REL_THRESH)
inline constexpr double DE_REL_THRESHOLD = 1e-5;

// Tabulate a reaction (ReactionTable or ChiTable) on [E_lo, E_hi], bisecting
// intervals until linear interpolation is within the tolerance, as
// evaluators._linearizer does for a two-point initial grid. Appends the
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

  std::vector<double> mid;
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
    const std::vector<double>& high = R_stack[R_stack.size() - 2];
    const std::vector<double>& low = R_stack.back();
    if (interpolation_fails(low.data(), high.data(), mid.data(), E_low, E_high,
          E_mid, ng, na, legendre, tolerance)) {
      E_stack.insert(E_stack.end() - 1, E_mid);
      R_stack.insert(R_stack.end() - 1, mid);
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
