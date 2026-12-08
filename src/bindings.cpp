// Python bindings of the NDPP C++ core (module ndpp._core).
//
// The core (ndpp/core/*.hpp) works on plain structs of non-owning pointers so
// that its kernels can later run on a GPU. Each class bound here owns copies
// of the arrays its core struct points into, so the pointers stay valid for
// the lifetime of the Python object. Conversion from openmc.data and
// openmc.stats objects to these arrays is done on the Python side (see the
// modules ndpp.uncorrelated, ndpp.correlated, and so on), keeping this file
// free of any knowledge of OpenMC's Python classes.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/vector.h>

#include "combine.hpp"
#include "distributions.hpp"
#include "energyangle.hpp"
#include "freegas.hpp"
#include "freegas_sab.hpp"
#include "reaction.hpp"
#include "tables.hpp"
#include "thermal.hpp"
#include "twobody_tar.hpp"
#include "unitbase.hpp"

namespace nb = nanobind;
using namespace nb::literals;

namespace {

//==============================================================================
// Array helpers
//==============================================================================

// A read-only, C-contiguous 1D or 2D NumPy array of doubles (or integers)
using Array1D =
  nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Array2D =
  nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using IntArray1D =
  nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

// A NumPy array that owns its data
using OutArray = nb::ndarray<nb::numpy, double>;

// Copy a 1D array into a vector
std::vector<double> to_vector(const Array1D& a)
{
  return std::vector<double>(a.data(), a.data() + a.shape(0));
}

std::vector<long> to_long_vector(const IntArray1D& a)
{
  return std::vector<long>(a.data(), a.data() + a.shape(0));
}

// Allocate a zero-filled 2D NumPy array, owned by Python
OutArray zeros(std::size_t rows, std::size_t cols)
{
  auto* data = new double[rows * cols]();
  nb::capsule owner(
    data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  return OutArray(data, {rows, cols}, owner);
}

// Allocate a zero-filled 1D NumPy array, owned by Python
OutArray zeros(std::size_t n)
{
  auto* data = new double[n]();
  nb::capsule owner(
    data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  return OutArray(data, {n}, owner);
}

// Pointer to the data of an array, or nullptr if it is empty (the core
// expects nullptr for empty inputs)
const double* ptr_or_null(const Array1D& a)
{
  return a.shape(0) > 0 ? a.data() : nullptr;
}

const double* ptr_or_null(const Array2D& a)
{
  return (a.shape(0) > 0 && a.shape(1) > 0) ? a.data() : nullptr;
}

// Optional arrays: None (the quadrature of the lab-frame Legendre
// integration when every cosine distribution is discrete) is passed to the
// core as a null pointer and zero points
using OptArray1D = std::optional<Array1D>;
using OptArray2D = std::optional<Array2D>;

const double* ptr_or_null(const OptArray1D& a)
{
  return a ? ptr_or_null(*a) : nullptr;
}

const double* ptr_or_null(const OptArray2D& a)
{
  return a ? ptr_or_null(*a) : nullptr;
}

int n_points(const OptArray1D& a)
{
  return a ? static_cast<int>(a->shape(0)) : 0;
}

int n_edges_checked(const Array1D& Eouts)
{
  if (Eouts.shape(0) < 2)
    throw std::invalid_argument("at least two outgoing energy edges needed");
  return static_cast<int>(Eouts.shape(0));
}

//==============================================================================
// Owned tabular data
//==============================================================================

// Storage for an ndpp::Tabular
struct OwnedTabular {
  std::vector<double> x;
  std::vector<double> p;
  int interpolation;

  OwnedTabular(const Array1D& x_, const Array1D& p_, int interp)
    : x(to_vector(x_)), p(to_vector(p_)), interpolation(interp)
  {
    if (x.size() != p.size() || x.empty())
      throw std::invalid_argument("tabular x and p must have the same, "
                                  "non-zero length");
  }

  ndpp::Tabular view() const
  {
    return {x.data(), p.data(), x.size(), interpolation};
  }
};

// Storage for an ndpp::Tabulated1D
struct OwnedTabulated1D {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<long> breakpoints;
  std::vector<long> interpolation;

  OwnedTabulated1D(const Array1D& x_, const Array1D& y_,
    const IntArray1D& breakpoints_, const IntArray1D& interpolation_)
    : x(to_vector(x_)), y(to_vector(y_)),
      breakpoints(to_long_vector(breakpoints_)),
      interpolation(to_long_vector(interpolation_))
  {
    if (x.size() != y.size() || x.empty())
      throw std::invalid_argument("tabulated x and y must have the same, "
                                  "non-zero length");
    if (breakpoints.size() != interpolation.size() || breakpoints.empty())
      throw std::invalid_argument("breakpoints and interpolation must have "
                                  "the same, non-zero length");
  }

  ndpp::Tabulated1D view() const
  {
    return {x.data(), y.data(), x.size(), breakpoints.data(),
      interpolation.data(), breakpoints.size()};
  }
};

//==============================================================================
// Center-of-mass integration shared by the continuous distributions
//==============================================================================

template<class D>
OutArray cm_legendre(
  const D& d, double Ein, const Array1D& Eouts, double awr, int order)
{
  if (order < 0)
    throw std::invalid_argument("order must be non-negative");
  int n = n_edges_checked(Eouts);
  auto out = zeros(n - 1, order + 1);
  std::vector<double> y(order + 1);
  ndpp::integrate_cm_legendre(
    d, Ein, Eouts.data(), n, awr, order, out.data(), y.data());
  return out;
}

template<class D>
OutArray cm_histogram(
  const D& d, double Ein, const Array1D& Eouts, double awr, const Array1D& mus)
{
  int n = n_edges_checked(Eouts);
  int n_mus = static_cast<int>(mus.shape(0));
  if (n_mus < 2)
    throw std::invalid_argument("at least two cosine bin edges needed");
  auto out = zeros(n - 1, n_mus - 1);
  std::vector<double> y(n_mus - 1);
  ndpp::integrate_cm_histogram(
    d, Ein, Eouts.data(), n, awr, mus.data(), n_mus, out.data(), y.data());
  return out;
}

//==============================================================================
// Uncorrelated angle-energy distribution
//==============================================================================

class Uncorrelated {
public:
  Uncorrelated(const Array1D& ax, const Array1D& ap, int a_interp,
    const Array1D& ex, const Array1D& ep, int e_interp)
    : adist_(ax, ap, a_interp), edist_(ex, ep, e_interp)
  {
    d_.adist = adist_.view();
    d_.edist = edist_.view();
    d_.Eout_min = edist_.x.front();
    d_.Eout_max = edist_.x.back();
  }

  double eval(double mu, double Eout) const { return d_.eval(mu, Eout); }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    return cm_legendre(d_, Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    return cm_histogram(d_, Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(const Array1D& Eouts, int order,
    const OptArray1D& mus_grid, const OptArray2D& wgts) const
  {
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> moments(order + 1);
    d_.angle_moments(ptr_or_null(mus_grid), n_points(mus_grid),
      ptr_or_null(wgts), order + 1, moments.data());
    d_.integrate_lab(Eouts.data(), n, moments.data(), order + 1, out.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    const Array1D& Eouts, const Array1D& mus) const
  {
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> bins(n_mus - 1);
    d_.angle_bins(ptr_or_null(mus), n_mus, bins.data());
    d_.integrate_lab(Eouts.data(), n, bins.data(), n_mus - 1, out.data());
    return out;
  }

private:
  OwnedTabular adist_;
  OwnedTabular edist_;
  ndpp::Uncorrelated d_ {};
};

//==============================================================================
// Kalbach-Mann distribution
//==============================================================================

class KalbachMann {
public:
  KalbachMann(const Array1D& slope_x, const Array1D& slope_y,
    const IntArray1D& breakpoints, const IntArray1D& interpolation,
    const Array1D& precompound, const Array1D& ex, const Array1D& ep,
    int e_interp)
    : slope_(slope_x, slope_y, breakpoints, interpolation),
      precompound_(to_vector(precompound)), edist_(ex, ep, e_interp)
  {
    if (precompound_.size() != slope_.x.size())
      throw std::invalid_argument("the precompound factor must share the "
                                  "slope's outgoing energy grid");
    d_.slope = slope_.view();
    d_.precompound = precompound_.data();
    d_.edist = edist_.view();
    d_.Eout_min = edist_.x.front();
    d_.Eout_max = edist_.x.back();
  }

  double eval(double mu, double Eout) const { return d_.eval(mu, Eout); }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    return cm_legendre(d_, Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    return cm_histogram(d_, Ein, Eouts, awr, mus);
  }

private:
  OwnedTabulated1D slope_;
  std::vector<double> precompound_;
  OwnedTabular edist_;
  ndpp::KalbachMann d_ {};
};

//==============================================================================
// Correlated angle-energy distribution
//==============================================================================

class Correlated {
public:
  // The angular distributions are given padded to a common length:
  // adists_x and adists_p have shape (n_adists, max_points), and dims holds
  // the number of points actually used by each
  Correlated(const Array2D& adists_x, const Array2D& adists_p,
    const std::vector<int>& types, const std::vector<int>& interps,
    const std::vector<int>& dims, const Array1D& ex, const Array1D& ep,
    int e_interp)
    : ax_(adists_x.data(), adists_x.data() + adists_x.size()),
      ap_(adists_p.data(), adists_p.data() + adists_p.size()), types_(types),
      interps_(interps), dims_(dims), edist_(ex, ep, e_interp)
  {
    std::size_t n = adists_x.shape(0);
    if (adists_p.shape(0) != n || adists_p.shape(1) != adists_x.shape(1) ||
        types_.size() != n || interps_.size() != n || dims_.size() != n)
      throw std::invalid_argument("inconsistent angular distribution shapes");
    if (n != edist_.x.size())
      throw std::invalid_argument("one angular distribution is needed per "
                                  "tabulated outgoing energy");
    d_.n_adists = n;
    d_.max_points = adists_x.shape(1);
    d_.adists_x = ax_.data();
    d_.adists_p = ap_.data();
    d_.adists_type = types_.data();
    d_.adists_interp = interps_.data();
    d_.adists_dim = dims_.data();
    d_.edist = edist_.view();
    d_.Eout_min = edist_.x.front();
    d_.Eout_max = edist_.x.back();
  }

  double eval(double mu, double Eout) const { return d_.eval(mu, Eout); }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    return cm_legendre(d_, Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    return cm_histogram(d_, Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(const Array1D& Eouts, int order,
    const OptArray1D& mus_grid, const OptArray2D& wgts) const
  {
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> moments(d_.n_adists * (order + 1));
    d_.adist_moments(ptr_or_null(mus_grid), n_points(mus_grid),
      ptr_or_null(wgts), order + 1, moments.data());
    d_.integrate_pieces(Eouts.data(), n, moments.data(), order + 1, out.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    const Array1D& Eouts, const Array1D& mus) const
  {
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> bins(d_.n_adists * (n_mus - 1));
    d_.adist_bins(ptr_or_null(mus), n_mus, bins.data());
    d_.integrate_pieces(Eouts.data(), n, bins.data(), n_mus - 1, out.data());
    return out;
  }

private:
  std::vector<double> ax_;
  std::vector<double> ap_;
  std::vector<int> types_;
  std::vector<int> interps_;
  std::vector<int> dims_;
  OwnedTabular edist_;
  ndpp::Correlated d_ {};
};

//==============================================================================
// N-body phase space distribution
//==============================================================================

class NBody {
public:
  // The parameters at one incoming energy are computed on the Python side
  // (see ndpp.nbody.NBody)
  NBody(double Emax, double Estar, double C, double exponent)
  {
    d_.Emax = Emax;
    d_.Estar = Estar;
    d_.C = C;
    d_.exponent = exponent;
    d_.Eout_min = 0.;
    d_.Eout_max = Emax;
  }

  double Emax() const { return d_.Emax; }
  double Estar() const { return d_.Estar; }
  double C() const { return d_.C; }
  double exponent() const { return d_.exponent; }

  double eval(double mu, double Eout) const { return d_.eval(mu, Eout); }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    return cm_legendre(d_, Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    return cm_histogram(d_, Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(const Array1D& Eouts, int order) const
  {
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> grid(order + 1);
    d_.integrate_lab(
      Eouts.data(), n, nullptr, 0, order + 1, out.data(), grid.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    const Array1D& Eouts, const Array1D& mus) const
  {
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> grid(n_mus - 1);
    d_.integrate_lab(Eouts.data(), n, ptr_or_null(mus), n_mus, n_mus - 1,
      out.data(), grid.data());
    return out;
  }

private:
  ndpp::NBody d_ {};
};

//==============================================================================
// Two-body scattering, target at rest
//==============================================================================

class TwoBodyTAR {
public:
  TwoBodyTAR(
    const Array1D& ax, const Array1D& ap, int a_interp, double R, double awr)
    : adist_(ax, ap, a_interp)
  {
    d_.adist = adist_.view();
    d_.R = R;
    d_.awr = awr;
  }

  double to_lab(double w) const { return d_.to_lab(w); }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, int order) const
  {
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    d_.integrate_legendre(Ein, Eouts.data(), n, order, out.data());
    return out;
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> points(ndpp::TwoBodyTAR::max_points(n_mus));
    d_.integrate_histogram(
      Ein, Eouts.data(), n, ptr_or_null(mus), n_mus, out.data(), points.data());
    return out;
  }

private:
  OwnedTabular adist_;
  ndpp::TwoBodyTAR d_ {};
};

//==============================================================================
// Two-body scattering, free-gas target (Sanchez kernel, 'doppler' option)
//==============================================================================

class TwoBodyFGK {
public:
  TwoBodyFGK(const Array1D& ax, const Array1D& ap, int a_interp,
    const Array1D& xs_x, const Array1D& xs_y, const IntArray1D& breakpoints,
    const IntArray1D& interpolation, bool constant_xs, double Ein, double awr,
    double kT, double Eout_first, double Eout_last)
    : adist_(ax, ap, a_interp), xs_(xs_x, xs_y, breakpoints, interpolation)
  {
    auto& k = d_.kernel;
    k.adist = adist_.view();
    k.xs = xs_.view();
    k.constant_xs = constant_xs;
    k.beta = (awr + 1.) / awr;
    k.half_beta_2 = 0.25 * k.beta * k.beta;
    k.alpha = awr / kT;
    k.awr = awr;
    k.kT = kT;
    d_.Ein = Ein;
    int status = d_.set_range(Eout_first, Eout_last);
    if (status != 0)
      throw std::runtime_error(
        "Could not bound the free-gas kernel at Ein = " + std::to_string(Ein) +
        " eV (status " + std::to_string(status) + ")");
  }

  double Eout_min() const { return d_.Eout_min; }
  double Eout_max() const { return d_.Eout_max; }

  OutArray kernel(const Array1D& mus, double Eout) const
  {
    std::size_t n = mus.shape(0);
    auto out = zeros(n);
    d_.kernel.er_integral(
      ptr_or_null(mus), static_cast<int>(n), Eout, d_.Ein, out.data());
    return out;
  }

  OutArray integrate_cm_legendre(double Ein, const Array1D& Eouts, int order,
    const OptArray1D& mus_grid, const OptArray2D& wgts) const
  {
    (void)Ein;
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> fmu(n_points(mus_grid));
    std::vector<double> grid(order + 1);
    d_.integrate_legendre(Eouts.data(), n, order, ptr_or_null(mus_grid),
      n_points(mus_grid), ptr_or_null(wgts), out.data(), fmu.data(),
      grid.data());
    return out;
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    (void)Ein;
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> grid(n_mus - 1);
    d_.integrate_histogram(
      Eouts.data(), n, ptr_or_null(mus), n_mus, out.data(), grid.data());
    return out;
  }

private:
  OwnedTabular adist_;
  OwnedTabulated1D xs_;
  ndpp::TwoBodyFGK d_ {};
};

//==============================================================================
// Free gas with the constant cross section kernel (exact)
//==============================================================================

// Integrate the free-gas kernel over each outgoing group (Legendre moments
// when mus is empty, lab cosine bins otherwise). cm_mu and cm_pdf give the
// center-of-mass cosine PDF; empty means isotropic. Results are not
// normalized.
OutArray freegas_groups(double Ein, double awr, double kT, const Array1D& Eouts,
  int n_moments, const Array1D& mus, double tolerance, const Array1D& cm_mu,
  const Array1D& cm_pdf, bool cm_histogram)
{
  using ndpp::freegas_sab::MAX_MOMENTS;
  if (Ein <= 0. || awr <= 0. || kT <= 0.)
    throw std::invalid_argument("Ein, awr, and kT must be positive");
  if (n_moments < 1 || n_moments > MAX_MOMENTS)
    throw std::invalid_argument("between 1 and " + std::to_string(MAX_MOMENTS) +
                                " moments or cosine bins are supported");
  if (cm_mu.shape(0) != cm_pdf.shape(0) || cm_mu.shape(0) == 1)
    throw std::invalid_argument("cm_mu and cm_pdf must have the same length, "
                                "at least 2");
  int n = n_edges_checked(Eouts);

  ndpp::freegas_sab::Kernel k {};
  k.Ein = Ein;
  k.awr = awr;
  k.kT = kT;
  k.n_moments = n_moments;
  k.mus = ptr_or_null(mus);
  k.n_cm = static_cast<int>(cm_mu.shape(0));
  k.cm_histogram = cm_histogram;
  k.cm_mu = ptr_or_null(cm_mu);
  k.cm_pdf = ptr_or_null(cm_pdf);

  auto out = zeros(n - 1, n_moments);
  ndpp::freegas_sab::integrate_groups(
    k, Eouts.data(), n, tolerance, out.data());
  return out;
}

//==============================================================================
// Unit-base interpolation
//==============================================================================

// numpy.sum of a 1D array, in NumPy's summation order
double pairwise_sum(const Array1D& a)
{
  return ndpp::pairwise_sum(a.data(), a.shape(0));
}

// Unit-base interpolation of two tabular densities; returns (x, p)
nb::tuple interpolate_tabular_unit_base(
  const OwnedTabular& lo, const OwnedTabular& hi, double f)
{
  const std::size_t cap = lo.x.size() + hi.x.size();
  std::vector<double> x(cap), p(cap), scratch(cap);
  const std::size_t n = ndpp::interpolate_tabular_unit_base(
    lo.view(), hi.view(), f, x.data(), p.data(), scratch.data());
  OutArray xo = zeros(n), po = zeros(n);
  std::copy(x.begin(), x.begin() + n, xo.data());
  std::copy(p.begin(), p.begin() + n, po.data());
  return nb::make_tuple(xo, po);
}

// Unit-base interpolation of two tabulated functions; returns (x, y)
nb::tuple interpolate_tabulated1d_unit_base(
  const OwnedTabulated1D& lo, const OwnedTabulated1D& hi, double f)
{
  const std::size_t cap = lo.x.size() + hi.x.size();
  std::vector<double> x(cap), y(cap), scratch(cap);
  const std::size_t n = ndpp::interpolate_tabulated1d_unit_base(
    lo.view(), hi.view(), f, x.data(), y.data(), scratch.data());
  OutArray xo = zeros(n), yo = zeros(n);
  std::copy(x.begin(), x.begin() + n, xo.data());
  std::copy(y.begin(), y.begin() + n, yo.data());
  return nb::make_tuple(xo, yo);
}

//==============================================================================
// Energy-dependent tables
//==============================================================================

using SizeArray1D =
  nb::ndarray<const std::uint64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Int32Array1D =
  nb::ndarray<const std::int32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

std::vector<std::size_t> to_size_vector(const SizeArray1D& a)
{
  return std::vector<std::size_t>(a.data(), a.data() + a.shape(0));
}

// Check that offsets describe n_tables tables, each non-empty, covering an
// array of n values
void check_offsets(const std::vector<std::size_t>& offset, std::size_t n_tables,
  std::size_t n, const char* what)
{
  if (offset.size() != n_tables + 1 || offset.front() != 0 ||
      offset.back() != n)
    throw std::invalid_argument(std::string("inconsistent offsets of ") + what);
  for (std::size_t i = 0; i < n_tables; ++i) {
    if (offset[i + 1] <= offset[i])
      throw std::invalid_argument(std::string("empty table in ") + what);
  }
}

// Storage for an ndpp::TabularSet
struct OwnedTabularSet {
  std::vector<std::size_t> offset;
  std::vector<double> x;
  std::vector<double> p;
  std::vector<int> interpolation;

  OwnedTabularSet() = default;

  OwnedTabularSet(const SizeArray1D& offset_, const Array1D& x_,
    const Array1D& p_, const Int32Array1D& interpolation_)
    : offset(to_size_vector(offset_)), x(to_vector(x_)), p(to_vector(p_)),
      interpolation(
        interpolation_.data(), interpolation_.data() + interpolation_.shape(0))
  {
    if (x.size() != p.size())
      throw std::invalid_argument("tabular x and p must have equal lengths");
    check_offsets(offset, interpolation.size(), x.size(), "tabular set");
  }

  ndpp::TabularSet view() const
  {
    return {offset.data(), x.data(), p.data(), interpolation.data()};
  }
  std::size_t size() const { return interpolation.size(); }
};

// Storage for an ndpp::Tabulated1DSet
struct OwnedTabulated1DSet {
  std::vector<std::size_t> offset;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<std::size_t> region_offset;
  std::vector<long> breakpoints;
  std::vector<long> interpolation;

  OwnedTabulated1DSet(const SizeArray1D& offset_, const Array1D& x_,
    const Array1D& y_, const SizeArray1D& region_offset_,
    const IntArray1D& breakpoints_, const IntArray1D& interpolation_)
    : offset(to_size_vector(offset_)), x(to_vector(x_)), y(to_vector(y_)),
      region_offset(to_size_vector(region_offset_)),
      breakpoints(to_long_vector(breakpoints_)),
      interpolation(to_long_vector(interpolation_))
  {
    if (x.size() != y.size())
      throw std::invalid_argument("tabulated x and y must have equal lengths");
    if (breakpoints.size() != interpolation.size())
      throw std::invalid_argument("breakpoints and interpolation must have "
                                  "equal lengths");
    check_offsets(offset, size(), x.size(), "tabulated set");
    check_offsets(
      region_offset, size(), breakpoints.size(), "tabulated set regions");
  }

  ndpp::Tabulated1DSet view() const
  {
    return {offset.data(), x.data(), y.data(), region_offset.data(),
      breakpoints.data(), interpolation.data()};
  }
  std::size_t size() const { return offset.size() - 1; }
};

// Kalbach-Mann data at every tabulated incoming energy
class KalbachMannTable {
public:
  KalbachMannTable(const Array1D& energy, const OwnedTabularSet& edist,
    const OwnedTabulated1DSet& slope, const OwnedTabulated1DSet& precompound)
    : energy_(to_vector(energy)), edist_(edist), slope_(slope),
      precompound_(precompound)
  {
    const std::size_t n = energy_.size();
    if (n < 2 || edist_.size() != n || slope_.size() != n ||
        precompound_.size() != n)
      throw std::invalid_argument("Kalbach-Mann data needs at least two "
                                  "incoming energies and one table of each "
                                  "kind per energy");
    if (precompound_.offset != slope_.offset)
      throw std::invalid_argument("the precompound factor must share the "
                                  "slope's outgoing energy grids");
    d_.energy = energy_.data();
    d_.n_energy = n;
    d_.edist = edist_.view();
    d_.slope = slope_.view();
    d_.precompound = precompound_.view();
  }

  // Copies of the owned data would leave d_ pointing into the original
  KalbachMannTable(const KalbachMannTable&) = delete;
  KalbachMannTable& operator=(const KalbachMannTable&) = delete;

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    std::vector<double> work(d_.workspace_size());
    return cm_legendre(d_.at(Ein, work.data()), Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    std::vector<double> work(d_.workspace_size());
    return cm_histogram(d_.at(Ein, work.data()), Ein, Eouts, awr, mus);
  }

  // The outgoing energy density at Ein, as (x, p), for testing
  nb::tuple edist_at(double Ein) const
  {
    std::vector<double> work(d_.workspace_size());
    const ndpp::KalbachMann d = d_.at(Ein, work.data());
    OutArray x = zeros(d.edist.n), p = zeros(d.edist.n);
    std::copy(d.edist.x, d.edist.x + d.edist.n, x.data());
    std::copy(d.edist.p, d.edist.p + d.edist.n, p.data());
    return nb::make_tuple(x, p);
  }

  // The core table, for ReactionTable
  const ndpp::KalbachMannTable& view() const { return d_; }

private:
  std::vector<double> energy_;
  OwnedTabularSet edist_;
  OwnedTabulated1DSet slope_;
  OwnedTabulated1DSet precompound_;
  ndpp::KalbachMannTable d_ {};
};

// Correlated angle-energy data at every tabulated incoming energy
class CorrelatedTable {
public:
  CorrelatedTable(const Array1D& energy, const OwnedTabularSet& edist,
    const SizeArray1D& mu_offset, const OwnedTabularSet& mu, int mu_type)
    : energy_(to_vector(energy)), edist_(edist),
      mu_offset_(to_size_vector(mu_offset)), mu_(mu)
  {
    const std::size_t n = energy_.size();
    if (n < 2 || edist_.size() != n || mu_offset_.size() != n + 1)
      throw std::invalid_argument("correlated data needs at least two "
                                  "incoming energies and an outgoing energy "
                                  "table and cosine tables for each");
    check_offsets(mu_offset_, n, mu_.size(), "cosine tables");
    for (std::size_t i = 0; i < n; ++i) {
      if (mu_offset_[i + 1] - mu_offset_[i] !=
          edist_.offset[i + 1] - edist_.offset[i])
        throw std::invalid_argument("one cosine distribution is needed per "
                                    "tabulated outgoing energy");
    }
    if (mu_type != ndpp::ADIST_TABULAR && mu_type != ndpp::ADIST_DISCRETE)
      throw std::invalid_argument("cosine tables must be tabular or discrete");
    std::size_t max_mu = 0;
    for (std::size_t k = 0; k < mu_.size(); ++k)
      max_mu = std::max(max_mu, mu_.offset[k + 1] - mu_.offset[k]);

    d_.energy = energy_.data();
    d_.n_energy = n;
    d_.edist = edist_.view();
    d_.mu_offset = mu_offset_.data();
    d_.mu = mu_.view();
    d_.mu_type = mu_type;
    d_.max_mu_points = max_mu;
  }

  CorrelatedTable(const CorrelatedTable&) = delete;

  // Whether the cosine distributions are discrete
  bool discrete() const { return d_.mu_type == ndpp::ADIST_DISCRETE; }

  CorrelatedTable& operator=(const CorrelatedTable&) = delete;

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    Work w(d_);
    return cm_legendre(w.at(d_, Ein), Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    Work w(d_);
    return cm_histogram(w.at(d_, Ein), Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(double Ein, const Array1D& Eouts, int order,
    const OptArray1D& mus_grid, const OptArray2D& wgts) const
  {
    if (!mus_grid && d_.mu_type != ndpp::ADIST_DISCRETE)
      throw std::invalid_argument("continuous cosine distributions need the "
                                  "Legendre quadrature (mus_grid, wgts)");
    Work w(d_);
    const ndpp::Correlated d = w.at(d_, Ein);
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> moments(d.n_adists * (order + 1));
    d.adist_moments(ptr_or_null(mus_grid), n_points(mus_grid),
      ptr_or_null(wgts), order + 1, moments.data());
    d.integrate_pieces(Eouts.data(), n, moments.data(), order + 1, out.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    Work w(d_);
    const ndpp::Correlated d = w.at(d_, Ein);
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> bins(d.n_adists * (n_mus - 1));
    d.adist_bins(ptr_or_null(mus), n_mus, bins.data());
    d.integrate_pieces(Eouts.data(), n, bins.data(), n_mus - 1, out.data());
    return out;
  }

  // The core table, for ReactionTable
  const ndpp::CorrelatedTable& view() const { return d_; }

private:
  // Workspace of one interpolation
  struct Work {
    std::vector<double> work;
    std::vector<int> iwork;
    explicit Work(const ndpp::CorrelatedTable& d)
      : work(d.workspace_size()), iwork(d.int_workspace_size())
    {}
    ndpp::Correlated at(const ndpp::CorrelatedTable& d, double Ein)
    {
      return d.at(Ein, work.data(), iwork.data());
    }
  };

  std::vector<double> energy_;
  OwnedTabularSet edist_;
  std::vector<std::size_t> mu_offset_;
  OwnedTabularSet mu_;
  ndpp::CorrelatedTable d_ {};
};

// Uncorrelated angle-energy data at every tabulated incoming energy
class UncorrelatedTable {
public:
  UncorrelatedTable(const Array1D& energy_energy, const OwnedTabularSet& edist,
    bool energy_histogram, const Array1D& angle_energy,
    const OwnedTabularSet& adist)
    : energy_energy_(to_vector(energy_energy)), edist_(edist),
      angle_energy_(to_vector(angle_energy)), adist_(adist)
  {
    if (energy_energy_.size() < 2 || edist_.size() != energy_energy_.size())
      throw std::invalid_argument("uncorrelated data needs at least two "
                                  "incoming energies and an outgoing energy "
                                  "table for each");
    if (angle_energy_.size() == 1 || adist_.size() != angle_energy_.size())
      throw std::invalid_argument("cosine tables need at least two incoming "
                                  "energies and a table for each (or none "
                                  "for isotropic scattering)");
    d_.energy_energy = energy_energy_.data();
    d_.n_energy_energy = energy_energy_.size();
    d_.edist = edist_.view();
    d_.energy_histogram = energy_histogram;
    d_.angle_energy = angle_energy_.data();
    d_.n_angle_energy = angle_energy_.size();
    d_.adist = adist_.view();
  }

  // An analytic outgoing energy distribution (law: 1 Maxwell, 2 evaporation,
  // 3 Watt), with theta (or Watt's a) and Watt's b as functions of incoming
  // energy and the restriction energy u
  UncorrelatedTable(int law, const OwnedTabulated1D& theta,
    std::optional<OwnedTabulated1D> b, double u, const Array1D& angle_energy,
    const OwnedTabularSet& adist)
    : angle_energy_(to_vector(angle_energy)), adist_(adist),
      theta_(std::make_unique<OwnedTabulated1D>(theta))
  {
    if (law < ndpp::AnalyticEnergy::MAXWELL || law > ndpp::AnalyticEnergy::WATT)
      throw std::invalid_argument("unknown analytic energy law");
    if ((law == ndpp::AnalyticEnergy::WATT) != b.has_value())
      throw std::invalid_argument("b is needed for (only) the Watt law");
    if (angle_energy_.size() == 1 || adist_.size() != angle_energy_.size())
      throw std::invalid_argument("cosine tables need at least two incoming "
                                  "energies and a table for each (or none "
                                  "for isotropic scattering)");
    d_.analytic.law = law;
    d_.analytic.theta = theta_->view();
    if (b) {
      b_ = std::make_unique<OwnedTabulated1D>(*b);
      d_.analytic.b = b_->view();
    }
    d_.analytic.u = u;
    d_.angle_energy = angle_energy_.data();
    d_.n_angle_energy = angle_energy_.size();
    d_.adist = adist_.view();
  }

  UncorrelatedTable(const UncorrelatedTable&) = delete;
  UncorrelatedTable& operator=(const UncorrelatedTable&) = delete;

  // Whether the outgoing energy distribution is analytic
  bool analytic() const
  {
    return d_.analytic.law != ndpp::AnalyticEnergy::NONE;
  }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    std::vector<double> work(d_.workspace_size());
    return cm_legendre(at(Ein, work), Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    std::vector<double> work(d_.workspace_size());
    return cm_histogram(at(Ein, work), Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(double Ein, const Array1D& Eouts, int order,
    const OptArray1D& mus_grid, const OptArray2D& wgts) const
  {
    std::vector<double> work(d_.workspace_size());
    const ndpp::Uncorrelated d = at(Ein, work);
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> moments(order + 1);
    d.angle_moments(ptr_or_null(mus_grid), n_points(mus_grid),
      ptr_or_null(wgts), order + 1, moments.data());
    d.integrate_lab(Eouts.data(), n, moments.data(), order + 1, out.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    std::vector<double> work(d_.workspace_size());
    const ndpp::Uncorrelated d = at(Ein, work);
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> bins(n_mus - 1);
    d.angle_bins(ptr_or_null(mus), n_mus, bins.data());
    d.integrate_lab(Eouts.data(), n, bins.data(), n_mus - 1, out.data());
    return out;
  }

  // The core table, for ReactionTable
  const ndpp::UncorrelatedTable& view() const { return d_; }

private:
  // The distribution at Ein, with work sized by workspace_size()
  ndpp::Uncorrelated at(double Ein, std::vector<double>& work) const
  {
    const ndpp::Uncorrelated d = d_.at(Ein, work.data());
    if (d.edist.n == 0)
      throw std::runtime_error("the analytic energy distribution could not "
                               "be linearized");
    return d;
  }

  std::vector<double> energy_energy_;
  OwnedTabularSet edist_;
  std::vector<double> angle_energy_;
  OwnedTabularSet adist_;
  std::unique_ptr<OwnedTabulated1D> theta_;
  std::unique_ptr<OwnedTabulated1D> b_;
  ndpp::UncorrelatedTable d_ {};
};

// Two-body target-at-rest scattering at every tabulated incoming energy
class TwoBodyTARTable {
public:
  TwoBodyTARTable(const Array1D& energy, const OwnedTabularSet& adist,
    double awr, double q_value)
    : energy_(to_vector(energy)), adist_(adist)
  {
    if (energy_.size() == 1 || adist_.size() != energy_.size())
      throw std::invalid_argument("cosine tables need at least two incoming "
                                  "energies and a table for each (or none "
                                  "for isotropic scattering)");
    d_.energy = energy_.data();
    d_.n_energy = energy_.size();
    d_.adist = adist_.view();
    d_.awr = awr;
    d_.q_value = q_value;
  }

  TwoBodyTARTable(const TwoBodyTARTable&) = delete;
  TwoBodyTARTable& operator=(const TwoBodyTARTable&) = delete;

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, int order) const
  {
    std::vector<double> work(d_.workspace_size());
    const ndpp::TwoBodyTAR d = d_.at(Ein, work.data());
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    d.integrate_legendre(Ein, Eouts.data(), n, order, out.data());
    return out;
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    std::vector<double> work(d_.workspace_size());
    const ndpp::TwoBodyTAR d = d_.at(Ein, work.data());
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> points(ndpp::TwoBodyTAR::max_points(n_mus));
    d.integrate_histogram(
      Ein, Eouts.data(), n, ptr_or_null(mus), n_mus, out.data(), points.data());
    return out;
  }

  // The core table, for ReactionTable
  const ndpp::TwoBodyTARTable& view() const { return d_; }

private:
  std::vector<double> energy_;
  OwnedTabularSet adist_;
  ndpp::TwoBodyTARTable d_ {};
};

//==============================================================================
// Reactions and the adaptive incoming energy grid
// N-body phase space data
class NBodyTable {
public:
  NBodyTable(double total_mass, double awr, double q_value, int n_particles)
  {
    if (n_particles < 3 || n_particles > 5)
      throw std::invalid_argument("3, 4, or 5 particles are supported");
    d_.total_mass = total_mass;
    d_.awr = awr;
    d_.q_value = q_value;
    d_.n_particles = n_particles;
  }

  OutArray integrate_cm_legendre(
    double Ein, const Array1D& Eouts, double awr, int order) const
  {
    return cm_legendre(d_.at(Ein), Ein, Eouts, awr, order);
  }

  OutArray integrate_cm_histogram(
    double Ein, const Array1D& Eouts, double awr, const Array1D& mus) const
  {
    return cm_histogram(d_.at(Ein), Ein, Eouts, awr, mus);
  }

  OutArray integrate_lab_legendre(double Ein, const Array1D& Eouts, int order,
    const OptArray1D& /*mus_grid*/, const OptArray2D& /*wgts*/) const
  {
    int n = n_edges_checked(Eouts);
    auto out = zeros(n - 1, order + 1);
    std::vector<double> grid(order + 1);
    d_.at(Ein).integrate_lab(
      Eouts.data(), n, nullptr, 0, order + 1, out.data(), grid.data());
    return out;
  }

  OutArray integrate_lab_histogram(
    double Ein, const Array1D& Eouts, const Array1D& mus) const
  {
    int n = n_edges_checked(Eouts);
    int n_mus = static_cast<int>(mus.shape(0));
    auto out = zeros(n - 1, n_mus - 1);
    std::vector<double> grid(n_mus - 1);
    d_.at(Ein).integrate_lab(Eouts.data(), n, ptr_or_null(mus), n_mus,
      n_mus - 1, out.data(), grid.data());
    return out;
  }

  const ndpp::NBodyTable& view() const { return d_; }

private:
  ndpp::NBodyTable d_ {};
};

//==============================================================================

// Storage for an ndpp::Function1D
class Function1D {
public:
  // A tabulated function
  explicit Function1D(const OwnedTabulated1D& tabulated)
    : tabulated_(std::make_unique<OwnedTabulated1D>(tabulated))
  {
    f_.kind = ndpp::Function1D::TABULATED;
    f_.tabulated = tabulated_->view();
  }

  // A polynomial with coefficients coef (lowest order first), evaluated at
  // off + scl * x
  Function1D(const Array1D& coef, double off, double scl)
    : coef_(to_vector(coef))
  {
    if (coef_.empty())
      throw std::invalid_argument("a polynomial needs a coefficient");
    f_.kind = ndpp::Function1D::POLYNOMIAL;
    f_.coef = coef_.data();
    f_.n_coef = coef_.size();
    f_.off = off;
    f_.scl = scl;
  }

  Function1D(const Function1D&) = delete;
  Function1D& operator=(const Function1D&) = delete;

  double operator()(double x) const { return f_(x); }
  const ndpp::Function1D& view() const { return f_; }

private:
  std::unique_ptr<OwnedTabulated1D> tabulated_;
  std::vector<double> coef_;
  ndpp::Function1D f_ {};
};

// The core table of a distribution table object
ndpp::DistributionTable distribution_table(nb::handle h)
{
  ndpp::DistributionTable t {};
  if (nb::isinstance<KalbachMannTable>(h)) {
    t.kind = ndpp::DistributionTable::KALBACH_MANN;
    t.kalbach_mann = nb::cast<const KalbachMannTable&>(h).view();
  } else if (nb::isinstance<CorrelatedTable>(h)) {
    t.kind = ndpp::DistributionTable::CORRELATED;
    t.correlated = nb::cast<const CorrelatedTable&>(h).view();
  } else if (nb::isinstance<UncorrelatedTable>(h)) {
    t.kind = ndpp::DistributionTable::UNCORRELATED;
    t.uncorrelated = nb::cast<const UncorrelatedTable&>(h).view();
  } else if (nb::isinstance<NBodyTable>(h)) {
    t.kind = ndpp::DistributionTable::N_BODY;
    t.n_body = nb::cast<const NBodyTable&>(h).view();
  } else if (nb::isinstance<TwoBodyTARTable>(h)) {
    t.kind = ndpp::DistributionTable::TWO_BODY;
    t.two_body = nb::cast<const TwoBodyTARTable&>(h).view();
  } else {
    throw std::invalid_argument("unsupported distribution table");
  }
  return t;
}

// A reaction product's data for the C++ driver: the cross section, the
// yield, and the distributions (the *Table classes) with their
// applicabilities. The Python objects passed in are kept alive by this one.
class ReactionTable {
public:
  ReactionTable(const OwnedTabulated1D& xs, nb::object yield,
    nb::list distributions, nb::list applicability, bool center_of_mass,
    double q_value)
    : xs_(xs), yield_(yield), distributions_(distributions),
      applicability_(applicability)
  {
    const std::size_t n = nb::len(distributions);
    if (n == 0)
      throw std::invalid_argument("a reaction needs a distribution");
    if (n > 1 && nb::len(applicability) != n)
      throw std::invalid_argument("one applicability is needed per "
                                  "distribution");
    for (std::size_t d = 0; d < n; ++d)
      dist_.push_back(distribution_table(distributions[d]));
    for (std::size_t d = 0; n > 1 && d < n; ++d)
      app_.push_back(nb::cast<const Function1D&>(applicability[d]).view());

    r_.xs = xs_.view();
    r_.yield = nb::cast<const Function1D&>(yield).view();
    r_.distribution = dist_.data();
    r_.applicability = app_.empty() ? nullptr : app_.data();
    r_.n_distribution = static_cast<int>(n);
    r_.center_of_mass = center_of_mass;
    r_.q_value = q_value;
  }

  ReactionTable(const ReactionTable&) = delete;
  ReactionTable& operator=(const ReactionTable&) = delete;

  const ndpp::ReactionTable& view() const { return r_; }

private:
  OwnedTabulated1D xs_;
  nb::object yield_;
  nb::list distributions_;
  nb::list applicability_;
  std::vector<ndpp::DistributionTable> dist_;
  std::vector<ndpp::Function1D> app_;
  ndpp::ReactionTable r_ {};
};

// The fission neutron products of a reaction, for the C++ driver. Each
// product is a tuple (column, yield, distributions, applicability), with
// the arguments of ReactionTable.
class ChiTable {
public:
  ChiTable(
    nb::list products, int n_delayed, bool center_of_mass, double q_value)
    : products_(products)
  {
    const std::size_t n = nb::len(products);
    dist_.resize(n);
    app_.resize(n);
    for (std::size_t p = 0; p < n; ++p) {
      nb::tuple t = nb::cast<nb::tuple>(products[p]);
      if (nb::len(t) != 4)
        throw std::invalid_argument("products are (column, yield, "
                                    "distributions, applicability)");
      const int column = nb::cast<int>(t[0]);
      if (column < 1 || column > 1 + n_delayed)
        throw std::invalid_argument("invalid spectrum column");
      nb::list dists = nb::cast<nb::list>(t[2]);
      nb::list apps = nb::cast<nb::list>(t[3]);
      const std::size_t nd = nb::len(dists);
      if (nd == 0)
        throw std::invalid_argument("a product needs a distribution");
      if (nd > 1 && nb::len(apps) != nd)
        throw std::invalid_argument("one applicability is needed per "
                                    "distribution");
      for (std::size_t d = 0; d < nd; ++d)
        dist_[p].push_back(distribution_table(dists[d]));
      for (std::size_t d = 0; nd > 1 && d < nd; ++d)
        app_[p].push_back(nb::cast<const Function1D&>(apps[d]).view());
      ndpp::ChiProduct cp {};
      cp.column = column;
      cp.yield = nb::cast<const Function1D&>(t[1]).view();
      cp.n_distribution = static_cast<int>(nd);
      prod_.push_back(cp);
    }
    // Point into the vectors only once they are complete
    for (std::size_t p = 0; p < n; ++p) {
      prod_[p].distribution = dist_[p].data();
      prod_[p].applicability = app_[p].empty() ? nullptr : app_[p].data();
    }
    c_.product = prod_.data();
    c_.n_product = static_cast<int>(n);
    c_.n_delayed = n_delayed;
    c_.center_of_mass = center_of_mass;
    c_.q_value = q_value;
  }

  ChiTable(const ChiTable&) = delete;
  ChiTable& operator=(const ChiTable&) = delete;

  const ndpp::ChiTable& view() const { return c_; }

private:
  nb::list products_;
  std::vector<std::vector<ndpp::DistributionTable>> dist_;
  std::vector<std::vector<ndpp::Function1D>> app_;
  std::vector<ndpp::ChiProduct> prod_;
  ndpp::ChiTable c_ {};
};

// One elastic component of a thermal scattering table (see
// ndpp::ThermalElastic); built with the static constructors
class ThermalElastic {
public:
  // Bragg edges and cumulative structure factors
  static ThermalElastic* coherent(
    const Array1D& bragg_edges, const Array1D& factors)
  {
    auto* t = new ThermalElastic();
    t->a_ = to_vector(bragg_edges);
    t->b_ = to_vector(factors);
    if (t->a_.size() != t->b_.size() || t->a_.empty())
      throw std::invalid_argument("bragg_edges and factors must have the "
                                  "same, non-zero length");
    t->e_.kind = ndpp::ThermalElastic::COHERENT;
    t->e_.bragg_edges = t->a_.data();
    t->e_.factors = t->b_.data();
    t->e_.n_bragg = static_cast<int>(t->a_.size());
    return t;
  }

  // Equiprobable cosines (flattened, n_mu per tabulated energy of xs)
  static ThermalElastic* incoherent_discrete(
    const OwnedTabulated1D& xs, const Array1D& mu_out, int n_mu)
  {
    auto* t = new ThermalElastic();
    t->xs_ = std::make_unique<OwnedTabulated1D>(xs);
    t->a_ = to_vector(mu_out);
    if (n_mu < 1 || xs.x.size() < 2 ||
        t->a_.size() != xs.x.size() * static_cast<std::size_t>(n_mu))
      throw std::invalid_argument("mu_out must hold n_mu cosines at each of "
                                  "at least two cross section energies");
    t->e_.kind = ndpp::ThermalElastic::INCOHERENT_DISCRETE;
    t->e_.xs = t->xs_->view();
    t->e_.mu_out = t->a_.data();
    t->e_.n_mu = n_mu;
    return t;
  }

  // The analytic distribution with Debye-Waller integral debye_waller; the
  // cross section is tabulated (xs) or, when xs is None, the analytic one of
  // openmc.data.IncoherentElastic(bound_xs, xs_debye_waller)
  static ThermalElastic* incoherent(std::optional<OwnedTabulated1D> xs,
    double bound_xs, double xs_debye_waller, double debye_waller,
    const Array1D& gl_x, const Array1D& gl_w)
  {
    auto* t = new ThermalElastic();
    t->e_.kind = ndpp::ThermalElastic::INCOHERENT;
    if (xs) {
      t->xs_ = std::make_unique<OwnedTabulated1D>(*xs);
      t->e_.xs = t->xs_->view();
    }
    t->e_.xs_analytic = !xs;
    t->e_.bound_xs = bound_xs;
    t->e_.xs_debye_waller = xs_debye_waller;
    t->e_.debye_waller = debye_waller;
    t->a_ = to_vector(gl_x);
    t->b_ = to_vector(gl_w);
    if (t->a_.size() != t->b_.size() || t->a_.empty())
      throw std::invalid_argument("gl_x and gl_w must have the same, "
                                  "non-zero length");
    t->e_.gl_x = t->a_.data();
    t->e_.gl_w = t->b_.data();
    t->e_.n_gl = static_cast<int>(t->a_.size());
    return t;
  }

  ThermalElastic(const ThermalElastic&) = delete;
  ThermalElastic& operator=(const ThermalElastic&) = delete;

  const ndpp::ThermalElastic& view() const { return e_; }

private:
  ThermalElastic() = default;
  std::unique_ptr<OwnedTabulated1D> xs_;
  std::vector<double> a_;
  std::vector<double> b_;
  ndpp::ThermalElastic e_ {};
};

// The thermal scattering data of one temperature, for the C++ driver (see
// ndpp::ThermalTable). Discrete inelastic data gives Eout_data (flattened
// [incoming energy, outgoing energy]), mu_data (flattened [incoming energy,
// outgoing energy, cosine]) and wgt; continuous data gives the tabulated
// energies and the flattened [table, group, order or bin] results.
class ThermalTable {
public:
  ThermalTable(const OwnedTabulated1D& inelastic_xs, bool continuous,
    const Array1D& Eout_data, const Array1D& mu_data, const Array1D& wgt,
    int n_mu, const Array1D& energy, const Array1D& tables, bool nearest,
    nb::list elastic, double energy_max)
    : xs_(inelastic_xs), a_(to_vector(Eout_data)), b_(to_vector(mu_data)),
      c_(to_vector(wgt)), d_(to_vector(energy)), e_(to_vector(tables)),
      elastic_(elastic)
  {
    t_.inelastic_xs = xs_.view();
    t_.continuous = continuous;
    const std::size_t ne = xs_.x.size();
    if (continuous) {
      if (d_.size() < 2 || e_.size() % d_.size() != 0)
        throw std::invalid_argument("continuous data needs at least two "
                                    "tables");
      t_.energy = d_.data();
      t_.tables = e_.data();
      t_.n_table = static_cast<int>(d_.size());
      t_.nearest = nearest;
    } else {
      const std::size_t n_eout = c_.size();
      if (ne < 2 || n_eout == 0 || n_mu < 1 || a_.size() != ne * n_eout ||
          b_.size() != a_.size() * static_cast<std::size_t>(n_mu))
        throw std::invalid_argument("discrete data must be tabulated on the "
                                    "cross section energies");
      t_.Eout_data = a_.data();
      t_.mu_data = b_.data();
      t_.wgt = c_.data();
      t_.n_eout = static_cast<int>(n_eout);
      t_.n_mu = n_mu;
    }
    for (std::size_t c = 0; c < nb::len(elastic); ++c)
      parts_.push_back(nb::cast<const ThermalElastic&>(elastic[c]).view());
    t_.elastic = parts_.empty() ? nullptr : parts_.data();
    t_.n_elastic = static_cast<int>(parts_.size());
    t_.energy_max = energy_max;
  }

  ThermalTable(const ThermalTable&) = delete;
  ThermalTable& operator=(const ThermalTable&) = delete;

  const ndpp::ThermalTable& view() const { return t_; }

  // Number of groups times angles in each continuous table
  std::size_t table_size() const { return e_.size() / d_.size(); }

private:
  OwnedTabulated1D xs_;
  std::vector<double> a_, b_, c_, d_, e_;
  nb::list elastic_;
  std::vector<ndpp::ThermalElastic> parts_;
  ndpp::ThermalTable t_ {};
};

// Settings of a calculation, from the arrays given by Python
struct OwnedSettings {
  ndpp::Settings s {};

  OwnedSettings(const Array1D& Eouts, bool legendre, int order,
    const OptArray1D& mus, const OptArray1D& mus_grid, const OptArray2D& wgts,
    double awr, double kT, double freegas_cutoff, bool freegas_exact,
    double freegas_tolerance)
  {
    s.Eouts = Eouts.data();
    s.n_edges = n_edges_checked(Eouts);
    s.legendre = legendre;
    s.order = order;
    s.mus = ptr_or_null(mus);
    s.n_mus = n_points(mus);
    s.mus_grid = ptr_or_null(mus_grid);
    s.n_grid = n_points(mus_grid);
    s.wgts = ptr_or_null(wgts);
    s.awr = awr;
    s.kT = kT;
    s.freegas_cutoff = freegas_cutoff;
    s.freegas_exact = freegas_exact;
    s.freegas_tolerance = freegas_tolerance;
    if (legendre && order < 0)
      throw std::invalid_argument("order must be non-negative");
    if (!legendre && s.n_mus < 2)
      throw std::invalid_argument("at least two cosine bin edges needed");
    if (legendre && mus_grid && wgts &&
        (wgts->shape(0) != mus_grid->shape(0) ||
          static_cast<int>(wgts->shape(1)) != order + 1))
      throw std::invalid_argument("wgts must have shape (len(mus_grid), "
                                  "order + 1)");
  }
};

// Raised when the C++ driver cannot evaluate a reaction (the Python driver
// is used instead)
struct DriverUnsupported : std::runtime_error {
  using std::runtime_error::runtime_error;
};

// Results of a reaction (ReactionTable: do_by_rxn) or fission spectra
// (ChiTable: do_chi) at one incoming energy
template<class T>
OutArray evaluate_table(const T& r, double Ein, const Array1D& Eouts,
  bool legendre, int order, const OptArray1D& mus, const OptArray1D& mus_grid,
  const OptArray2D& wgts, double awr, double kT, double freegas_cutoff,
  bool freegas_exact, double freegas_tolerance)
{
  OwnedSettings os(Eouts, legendre, order, mus, mus_grid, wgts, awr, kT,
    freegas_cutoff, freegas_exact, freegas_tolerance);
  const ndpp::Settings& s = os.s;
  std::vector<double> work(r.view().workspace_size(s));
  std::vector<int> iwork(r.view().int_workspace_size() + 1);
  auto out = zeros(s.n_groups(), r.view().n_angle(s));
  const int status =
    r.view().evaluate(Ein, s, work.data(), iwork.data(), out.data());
  if (status == ndpp::EVAL_NONFINITE)
    throw std::domain_error("non-finite integrated distribution");
  if (status != ndpp::EVAL_OK)
    throw DriverUnsupported("the reaction needs the Python driver");
  return out;
}

// Adaptive grids of a reaction on each interval of Ein_grid (the
// evaluators._linearizer of each interval), computed in parallel. Returns
// the concatenated energies and results (shape (n, groups, angle)), in
// interval order, as the Python driver gathers them.
template<class T>
nb::tuple linearize_table(const T& r, const Array1D& Ein_grid, double tolerance,
  double min_rel_threshold, int num_threads, const Array1D& Eouts,
  bool legendre, int order, const OptArray1D& mus, const OptArray1D& mus_grid,
  const OptArray2D& wgts, double awr, double kT, double freegas_cutoff,
  bool freegas_exact, double freegas_tolerance)
{
  OwnedSettings os(Eouts, legendre, order, mus, mus_grid, wgts, awr, kT,
    freegas_cutoff, freegas_exact, freegas_tolerance);
  const ndpp::Settings s = os.s;
  const auto& rt = r.view();
  const long n_intervals = static_cast<long>(Ein_grid.shape(0)) - 1;
  if (n_intervals < 1)
    throw std::invalid_argument("at least two incoming energies needed");
  const double* E = Ein_grid.data();

  std::vector<std::vector<double>> energies(n_intervals), results(n_intervals);
  std::vector<int> status(n_intervals, ndpp::EVAL_OK);
  {
    nb::gil_scoped_release release;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
#endif
    for (long e = 0; e < n_intervals; ++e) {
      status[e] = ndpp::linearize(rt, s, E[e], E[e + 1], tolerance,
        min_rel_threshold, energies[e], results[e]);
    }
  }
  (void)num_threads;
  for (long e = 0; e < n_intervals; ++e) {
    if (status[e] == ndpp::EVAL_NONFINITE)
      throw std::domain_error("non-finite integrated distribution");
    if (status[e] != ndpp::EVAL_OK)
      throw DriverUnsupported("the reaction needs the Python driver");
  }

  std::size_t n = 0;
  for (const auto& en : energies)
    n += en.size();
  const std::size_t ng = s.n_groups(), na = rt.n_angle(s);
  auto* E_out = new double[n];
  auto* R_out = new double[n * ng * na];
  std::size_t k = 0;
  for (long e = 0; e < n_intervals; ++e) {
    std::copy(energies[e].begin(), energies[e].end(), E_out + k);
    std::copy(results[e].begin(), results[e].end(), R_out + k * ng * na);
    k += energies[e].size();
  }
  nb::capsule e_owner(
    E_out, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  nb::capsule r_owner(
    R_out, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  return nb::make_tuple(
    OutArray(E_out, {n}, e_owner), OutArray(R_out, {n, ng, na}, r_owner));
}

// Results of a distribution at each incoming energy, normalized so that the
// P0 moments (or all bins) sum to one, as evaluators._sab_table does for the
// tables of continuous S(a,b) data; computed in parallel. Returns an array
// indexed by [energy, group, order or bin].
OutArray integrate_tables(nb::handle distribution, const Array1D& energies,
  bool center_of_mass, double q_value, int num_threads, const Array1D& Eouts,
  bool legendre, int order, const OptArray1D& mus, const OptArray1D& mus_grid,
  const OptArray2D& wgts, double awr, double kT, double freegas_cutoff,
  bool freegas_exact, double freegas_tolerance)
{
  const ndpp::DistributionTable d = distribution_table(distribution);
  OwnedSettings os(Eouts, legendre, order, mus, mus_grid, wgts, awr, kT,
    freegas_cutoff, freegas_exact, freegas_tolerance);
  const ndpp::Settings s = os.s;
  const long ne = static_cast<long>(energies.shape(0));
  const std::size_t n = static_cast<std::size_t>(s.n_groups() * s.n_angle());
  const double* E = energies.data();
  auto* out = new double[ne * n]();
  nb::capsule owner(
    out, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  std::vector<int> status(ne, ndpp::EVAL_OK);
  {
    nb::gil_scoped_release release;
#ifdef _OPENMP
#pragma omp parallel num_threads(num_threads)
#endif
    {
      std::vector<double> work(d.workspace_size(s));
      std::vector<int> iwork(d.int_workspace_size() + 1);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (long e = 0; e < ne; ++e) {
        double* r = out + e * n;
        status[e] = d.integrate(
          E[e], center_of_mass, q_value, s, work.data(), iwork.data(), r);
        const double total =
          s.legendre ? ndpp::pairwise_sum(r, s.n_groups(), s.n_angle())
                     : ndpp::pairwise_sum(r, n);
        if (total > 0.) {
          for (std::size_t i = 0; i < n; ++i)
            r[i] = r[i] / total;
        }
      }
    }
  }
  (void)num_threads;
  for (long e = 0; e < ne; ++e) {
    if (status[e] != ndpp::EVAL_OK)
      throw DriverUnsupported("the distribution needs the Python driver");
  }
  return OutArray(out,
    {static_cast<std::size_t>(ne), static_cast<std::size_t>(s.n_groups()),
      static_cast<std::size_t>(s.n_angle())},
    owner);
}

//==============================================================================
// Whole sections
//==============================================================================

// Settings of a calculation that own copies of their arrays, so that they
// can be kept as a Python object (ndpp._core.Settings)
class SectionSettings {
public:
  SectionSettings(const Array1D& Eouts, bool legendre, int order,
    const OptArray1D& mus, const OptArray1D& mus_grid, const OptArray2D& wgts,
    double awr, double kT, double freegas_cutoff, bool freegas_exact,
    double freegas_tolerance)
    : eouts_(to_vector(Eouts))
  {
    // Validate as OwnedSettings does, then point at the copies
    OwnedSettings os(Eouts, legendre, order, mus, mus_grid, wgts, awr, kT,
      freegas_cutoff, freegas_exact, freegas_tolerance);
    s_ = os.s;
    if (mus)
      mus_ = to_vector(*mus);
    if (mus_grid)
      grid_ = to_vector(*mus_grid);
    if (wgts)
      wgts_.assign(
        wgts->data(), wgts->data() + wgts->shape(0) * wgts->shape(1));
    s_.Eouts = eouts_.data();
    s_.mus = mus_.empty() ? nullptr : mus_.data();
    s_.mus_grid = grid_.empty() ? nullptr : grid_.data();
    s_.wgts = wgts_.empty() ? nullptr : wgts_.data();
  }

  SectionSettings(const SectionSettings&) = delete;
  SectionSettings& operator=(const SectionSettings&) = delete;

  // A copy with other outgoing group boundaries (elastic scattering starts
  // its lowest group at zero)
  const ndpp::Settings& view() const { return s_; }

private:
  std::vector<double> eouts_, mus_, grid_, wgts_;
  ndpp::Settings s_ {};
};

// The results of a section as (energy, data, g_min, g_max), with data
// indexed by [energy, group, order or bin]
nb::tuple to_python(ndpp::Tabulated& t, std::size_t ng, std::size_t na)
{
  const std::size_t n = t.energy.size();
  auto* E = new double[n];
  auto* D = new double[n * ng * na];
  auto* lo = new std::int64_t[n];
  auto* hi = new std::int64_t[n];
  std::copy(t.energy.begin(), t.energy.end(), E);
  std::copy(t.data.begin(), t.data.end(), D);
  for (std::size_t e = 0; e < n; ++e) {
    lo[e] = t.range[e].gmin;
    hi[e] = t.range[e].gmax;
  }
  nb::capsule oe(E, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  nb::capsule od(D, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  nb::capsule ol(
    lo, [](void* p) noexcept { delete[] static_cast<std::int64_t*>(p); });
  nb::capsule oh(
    hi, [](void* p) noexcept { delete[] static_cast<std::int64_t*>(p); });
  using IntOut = nb::ndarray<nb::numpy, std::int64_t>;
  return nb::make_tuple(OutArray(E, {n}, oe), OutArray(D, {n, ng, na}, od),
    IntOut(lo, {n}, ol), IntOut(hi, {n}, oh));
}

void check_status(int status)
{
  if (status == ndpp::EVAL_NONFINITE)
    throw std::domain_error("non-finite integrated distribution");
  if (status != ndpp::EVAL_OK)
    throw DriverUnsupported("the section needs the Python driver");
}

// A section of one reaction normalized at each incoming energy: elastic
// scattering (with a top point) or thermal scattering (without)
template<class T>
nb::tuple process_normalized(const T& table, const Array1D& Ein_grid,
  double tolerance, double min_rel_threshold, int num_threads,
  const SectionSettings& settings, bool top_point)
{
  const ndpp::Settings s = settings.view();
  const auto& t = table.view();
  if (Ein_grid.shape(0) < 2)
    throw std::invalid_argument("at least two incoming energies needed");
  ndpp::Tabulated out;
  int status;
  {
    nb::gil_scoped_release release;
    status = ndpp::process_normalized(t, s, Ein_grid.data(), Ein_grid.shape(0),
      tolerance, min_rel_threshold, num_threads, top_point, out);
  }
  check_status(status);
  return to_python(out, s.n_groups(), t.n_angle(s));
}

// The inelastic section (see ndpp::process_inelastic): job j evaluates
// reaction job_reaction[j] for incoming group job_group[j] from the initial
// grid grid[offset[j]:offset[j + 1]]. Returns the nu-weighted and the plain
// results.
nb::tuple process_inelastic(nb::list reactions, const IntArray1D& job_group,
  const IntArray1D& job_reaction, const IntArray1D& offset, const Array1D& grid,
  double tolerance, double min_rel_threshold, int num_threads,
  const SectionSettings& settings)
{
  std::vector<ndpp::ReactionTable> rx;
  for (std::size_t r = 0; r < nb::len(reactions); ++r)
    rx.push_back(nb::cast<const ReactionTable&>(reactions[r]).view());
  const std::size_t n_jobs = job_group.shape(0);
  if (job_reaction.shape(0) != n_jobs || offset.shape(0) != n_jobs + 1 ||
      static_cast<std::size_t>(offset.data()[n_jobs]) != grid.shape(0))
    throw std::invalid_argument("inconsistent inelastic jobs");
  std::vector<int> jg(job_group.data(), job_group.data() + n_jobs);
  std::vector<int> jr(job_reaction.data(), job_reaction.data() + n_jobs);
  std::vector<std::size_t> off(offset.data(), offset.data() + n_jobs + 1);
  const ndpp::Settings s = settings.view();
  for (std::size_t j = 0; j < n_jobs; ++j) {
    if (jr[j] < 0 || jr[j] >= static_cast<int>(rx.size()) || jg[j] < 0 ||
        jg[j] >= s.n_groups())
      throw std::invalid_argument("invalid inelastic job");
  }

  ndpp::InelasticJobs jobs {rx.data(), static_cast<int>(rx.size()), jg.data(),
    jr.data(), off.data(), grid.data(), static_cast<int>(n_jobs)};
  ndpp::Tabulated nu, plain;
  int status;
  {
    nb::gil_scoped_release release;
    status = ndpp::process_inelastic(
      jobs, s, tolerance, min_rel_threshold, num_threads, nu, plain);
  }
  check_status(status);
  const std::size_t ng = s.n_groups(), na = s.n_angle();
  return nb::make_tuple(to_python(nu, ng, na), to_python(plain, ng, na));
}

// The fission spectra (see ndpp::process_chi): reaction r has its spectra,
// its cross section, and the initial grid grid[offset[r]:offset[r + 1]]
nb::tuple process_chi(nb::list reactions, nb::list xs, const IntArray1D& offset,
  const Array1D& grid, const Array1D& xs_grid, double tolerance,
  double min_rel_threshold, int num_threads, const SectionSettings& settings)
{
  const std::size_t n = nb::len(reactions);
  if (n == 0 || nb::len(xs) != n || offset.shape(0) != n + 1 ||
      static_cast<std::size_t>(offset.data()[n]) != grid.shape(0))
    throw std::invalid_argument("inconsistent fission reactions");
  std::vector<ndpp::ChiTable> rx;
  std::vector<ndpp::Tabulated1D> x;
  for (std::size_t r = 0; r < n; ++r) {
    rx.push_back(nb::cast<const ChiTable&>(reactions[r]).view());
    x.push_back(nb::cast<const OwnedTabulated1D&>(xs[r]).view());
    if (rx[r].n_delayed != rx[0].n_delayed)
      throw std::invalid_argument("reactions with different delayed groups");
  }
  std::vector<std::size_t> off(offset.data(), offset.data() + n + 1);
  const ndpp::Settings s = settings.view();
  ndpp::ChiJobs jobs {rx.data(), x.data(), static_cast<int>(n), off.data(),
    grid.data(), xs_grid.data(), xs_grid.shape(0)};
  ndpp::Tabulated out;
  int status;
  {
    nb::gil_scoped_release release;
    status = ndpp::process_chi(
      jobs, s, tolerance, min_rel_threshold, num_threads, out);
  }
  check_status(status);
  return to_python(out, s.n_groups(), rx[0].n_angle(s));
}

} // namespace

//==============================================================================
// Module definition
//==============================================================================

NB_MODULE(_core, m)
{
  m.doc() = "Bindings of the NDPP C++ integration core. The classes here take "
            "plain arrays; use the wrappers in the ndpp package, which build "
            "them from openmc.data and openmc.stats objects.";

  m.attr("HISTOGRAM") = static_cast<int>(ndpp::HISTOGRAM);
  m.attr("LINLIN") = static_cast<int>(ndpp::LINLIN);
  m.attr("LINLOG") = static_cast<int>(ndpp::LINLOG);
  m.attr("LOGLIN") = static_cast<int>(ndpp::LOGLIN);
  m.attr("LOGLOG") = static_cast<int>(ndpp::LOGLOG);
  m.attr("ADIST_TABULAR") = static_cast<int>(ndpp::ADIST_TABULAR);
  m.attr("ADIST_UNIFORM") = static_cast<int>(ndpp::ADIST_UNIFORM);
  m.attr("ADIST_DISCRETE") = static_cast<int>(ndpp::ADIST_DISCRETE);
  m.attr("MAXWELL") = static_cast<int>(ndpp::AnalyticEnergy::MAXWELL);
  m.attr("EVAPORATION") = static_cast<int>(ndpp::AnalyticEnergy::EVAPORATION);
  m.attr("WATT") = static_cast<int>(ndpp::AnalyticEnergy::WATT);
  m.attr("FREEGAS_MAX_MOMENTS") = ndpp::freegas_sab::MAX_MOMENTS;

  nb::class_<Uncorrelated>(m, "Uncorrelated")
    .def(nb::init<const Array1D&, const Array1D&, int, const Array1D&,
           const Array1D&, int>(),
      "ax"_a, "ap"_a, "a_interp"_a, "ex"_a, "ep"_a, "e_interp"_a)
    .def("__call__", &Uncorrelated::eval, "mu"_a, "Eout"_a)
    .def("integrate_cm_legendre", &Uncorrelated::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &Uncorrelated::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &Uncorrelated::integrate_lab_legendre,
      "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_lab_histogram", &Uncorrelated::integrate_lab_histogram,
      "Eouts"_a, "mus"_a);

  nb::class_<KalbachMann>(m, "KalbachMann")
    .def(nb::init<const Array1D&, const Array1D&, const IntArray1D&,
           const IntArray1D&, const Array1D&, const Array1D&, const Array1D&,
           int>(),
      "slope_x"_a, "slope_y"_a, "breakpoints"_a, "interpolation"_a,
      "precompound"_a, "ex"_a, "ep"_a, "e_interp"_a)
    .def("__call__", &KalbachMann::eval, "mu"_a, "Eout"_a)
    .def("integrate_cm_legendre", &KalbachMann::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &KalbachMann::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "awr"_a, "mus"_a);

  nb::class_<Correlated>(m, "Correlated")
    .def(nb::init<const Array2D&, const Array2D&, const std::vector<int>&,
           const std::vector<int>&, const std::vector<int>&, const Array1D&,
           const Array1D&, int>(),
      "adists_x"_a, "adists_p"_a, "types"_a, "interps"_a, "dims"_a, "ex"_a,
      "ep"_a, "e_interp"_a)
    .def("__call__", &Correlated::eval, "mu"_a, "Eout"_a)
    .def("integrate_cm_legendre", &Correlated::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &Correlated::integrate_cm_histogram, "Ein"_a,
      "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &Correlated::integrate_lab_legendre,
      "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_lab_histogram", &Correlated::integrate_lab_histogram,
      "Eouts"_a, "mus"_a);

  nb::class_<NBody>(m, "NBody")
    .def(nb::init<double, double, double, double>(), "Emax"_a, "Estar"_a, "C"_a,
      "exponent"_a)
    .def_prop_ro("Emax", &NBody::Emax)
    .def_prop_ro("Estar", &NBody::Estar)
    .def_prop_ro("C", &NBody::C)
    .def_prop_ro("exponent", &NBody::exponent)
    .def("__call__", &NBody::eval, "mu"_a, "Eout"_a)
    .def("integrate_cm_legendre", &NBody::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &NBody::integrate_cm_histogram, "Ein"_a,
      "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &NBody::integrate_lab_legendre, "Eouts"_a,
      "order"_a)
    .def("integrate_lab_histogram", &NBody::integrate_lab_histogram, "Eouts"_a,
      "mus"_a);

  nb::class_<TwoBodyTAR>(m, "TwoBodyTAR")
    .def(nb::init<const Array1D&, const Array1D&, int, double, double>(),
      "ax"_a, "ap"_a, "a_interp"_a, "R"_a, "awr"_a)
    .def("to_lab", &TwoBodyTAR::to_lab, "w"_a)
    .def("integrate_cm_legendre", &TwoBodyTAR::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "order"_a)
    .def("integrate_cm_histogram", &TwoBodyTAR::integrate_cm_histogram, "Ein"_a,
      "Eouts"_a, "mus"_a);

  nb::class_<TwoBodyFGK>(m, "TwoBodyFGK")
    .def(nb::init<const Array1D&, const Array1D&, int, const Array1D&,
           const Array1D&, const IntArray1D&, const IntArray1D&, bool, double,
           double, double, double, double>(),
      "ax"_a, "ap"_a, "a_interp"_a, "xs_x"_a, "xs_y"_a, "breakpoints"_a,
      "interpolation"_a, "constant_xs"_a, "Ein"_a, "awr"_a, "kT"_a,
      "Eout_first"_a, "Eout_last"_a)
    .def_prop_ro("Eout_min", &TwoBodyFGK::Eout_min)
    .def_prop_ro("Eout_max", &TwoBodyFGK::Eout_max)
    .def("kernel", &TwoBodyFGK::kernel, "mus"_a, "Eout"_a)
    .def("integrate_cm_legendre", &TwoBodyFGK::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_cm_histogram", &TwoBodyFGK::integrate_cm_histogram, "Ein"_a,
      "Eouts"_a, "mus"_a);

  m.def("freegas_groups", &freegas_groups, "Ein"_a, "awr"_a, "kT"_a, "Eouts"_a,
    "n_moments"_a, "mus"_a, "tolerance"_a, "cm_mu"_a, "cm_pdf"_a,
    "cm_histogram"_a);

  nb::class_<OwnedTabular>(m, "Tabular")
    .def(nb::init<const Array1D&, const Array1D&, int>(), "x"_a, "p"_a,
      "interpolation"_a);
  nb::class_<OwnedTabulated1D>(m, "Tabulated1D")
    .def(nb::init<const Array1D&, const Array1D&, const IntArray1D&,
           const IntArray1D&>(),
      "x"_a, "y"_a, "breakpoints"_a, "interpolation"_a);
  m.def("pairwise_sum", &pairwise_sum, "a"_a);
  m.def("interpolate_tabular_unit_base", &interpolate_tabular_unit_base, "lo"_a,
    "hi"_a, "f"_a);
  m.def("interpolate_tabulated1d_unit_base", &interpolate_tabulated1d_unit_base,
    "lo"_a, "hi"_a, "f"_a);

  nb::class_<OwnedTabularSet>(m, "TabularSet")
    .def(nb::init<const SizeArray1D&, const Array1D&, const Array1D&,
           const Int32Array1D&>(),
      "offset"_a, "x"_a, "p"_a, "interpolation"_a);
  nb::class_<OwnedTabulated1DSet>(m, "Tabulated1DSet")
    .def(nb::init<const SizeArray1D&, const Array1D&, const Array1D&,
           const SizeArray1D&, const IntArray1D&, const IntArray1D&>(),
      "offset"_a, "x"_a, "y"_a, "region_offset"_a, "breakpoints"_a,
      "interpolation"_a);
  nb::class_<KalbachMannTable>(m, "KalbachMannTable")
    .def(nb::init<const Array1D&, const OwnedTabularSet&,
           const OwnedTabulated1DSet&, const OwnedTabulated1DSet&>(),
      "energy"_a, "edist"_a, "slope"_a, "precompound"_a)
    .def("integrate_cm_legendre", &KalbachMannTable::integrate_cm_legendre,
      "Ein"_a, "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &KalbachMannTable::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "awr"_a, "mus"_a)
    .def("edist_at", &KalbachMannTable::edist_at, "Ein"_a);

  nb::class_<CorrelatedTable>(m, "CorrelatedTable")
    .def(nb::init<const Array1D&, const OwnedTabularSet&, const SizeArray1D&,
           const OwnedTabularSet&, int>(),
      "energy"_a, "edist"_a, "mu_offset"_a, "mu"_a, "mu_type"_a)
    .def("integrate_cm_legendre", &CorrelatedTable::integrate_cm_legendre,
      "Ein"_a, "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &CorrelatedTable::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &CorrelatedTable::integrate_lab_legendre,
      "Ein"_a, "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_lab_histogram", &CorrelatedTable::integrate_lab_histogram,
      "Ein"_a, "Eouts"_a, "mus"_a)
    .def_prop_ro("discrete", &CorrelatedTable::discrete);

  nb::class_<UncorrelatedTable>(m, "UncorrelatedTable")
    .def(nb::init<const Array1D&, const OwnedTabularSet&, bool, const Array1D&,
           const OwnedTabularSet&>(),
      "energy_energy"_a, "edist"_a, "energy_histogram"_a, "angle_energy"_a,
      "adist"_a)
    .def(nb::init<int, const OwnedTabulated1D&, std::optional<OwnedTabulated1D>,
           double, const Array1D&, const OwnedTabularSet&>(),
      "law"_a, "theta"_a, "b"_a.none(), "u"_a, "angle_energy"_a, "adist"_a)
    .def_prop_ro("analytic", &UncorrelatedTable::analytic)
    .def("integrate_cm_legendre", &UncorrelatedTable::integrate_cm_legendre,
      "Ein"_a, "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &UncorrelatedTable::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &UncorrelatedTable::integrate_lab_legendre,
      "Ein"_a, "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_lab_histogram", &UncorrelatedTable::integrate_lab_histogram,
      "Ein"_a, "Eouts"_a, "mus"_a);

  nb::class_<TwoBodyTARTable>(m, "TwoBodyTARTable")
    .def(nb::init<const Array1D&, const OwnedTabularSet&, double, double>(),
      "energy"_a, "adist"_a, "awr"_a, "q_value"_a)
    .def("integrate_cm_legendre", &TwoBodyTARTable::integrate_cm_legendre,
      "Ein"_a, "Eouts"_a, "order"_a)
    .def("integrate_cm_histogram", &TwoBodyTARTable::integrate_cm_histogram,
      "Ein"_a, "Eouts"_a, "mus"_a);

  nb::class_<Function1D>(m, "Function1D")
    .def(nb::init<const OwnedTabulated1D&>(), "tabulated"_a)
    .def(nb::init<const Array1D&, double, double>(), "coef"_a, "off"_a, "scl"_a)
    .def("__call__", &Function1D::operator(), "x"_a);
  nb::class_<ReactionTable>(m, "ReactionTable")
    .def(nb::init<const OwnedTabulated1D&, nb::object, nb::list, nb::list, bool,
           double>(),
      "xs"_a, "yield_"_a, "distributions"_a, "applicability"_a,
      "center_of_mass"_a, "q_value"_a);
  nb::exception<DriverUnsupported>(m, "DriverUnsupported");
  nb::class_<ChiTable>(m, "ChiTable")
    .def(nb::init<nb::list, int, bool, double>(), "products"_a, "n_delayed"_a,
      "center_of_mass"_a, "q_value"_a);
  m.def("evaluate_chi", &evaluate_table<ChiTable>, "chi"_a, "Ein"_a, "Eouts"_a,
    "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
    "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
    "freegas_tolerance"_a);
  m.def("linearize_chi", &linearize_table<ChiTable>, "chi"_a, "Ein_grid"_a,
    "tolerance"_a, "min_rel_threshold"_a, "num_threads"_a, "Eouts"_a,
    "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
    "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
    "freegas_tolerance"_a);
  m.def("evaluate_reaction", &evaluate_table<ReactionTable>, "reaction"_a,
    "Ein"_a, "Eouts"_a, "legendre"_a, "order"_a, "mus"_a.none(),
    "mus_grid"_a.none(), "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a,
    "freegas_exact"_a, "freegas_tolerance"_a);
  m.def("linearize_reaction", &linearize_table<ReactionTable>, "reaction"_a,
    "Ein_grid"_a, "tolerance"_a, "min_rel_threshold"_a, "num_threads"_a,
    "Eouts"_a, "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
    "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
    "freegas_tolerance"_a);

  nb::class_<ThermalElastic>(m, "ThermalElastic")
    .def_static("coherent", &ThermalElastic::coherent, "bragg_edges"_a,
      "factors"_a, nb::rv_policy::take_ownership)
    .def_static("incoherent_discrete", &ThermalElastic::incoherent_discrete,
      "xs"_a, "mu_out"_a, "n_mu"_a, nb::rv_policy::take_ownership)
    .def_static("incoherent", &ThermalElastic::incoherent, "xs"_a.none(),
      "bound_xs"_a, "xs_debye_waller"_a, "debye_waller"_a, "gl_x"_a, "gl_w"_a,
      nb::rv_policy::take_ownership);
  nb::class_<ThermalTable>(m, "ThermalTable")
    .def(nb::init<const OwnedTabulated1D&, bool, const Array1D&, const Array1D&,
           const Array1D&, int, const Array1D&, const Array1D&, bool, nb::list,
           double>(),
      "inelastic_xs"_a, "continuous"_a, "Eout_data"_a, "mu_data"_a, "wgt"_a,
      "n_mu"_a, "energy"_a, "tables"_a, "nearest"_a, "elastic"_a,
      "energy_max"_a);
  m.def("evaluate_thermal", &evaluate_table<ThermalTable>, "thermal"_a, "Ein"_a,
    "Eouts"_a, "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
    "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
    "freegas_tolerance"_a);
  m.def("linearize_thermal", &linearize_table<ThermalTable>, "thermal"_a,
    "Ein_grid"_a, "tolerance"_a, "min_rel_threshold"_a, "num_threads"_a,
    "Eouts"_a, "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
    "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
    "freegas_tolerance"_a);
  m.def("integrate_tables", &integrate_tables, "distribution"_a, "energies"_a,
    "center_of_mass"_a, "q_value"_a, "num_threads"_a, "Eouts"_a, "legendre"_a,
    "order"_a, "mus"_a.none(), "mus_grid"_a.none(), "wgts"_a.none(), "awr"_a,
    "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a, "freegas_tolerance"_a);

  nb::class_<SectionSettings>(m, "Settings")
    .def(
      nb::init<const Array1D&, bool, int, const OptArray1D&, const OptArray1D&,
        const OptArray2D&, double, double, double, bool, double>(),
      "Eouts"_a, "legendre"_a, "order"_a, "mus"_a.none(), "mus_grid"_a.none(),
      "wgts"_a.none(), "awr"_a, "kT"_a, "freegas_cutoff"_a, "freegas_exact"_a,
      "freegas_tolerance"_a);
  m.def(
    "process_elastic",
    [](const ReactionTable& t, const Array1D& grid, double tol, double thr,
      int nt, const SectionSettings& st) {
      return process_normalized(t, grid, tol, thr, nt, st, true);
    },
    "reaction"_a, "Ein_grid"_a, "tolerance"_a, "min_rel_threshold"_a,
    "num_threads"_a, "settings"_a);
  m.def(
    "process_thermal",
    [](const ThermalTable& t, const Array1D& grid, double tol, double thr,
      int nt, const SectionSettings& st) {
      return process_normalized(t, grid, tol, thr, nt, st, false);
    },
    "thermal"_a, "Ein_grid"_a, "tolerance"_a, "min_rel_threshold"_a,
    "num_threads"_a, "settings"_a);
  m.def("process_inelastic", &process_inelastic, "reactions"_a, "job_group"_a,
    "job_reaction"_a, "offset"_a, "grid"_a, "tolerance"_a,
    "min_rel_threshold"_a, "num_threads"_a, "settings"_a);
  m.def("process_chi", &process_chi, "reactions"_a, "xs"_a, "offset"_a,
    "grid"_a, "xs_grid"_a, "tolerance"_a, "min_rel_threshold"_a,
    "num_threads"_a, "settings"_a);

  nb::class_<NBodyTable>(m, "NBodyTable")
    .def(nb::init<double, double, double, int>(), "total_mass"_a, "awr"_a,
      "q_value"_a, "n_particles"_a)
    .def("integrate_cm_legendre", &NBodyTable::integrate_cm_legendre, "Ein"_a,
      "Eouts"_a, "awr"_a, "order"_a)
    .def("integrate_cm_histogram", &NBodyTable::integrate_cm_histogram, "Ein"_a,
      "Eouts"_a, "awr"_a, "mus"_a)
    .def("integrate_lab_legendre", &NBodyTable::integrate_lab_legendre, "Ein"_a,
      "Eouts"_a, "order"_a, "mus_grid"_a.none(), "wgts"_a.none())
    .def("integrate_lab_histogram", &NBodyTable::integrate_lab_histogram,
      "Ein"_a, "Eouts"_a, "mus"_a);
}
