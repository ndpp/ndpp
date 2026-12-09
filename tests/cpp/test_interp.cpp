// Tests of the binary search, interpolation laws, and tabular distribution
// evaluation and integration in interp.hpp.
#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "interp.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("bisect matches Python's bisect.bisect_right", "[interp]")
{
  const double a[] = {1., 2., 2., 3., 5.};
  REQUIRE(ndpp::bisect(a, 0.5, 0, 5) == 0);
  REQUIRE(ndpp::bisect(a, 1., 0, 5) == 1);
  REQUIRE(ndpp::bisect(a, 2., 0, 5) == 3);
  REQUIRE(ndpp::bisect(a, 4., 0, 5) == 4);
  REQUIRE(ndpp::bisect(a, 9., 0, 5) == 5);
  // On a sub-range
  REQUIRE(ndpp::bisect(a, 9., 1, 3) == 3);
}

TEST_CASE("interpolate implements the ENDF laws", "[interp]")
{
  const double x = 3., x0 = 2., x1 = 5., y0 = 4., y1 = 10.;
  REQUIRE(ndpp::interpolate(x, x0, x1, y0, y1, ndpp::HISTOGRAM) == y0);
  REQUIRE_THAT(
    ndpp::interpolate(x, x0, x1, y0, y1, ndpp::LINLIN), WithinRel(6., 1e-15));
  REQUIRE_THAT(ndpp::interpolate(x, x0, x1, y0, y1, ndpp::LINLOG),
    WithinRel(y0 + std::log(x / x0) / std::log(x1 / x0) * (y1 - y0), 1e-15));
  REQUIRE_THAT(ndpp::interpolate(x, x0, x1, y0, y1, ndpp::LOGLIN),
    WithinRel(y0 * std::pow(y1 / y0, (x - x0) / (x1 - x0)), 1e-14));
  REQUIRE_THAT(ndpp::interpolate(x, x0, x1, y0, y1, ndpp::LOGLOG),
    WithinRel(
      y0 * std::pow(x / x0, std::log(y1 / y0) / std::log(x1 / x0)), 1e-14));

  // Every law reproduces the end points
  for (int law = ndpp::LINLIN; law <= ndpp::LOGLOG; ++law) {
    REQUIRE_THAT(
      ndpp::interpolate(x0, x0, x1, y0, y1, law), WithinRel(y0, 1e-15));
    REQUIRE_THAT(
      ndpp::interpolate(x1, x0, x1, y0, y1, law), WithinRel(y1, 1e-14));
  }
}

TEST_CASE(
  "interpolate returns the lower value on a zero-width interval", "[interp]")
{
  for (int law = ndpp::HISTOGRAM; law <= ndpp::LOGLOG; ++law) {
    const double y = ndpp::interpolate(2., 2., 2., 3., 7., law);
    REQUIRE(y == 3.);
  }
}

TEST_CASE("tabular_eval and tabular_pdf evaluate a density", "[interp]")
{
  const double x[] = {0., 1., 1., 3.};
  const double p[] = {0., 0.5, 0.25, 0.25};
  const ndpp::Tabular t {x, p, 4, ndpp::LINLIN};

  // Outside the data
  REQUIRE(ndpp::tabular_eval(t, -0.1) == 0.);
  REQUIRE(ndpp::tabular_eval(t, 3.1) == 0.);
  REQUIRE(ndpp::tabular_pdf(t, -0.1) == 0.);
  REQUIRE(ndpp::tabular_pdf(t, 3.1) == 0.);

  // Inside, including the end points and across the discontinuity at x = 1
  REQUIRE_THAT(ndpp::tabular_eval(t, 0.5), WithinRel(0.25, 1e-15));
  REQUIRE_THAT(ndpp::tabular_pdf(t, 0.5), WithinRel(0.25, 1e-15));
  REQUIRE(ndpp::tabular_eval(t, 0.) == 0.);
  REQUIRE(ndpp::tabular_eval(t, 3.) == 0.25);
  REQUIRE(ndpp::tabular_pdf(t, 2.) == 0.25);

  // The zero-width interval gives its lower value rather than a NaN
  REQUIRE(std::isfinite(ndpp::tabular_pdf(t, 1.)));
}

TEST_CASE("tabular_integral integrates each law", "[interp]")
{
  const double x[] = {1., 2., 4.};
  const double p[] = {1., 3., 2.};

  // Histogram: 1 * 1 + 3 * 2
  const ndpp::Tabular hist {x, p, 3, ndpp::HISTOGRAM};
  REQUIRE_THAT(ndpp::tabular_integral(hist, 0., 10.), WithinRel(7., 1e-15));
  REQUIRE_THAT(ndpp::tabular_integral(hist, 1.5, 3.), WithinRel(3.5, 1e-15));

  // Linear-linear: trapezoids, 2 + 5
  const ndpp::Tabular lin {x, p, 3, ndpp::LINLIN};
  REQUIRE_THAT(ndpp::tabular_integral(lin, 1., 4.), WithinRel(7., 1e-15));
  // Partial: p(1.5) = 2, so the integral over [1.5, 2] is 0.5 * (2 + 3) / 2
  REQUIRE_THAT(ndpp::tabular_integral(lin, 1.5, 2.), WithinRel(1.25, 1e-15));

  // Log-log: p = x^b on each interval, integrated in closed form
  const ndpp::Tabular loglog {x, p, 3, ndpp::LOGLOG};
  auto exact = [&](double a, double b, double xa, double ya, double xb,
                 double yb) {
    const double s = std::log(yb / ya) / std::log(xb / xa);
    return ya / std::pow(xa, s) * (std::pow(b, s + 1.) - std::pow(a, s + 1.)) /
           (s + 1.);
  };
  const double ref =
    exact(1., 2., 1., 1., 2., 3.) + exact(2., 4., 2., 3., 4., 2.);
  REQUIRE_THAT(ndpp::tabular_integral(loglog, 1., 4.), WithinRel(ref, 1e-10));

  // Empty and reversed ranges
  REQUIRE(ndpp::tabular_integral(lin, 3., 3.) == 0.);
  REQUIRE(ndpp::tabular_integral(lin, 3., 2.) == 0.);
  REQUIRE(ndpp::tabular_integral(lin, 5., 6.) == 0.);
}

TEST_CASE("tabulated1d_eval uses the interpolation regions", "[interp]")
{
  // Histogram on [1, 2], linear-linear on [2, 4]
  const double x[] = {1., 2., 4.};
  const double y[] = {1., 3., 5.};
  const long breakpoints[] = {2, 3};
  const long interpolation[] = {ndpp::HISTOGRAM, ndpp::LINLIN};
  const ndpp::Tabulated1D f {x, y, 3, breakpoints, interpolation, 2};

  std::size_t idx;
  int law;
  REQUIRE(ndpp::tabulated1d_eval(f, 1.5, &idx, &law) == 1.);
  REQUIRE(idx == 0);
  REQUIRE(law == ndpp::HISTOGRAM);
  REQUIRE_THAT(ndpp::tabulated1d_eval(f, 3., &idx, &law), WithinRel(4., 1e-15));
  REQUIRE(idx == 1);
  REQUIRE(law == ndpp::LINLIN);
  // Extrapolated past the end from the last interval
  REQUIRE_THAT(ndpp::tabulated1d_eval(f, 5.), WithinRel(6., 1e-15));
}

TEST_CASE(
  "tabulated1d_eval matches openmc.data.Tabulated1D regions", "[interp]")
{
  // Three regions with 1-based breakpoints 2, 4, 5: histogram on [1, 2],
  // linear-linear on [2, 3] and [3, 4], log-log on [4, 8]. In OpenMC,
  // Tabulated1D([1, 2, 3, 4, 8], [1, 2, 4, 6, 12], [2, 4, 5], [1, 2, 5])
  // gives these values.
  const double x[] = {1., 2., 3., 4., 8.};
  const double y[] = {1., 2., 4., 6., 12.};
  const long breakpoints[] = {2, 4, 5};
  const long interpolation[] = {ndpp::HISTOGRAM, ndpp::LINLIN, ndpp::LOGLOG};
  const ndpp::Tabulated1D f {x, y, 5, breakpoints, interpolation, 3};

  REQUIRE(ndpp::tabulated1d_eval(f, 1.5) == 1.);
  REQUIRE_THAT(ndpp::tabulated1d_eval(f, 2.5), WithinRel(3., 1e-15));
  REQUIRE_THAT(ndpp::tabulated1d_eval(f, 3.5), WithinRel(5., 1e-15));
  REQUIRE_THAT(ndpp::tabulated1d_eval(f, 6.), WithinRel(9., 1e-14));
}
