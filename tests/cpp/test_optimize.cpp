// Tests of brentq and fminbound in optimize.hpp against SciPy's
// scipy.optimize.brentq and minimize_scalar(method='bounded').
#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "optimize.hpp"
#include "scipy_reference.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinULP;

TEST_CASE("brentq matches scipy.optimize.brentq", "[optimize]")
{
  // The same functions and brackets as tools/gen_cpp_test_data.py
  int status;
  double roots[4];
  roots[0] = ndpp::brentq(
    [](double x) { return x * x * x - 2. * x - 5.; }, 2., 3., &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  roots[1] =
    ndpp::brentq([](double x) { return std::cos(x) - x; }, 0., 1., &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  roots[2] =
    ndpp::brentq([](double x) { return std::exp(x) - 10.; }, -5., 10., &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  roots[3] = ndpp::brentq(
    [](double x) { return std::tanh(50. * (x - 0.3)); }, -1., 2., &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);

  for (int i = 0; i < ndpp_test::BRENTQ_ROOT_N; ++i) {
    INFO("function " << i);
    REQUIRE_THAT(roots[i], WithinULP(ndpp_test::BRENTQ_ROOT[i], 4));
  }
}

TEST_CASE("brentq returns an endpoint that is a root", "[optimize]")
{
  int status;
  const double r =
    ndpp::brentq([](double x) { return x - 1.; }, 1., 2., &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  REQUIRE(r == 1.);
}

TEST_CASE("brentq reports a bracket without a sign change", "[optimize]")
{
  int status;
  ndpp::brentq([](double x) { return x * x + 1.; }, -1., 1., &status);
  REQUIRE(status == ndpp::OPT_SIGN_ERROR);
}

TEST_CASE("fminbound matches minimize_scalar(method='bounded')", "[optimize]")
{
  // The same functions and bounds as tools/gen_cpp_test_data.py
  int status;
  double x[4], f[4];
  x[0] = ndpp::fminbound([](double t) { return (t - 1.3) * (t - 1.3) + 0.5; },
    -2., 4., &f[0], &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  x[1] =
    ndpp::fminbound([](double t) { return -std::sin(t) * std::exp(-0.1 * t); },
      0., 3., &f[1], &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  x[2] = ndpp::fminbound(
    [](double t) { return std::fabs(t - 0.7); }, 0., 5., &f[2], &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);
  x[3] = ndpp::fminbound(
    [](double t) { return t * t * t * t - 3. * t; }, -1., 3., &f[3], &status);
  REQUIRE(status == ndpp::OPT_CONVERGED);

  for (int i = 0; i < ndpp_test::FMIN_X_N; ++i) {
    INFO("function " << i);
    REQUIRE_THAT(x[i], WithinULP(ndpp_test::FMIN_X[i], 4));
    REQUIRE_THAT(f[i], WithinULP(ndpp_test::FMIN_F[i], 4) ||
                         WithinAbs(ndpp_test::FMIN_F[i], 1e-15));
  }
}

TEST_CASE("fminbound reports a NaN objective", "[optimize]")
{
  int status;
  double f;
  ndpp::fminbound([](double) { return NAN; }, 0., 1., &f, &status);
  REQUIRE(status == ndpp::OPT_NAN);
}
