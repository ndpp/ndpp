// Tests of the special functions in special.hpp against SciPy.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "scipy_reference.hpp"
#include "special.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinULP;

TEST_CASE("eval_legendre matches scipy.special.eval_legendre", "[special]")
{
  for (int i = 0; i < ndpp_test::LEG_N_N; ++i) {
    const long n = ndpp_test::LEG_N[i];
    const double mu = ndpp_test::LEG_MU[i];
    INFO("n = " << n << ", mu = " << mu);
    // The port follows SciPy's algorithm step by step, so the results agree
    // to within rounding differences from floating-point contraction
    REQUIRE_THAT(
      ndpp::eval_legendre(n, mu), WithinULP(ndpp_test::LEG_VAL[i], 4) ||
                                    WithinAbs(ndpp_test::LEG_VAL[i], 1e-15));
  }
}

TEST_CASE("eval_legendre maps negative orders as SciPy does", "[special]")
{
  // P_{-n-1} = P_n
  for (long n = 0; n < 6; ++n) {
    REQUIRE(ndpp::eval_legendre(-n - 1, 0.37) == ndpp::eval_legendre(n, 0.37));
  }
}

TEST_CASE("add_legendre_moments accumulates f P_l(mu)", "[special]")
{
  constexpr int n = 11;
  for (double mu : {-1.0, -0.42, 0.0, 0.13, 0.9, 1.0}) {
    double out[n] = {};
    // Accumulate twice to check that the moments are added, not assigned
    ndpp::add_legendre_moments(n, mu, 0.75, out);
    ndpp::add_legendre_moments(n, mu, 0.25, out);
    for (int l = 0; l < n; ++l) {
      INFO("l = " << l << ", mu = " << mu);
      REQUIRE_THAT(out[l], WithinAbs(ndpp::eval_legendre(l, mu), 1e-14));
    }
  }

  // A single moment touches only out[0]
  double out[2] = {0., 0.};
  ndpp::add_legendre_moments(1, 0.5, 2.0, out);
  REQUIRE(out[0] == 2.0);
  REQUIRE(out[1] == 0.0);
}

TEST_CASE("i0e matches scipy.special.i0e", "[special]")
{
  for (int i = 0; i < ndpp_test::I0E_X_N; ++i) {
    INFO("x = " << ndpp_test::I0E_X[i]);
    REQUIRE_THAT(
      ndpp::i0e(ndpp_test::I0E_X[i]), WithinULP(ndpp_test::I0E_VAL[i], 4));
  }
}
