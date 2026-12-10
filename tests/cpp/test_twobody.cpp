// Tests of two-body scattering from a target at rest (twobody_tar.hpp).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

#include "special.hpp"
#include "twobody_tar.hpp"

using Catch::Matchers::WithinAbs;

namespace {

// Isotropic center-of-mass scattering: a histogram of 1/2 on [-1, 1]
const double ISO_X[2] = {-1., 1.};
const double ISO_P[2] = {0.5, 0.5};

ndpp::TwoBodyTAR isotropic(double awr, double R)
{
  ndpp::TwoBodyTAR d;
  d.adist = {ISO_X, ISO_P, 2, ndpp::HISTOGRAM};
  d.awr = awr;
  d.R = R;
  return d;
}

// The lab cosine of the two-body kinematics
double lab_cosine(double R, double w)
{
  return (1. + R * w) / std::sqrt(1. + R * R + 2. * R * w);
}

// Integral over w in [-1, 1] of P_l(mu(w)) / 2 with a composite Simpson rule
double reference_moment(double R, int l)
{
  const int n = 20000;
  const double h = 2. / n;
  double total = 0.;
  for (int i = 0; i <= n; ++i) {
    const double w = -1. + i * h;
    const double c = (i == 0 || i == n) ? 1. : (i % 2 == 1 ? 4. : 2.);
    total += c * ndpp::eval_legendre(l, lab_cosine(R, w));
  }
  return 0.5 * total * h / 3.;
}

} // namespace

TEST_CASE("to_lab follows the two-body kinematics for every R", "[twobody]")
{
  for (double R : {0.1, 0.5, 0.9, 1.5, 15.86, 235.}) {
    const ndpp::TwoBodyTAR d = isotropic(15.86, R);
    for (int i = 0; i <= 200; ++i) {
      const double w = -1. + 0.01 * i;
      INFO("R = " << R << ", w = " << w);
      const double mu = d.to_lab(w);
      REQUIRE(mu >= -1.);
      REQUIRE(mu <= 1.);
      if (R != 1. || w != -1.)
        REQUIRE_THAT(mu, WithinAbs(lab_cosine(R, w), 1e-15));
    }
  }
}

TEST_CASE("to_lab keeps the neutron forward for R < 1", "[twobody]")
{
  // Just above the threshold of a discrete level the center of mass moves
  // faster than the neutron within it: the lab cosine is 1 at w = -1 and
  // w = 1, with its minimum sqrt(1 - R^2) at w = -R
  const double R = 0.5;
  const ndpp::TwoBodyTAR d = isotropic(235., R);
  REQUIRE_THAT(d.to_lab(-1.), WithinAbs(1., 1e-15));
  REQUIRE_THAT(d.to_lab(1.), WithinAbs(1., 1e-15));
  REQUIRE_THAT(d.to_lab(-R), WithinAbs(std::sqrt(1. - R * R), 1e-15));
  for (int i = 0; i <= 100; ++i)
    REQUIRE(d.to_lab(-1. + 0.02 * i) >= std::sqrt(1. - R * R) - 1e-15);
}

TEST_CASE("to_lab is finite where the neutron stops (R = 1)", "[twobody]")
{
  const ndpp::TwoBodyTAR d = isotropic(1., 1.);
  REQUIRE(d.to_lab(-1.) == 0.);
  // sqrt((1 + w) / 2) near w = -1
  REQUIRE_THAT(d.to_lab(-1. + 1e-8), WithinAbs(std::sqrt(0.5e-8), 1e-12));
}

TEST_CASE("Legendre moments for R < 1 match a direct integral", "[twobody]")
{
  // Q < 0 just above threshold, with R = 0.5: one group holds every
  // outgoing energy
  const double awr = 235.;
  const double R = 0.5;
  const double Ein = 1.e6;
  const double Eouts[2] = {0., 2. * Ein};
  const int order = 5;
  double out[order + 1] = {};
  isotropic(awr, R).integrate_legendre(Ein, Eouts, 2, order, out);
  for (int l = 0; l <= order; ++l) {
    INFO("l = " << l);
    REQUIRE_THAT(out[l], WithinAbs(reference_moment(R, l), 1e-10));
  }
}

TEST_CASE("Histogram bins for R < 1 hold only forward cosines", "[twobody]")
{
  const double awr = 235.;
  const double R = 0.5;
  const double Ein = 1.e6;
  const double Eouts[2] = {0., 2. * Ein};
  const double mus[5] = {-1., -0.5, 0., 0.5, 1.};
  double out[4] = {};
  // Scratch space of max_points(5)
  double points[2 + ndpp::TwoBodyTAR::N_SCAN * 3];
  isotropic(awr, R).integrate_histogram(Ein, Eouts, 2, mus, 5, out, points);
  // Every lab cosine is at least sqrt(1 - R^2) = 0.866, in the last bin
  REQUIRE_THAT(out[0], WithinAbs(0., 1e-15));
  REQUIRE_THAT(out[1], WithinAbs(0., 1e-15));
  REQUIRE_THAT(out[2], WithinAbs(0., 1e-15));
  REQUIRE_THAT(out[3], WithinAbs(1., 1e-12));
}
