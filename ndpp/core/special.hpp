// Special functions used by the kernels, matching the SciPy implementations
// the Cython kernels called (scipy.special.eval_legendre for integer orders
// and scipy.special.i0e).
#pragma once

#include "common.hpp"

namespace ndpp {

// Legendre polynomial P_n(x) for an integer order, as SciPy's
// eval_legendre: a power series near x = 0 and the recurrence elsewhere
NDPP_HD inline double eval_legendre(long n, double x) {
  if (n < 0) n = -n - 1;
  if (n == 0) return 1.0;
  if (n == 1) return x;
  if (std::fabs(x) < 1e-5) {
    // Power series rather than recurrence due to loss of precision
    const long a = n / 2;
    double d = (a % 2 == 0) ? 1. : -1.;
    // Beta(a + 1, -+1/2) = Gamma(a + 1) Gamma(-+1/2) / Gamma(a + 1 -+ 1/2)
    if (n == 2 * a) {
      const double beta = std::exp(std::lgamma(a + 1.) - std::lgamma(a + 0.5)) *
                          (-2. * std::sqrt(PI));
      d *= -2. / beta;
    } else {
      const double beta = std::exp(std::lgamma(a + 1.) - std::lgamma(a + 1.5)) *
                          std::sqrt(PI);
      d *= 2. * x / beta;
    }
    double p = 0.;
    for (long kk = 0; kk < a + 1; ++kk) {
      p += d;
      d *= -2. * x * x * static_cast<double>(a - kk) *
           static_cast<double>(2 * n + 1 - 2 * a + 2 * kk) /
           (static_cast<double>(n + 2 * kk + 2 - 2 * a) *
            static_cast<double>(n + 2 * kk + 1 - 2 * a));
      if (std::fabs(d) < 1e-20 * std::fabs(p)) break;
    }
    return p;
  }
  double d = x - 1.;
  double p = x;
  for (long kk = 0; kk < n - 1; ++kk) {
    const double k = kk + 1.0;
    d = ((2. * k + 1.) / (k + 1.)) * (x - 1.) * p + (k / (k + 1.)) * d;
    p = d + p;
  }
  return p;
}

// Add f P_l(mu) to out[l] for l = 0, ..., n - 1 with the Bonnet recursion
NDPP_HD inline void add_legendre_moments(int n, double mu, double f,
                                         double* out) {
  double p_prev = 1., p = mu;
  out[0] += f;
  if (n > 1) out[1] += f * mu;
  for (int l = 1; l < n - 1; ++l) {
    const double p_next = ((2 * l + 1) * mu * p - l * p_prev) / (l + 1);
    out[l + 1] += f * p_next;
    p_prev = p;
    p = p_next;
  }
}

// Chebyshev series evaluation (Cephes chbevl)
NDPP_HD inline double chbevl(double x, const double* c, int n) {
  double b0 = c[0], b1 = 0., b2 = 0.;
  for (int i = 1; i < n; ++i) {
    b2 = b1;
    b1 = b0;
    b0 = x * b1 - b2 + c[i];
  }
  return 0.5 * (b0 - b2);
}

// Exponentially scaled modified Bessel function of order zero,
// exp(-|x|) I0(x) (Cephes i0e)
NDPP_HD inline double i0e(double x) {
  if (x < 0) x = -x;
  if (x <= 8.0) return chbevl(x / 2.0 - 2.0, I0E_A, I0E_A_N);
  return chbevl(32.0 / x - 2.0, I0E_B, I0E_B_N) / std::sqrt(x);
}

}  // namespace ndpp
