// Scalar root finding and minimization, ported from SciPy so the results
// match scipy.optimize.brentq and scipy.optimize.minimize_scalar(method=
// 'bounded'), which the Cython kernels called.
#pragma once

#include "common.hpp"

namespace ndpp {

// Status of brentq and fminbound
enum OptimizeStatus : int {
  OPT_CONVERGED = 0,
  OPT_SIGN_ERROR = -1,     // brentq: f(a) and f(b) have the same sign
  OPT_NOT_CONVERGED = -2,  // the iteration limit was reached
  OPT_NAN = -3             // fminbound: a NaN was encountered
};

// Root of f in [xa, xb] by Brent's method (scipy/optimize/Zeros/brentq.c)
template <class F>
NDPP_HD inline double brentq(const F& f, double xa, double xb, int* status,
                             double xtol = 2e-12,
                             double rtol = 8.881784197001252e-16,
                             int iter = 100) {
  double xpre = xa, xcur = xb;
  double xblk = 0., fpre, fcur, fblk = 0., spre = 0., scur = 0., sbis;
  double delta, stry, dpre, dblk;

  fpre = f(xpre);
  fcur = f(xcur);
  *status = OPT_CONVERGED;
  if (fpre == 0) return xpre;
  if (fcur == 0) return xcur;
  if (std::signbit(fpre) == std::signbit(fcur)) {
    *status = OPT_SIGN_ERROR;
    return 0.;
  }
  for (int i = 0; i < iter; ++i) {
    if (fpre != 0 && fcur != 0 && std::signbit(fpre) != std::signbit(fcur)) {
      xblk = xpre;
      fblk = fpre;
      spre = scur = xcur - xpre;
    }
    if (std::fabs(fblk) < std::fabs(fcur)) {
      xpre = xcur;
      xcur = xblk;
      xblk = xpre;

      fpre = fcur;
      fcur = fblk;
      fblk = fpre;
    }

    delta = (xtol + rtol * std::fabs(xcur)) / 2;
    sbis = (xblk - xcur) / 2;
    if (fcur == 0 || std::fabs(sbis) < delta) return xcur;

    if (std::fabs(spre) > delta && std::fabs(fcur) < std::fabs(fpre)) {
      if (xpre == xblk) {
        // interpolate
        stry = -fcur * (xcur - xpre) / (fcur - fpre);
      } else {
        // extrapolate
        dpre = (fpre - fcur) / (xpre - xcur);
        dblk = (fblk - fcur) / (xblk - xcur);
        stry = -fcur * (fblk * dblk - fpre * dpre) /
               (dblk * dpre * (fblk - fpre));
      }
      if (2 * std::fabs(stry) <
          dmin(std::fabs(spre), 3 * std::fabs(sbis) - delta)) {
        // good short step
        spre = scur;
        scur = stry;
      } else {
        // bisect
        spre = sbis;
        scur = sbis;
      }
    } else {
      // bisect
      spre = sbis;
      scur = sbis;
    }

    xpre = xcur;
    fpre = fcur;
    if (std::fabs(scur) > delta) {
      xcur += scur;
    } else {
      xcur += (sbis > 0 ? delta : -delta);
    }
    fcur = f(xcur);
  }
  *status = OPT_NOT_CONVERGED;
  return xcur;
}

// Bounded minimization of f on [x1, x2] by Brent's method
// (scipy.optimize._optimize._minimize_scalar_bounded); returns the abscissa
// and sets *fmin to the function value there
template <class F>
NDPP_HD inline double fminbound(const F& f, double x1, double x2,
                                double* fmin, int* status,
                                double xatol = 1e-5, int maxfun = 500) {
  const double sqrt_eps = std::sqrt(2.2e-16);
  const double golden_mean = 0.5 * (3.0 - std::sqrt(5.0));
  double a = x1, b = x2;
  double fulc = a + golden_mean * (b - a);
  double nfc = fulc, xf = fulc;
  double rat = 0.0, e = 0.0;
  double x = xf;
  double fx = f(x);
  int num = 1;
  double fu = INFINITY;
  *status = OPT_CONVERGED;

  double ffulc = fx, fnfc = fx;
  double xm = 0.5 * (a + b);
  double tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0;
  double tol2 = 2.0 * tol1;

  while (std::fabs(xf - xm) > (tol2 - 0.5 * (b - a))) {
    bool golden = true;
    // Check for parabolic fit
    if (std::fabs(e) > tol1) {
      golden = false;
      double r = (xf - nfc) * (fx - ffulc);
      double q = (xf - fulc) * (fx - fnfc);
      double p = (xf - fulc) * q - (xf - nfc) * r;
      q = 2.0 * (q - r);
      if (q > 0.0) p = -p;
      q = std::fabs(q);
      r = e;
      e = rat;

      // Check for acceptability of parabola
      if ((std::fabs(p) < std::fabs(0.5 * q * r)) && (p > q * (a - xf)) &&
          (p < q * (b - xf))) {
        rat = (p + 0.0) / q;
        x = xf + rat;
        if (((x - a) < tol2) || ((b - x) < tol2)) {
          const double dm = xm - xf;
          const double si = (dm > 0) - (dm < 0) + (dm == 0);
          rat = tol1 * si;
        }
      } else {
        golden = true;
      }
    }

    if (golden) {
      e = xf >= xm ? a - xf : b - xf;
      rat = golden_mean * e;
    }

    const double si = (rat > 0) - (rat < 0) + (rat == 0);
    x = xf + si * dmax(std::fabs(rat), tol1);
    fu = f(x);
    num += 1;

    if (fu <= fx) {
      if (x >= xf) {
        a = xf;
      } else {
        b = xf;
      }
      fulc = nfc;
      ffulc = fnfc;
      nfc = xf;
      fnfc = fx;
      xf = x;
      fx = fu;
    } else {
      if (x < xf) {
        a = x;
      } else {
        b = x;
      }
      if ((fu <= fnfc) || (nfc == xf)) {
        fulc = nfc;
        ffulc = fnfc;
        nfc = x;
        fnfc = fu;
      } else if ((fu <= ffulc) || (fulc == xf) || (fulc == nfc)) {
        fulc = x;
        ffulc = fu;
      }
    }

    xm = 0.5 * (a + b);
    tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0;
    tol2 = 2.0 * tol1;

    if (num >= maxfun) {
      *status = OPT_NOT_CONVERGED;
      break;
    }
  }
  if (std::isnan(xf) || std::isnan(fx) || std::isnan(fu)) *status = OPT_NAN;
  *fmin = fx;
  return xf;
}

}  // namespace ndpp
