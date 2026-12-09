// Accurate integration of the free-gas scattering kernel.
//
// For elastic scattering from a target with a constant cross section whose
// nuclei move with a Maxwellian distribution, the double-differential
// kernel is, up to a constant factor that cancels on normalization,
//
//   sigma(E -> E', mu) ~ sqrt(E'/E) / sqrt(4 pi alpha)
//                        exp(-(alpha + beta)^2 / (4 alpha)),
//   alpha = (E + E' - 2 mu sqrt(E E')) / (A kT),  beta = (E' - E) / kT.
//
// The cosine integral is written in terms of s = sqrt(alpha), where the
// integrand exp(-(s + beta/s)^2 / 4) is a smooth bump peaked at
// s = sqrt(|beta|), and evaluated with fixed-order Gauss-Legendre quadrature
// on each side of the peak. The outgoing energy integral over each group
// uses adaptive Simpson quadrature, split at the incoming energy and at the
// minimum outgoing energy of a target-at-rest collision, where it has kinks.
// Anisotropic center-of-mass scattering is included exactly through
// cm_weight. See ndpp/freegas_sab.py for the derivation.
//
// The integrals use an explicit stack and fixed-size arrays (no recursion or
// allocation).
#pragma once

#include "common.hpp"
#include "special.hpp"

namespace ndpp {
namespace freegas_sab {

// Maximum number of Legendre moments or cosine bins
inline constexpr int MAX_MOMENTS = MAX_ANGULAR;
// Maximum number of pending intervals of the adaptive Simpson stack
inline constexpr int MAX_STACK = 64;
// Maximum number of times an outgoing energy interval is halved
inline constexpr int MAX_DEPTH = 30;
// The cosine integral is limited to where the integrand exceeds this
// fraction of its peak value at the same outgoing energy
inline constexpr double THRESHOLD = 1.e-14;

struct Kernel {
  double Ein;
  double awr;
  double kT;
  // Number of results per outgoing energy: Legendre moments or cosine bins
  int n_moments;
  // Lab cosine bin boundaries (n_moments + 1), or nullptr for Legendre
  const double* mus;
  // Center-of-mass cosine PDF on n_cm points (n_cm = 0 for isotropic
  // scattering), with histogram or linear-linear interpolation
  int n_cm;
  bool cm_histogram;
  const double* cm_mu;
  const double* cm_pdf;
};

// Index of the center-of-mass cosine PDF segment that holds omega: -1 below
// the first cosine, n_cm - 1 at or above the last, else the i for which
// cm_mu[i] <= omega < cm_mu[i + 1] (binary search)
NDPP_HD inline int cm_segment(const Kernel& k, double omega)
{
  if (omega < k.cm_mu[0])
    return -1;
  if (omega >= k.cm_mu[k.n_cm - 1])
    return k.n_cm - 1;
  int lo = 0;
  int hi = k.n_cm - 1;
  while (hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if (k.cm_mu[mid] <= omega) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

// Center-of-mass cosine PDF at omega on segment i (from cm_segment); the
// PDF is held constant outside the tabulated cosines
NDPP_HD inline double cm_pdf_on(const Kernel& k, int i, double omega)
{
  if (i < 0)
    return k.cm_pdf[0];
  if (i >= k.n_cm - 1)
    return k.cm_pdf[k.n_cm - 1];
  if (k.cm_histogram)
    return k.cm_pdf[i];
  const double f = (omega - k.cm_mu[i]) / (k.cm_mu[i + 1] - k.cm_mu[i]);
  return (1. - f) * k.cm_pdf[i] + f * k.cm_pdf[i + 1];
}

// Center-of-mass cosine PDF at omega
NDPP_HD inline double cm_pdf(const Kernel& k, double omega)
{
  return cm_pdf_on(k, cm_segment(k, omega), omega);
}

// Number of equal panels the Rice integral of cm_weight is divided into
// before it is split at the cosine PDF's breakpoints
inline constexpr int CM_PANELS = 4;

// Ratio of the anisotropic to the isotropic kernel at (Eout, mu): twice the
// expectation of the CM cosine PDF over the Rice-distributed distance of the
// center-of-mass velocity from the midpoint of v and v' (see
// ndpp/freegas_sab.py). Exactly 1 for isotropic scattering.
//
// The center-of-mass cosine omega(r) = (r^2 - q^2/4) / (r^2 + q^2/4)
// increases with r, so each tabulated cosine w maps to the distance
// r = (q/2) sqrt((1 + w) / (1 - w)), where the integrand has a kink (or, for
// a histogram PDF, a jump). The integral over r is split at those distances
// as well as into CM_PANELS equal panels, with 8-point Gauss-Legendre
// quadrature on each piece, so that every piece is smooth. Integrating
// across the kinks instead makes the ratio slightly noisy in Eout, and the
// adaptive Simpson integration over Eout then subdivides many times more
// than it needs to, more so the more cosines the table has.
NDPP_HD inline double cm_weight(const Kernel& k, double Eout, double mu)
{
  const double a = std::sqrt(k.Ein);
  const double b = std::sqrt(Eout);
  const double sin_t = std::sqrt(dmax(1. - mu * mu, 0.));
  // v = (0, a) and v' = (b sin_t, b mu)
  const double qx = -b * sin_t;
  const double qz = a - b * mu;
  const double q2 = qx * qx + qz * qz;
  const double dx = 0.5 * (k.awr + 1.) * b * sin_t;
  const double dz = 0.5 * (k.awr - 1.) * a + 0.5 * (k.awr + 1.) * b * mu;
  // With v = v' the center-of-mass cosine is 1 wherever the target is
  if (q2 <= 0.)
    return 2. * cm_pdf(k, 1.);
  const double d_perp = std::fabs(dx * qz - dz * qx) / std::sqrt(q2);
  const double nu = d_perp / (k.awr + 1.);
  const double sigma2 = k.awr * k.kT / (2. * (k.awr + 1.) * (k.awr + 1.));
  const double sigma = std::sqrt(sigma2);
  const double c = 0.25 * q2;

  const double r_lo = dmax(nu - 9. * sigma, 0.);
  const double r_hi = nu + 9. * sigma;
  const double panel = (r_hi - r_lo) / CM_PANELS;

  // PDF segment at the start, and the next cosine breakpoint
  const double r2_lo = r_lo * r_lo;
  int seg = cm_segment(k, (r2_lo - c) / (r2_lo + c));
  int next = seg + 1;

  double total = 0., norm = 0.;
  double start = r_lo;
  int n_panel = 1;
  while (start < r_hi) {
    // End of this piece: the next equal-panel boundary or breakpoint
    double end = n_panel < CM_PANELS ? r_lo + n_panel * panel : r_hi;
    double r_break = r_hi;
    if (next < k.n_cm) {
      const double w = k.cm_mu[next];
      r_break = w >= 1. ? r_hi : std::sqrt(c * (1. + w) / (1. - w));
    }
    const bool at_break = r_break <= end;
    if (at_break)
      end = dmax(r_break, start);

    // 8-point Gauss-Legendre quadrature on [start, end], on which the PDF
    // is a single segment
    const double half = 0.5 * (end - start);
    const double mid = 0.5 * (end + start);
    for (int i = 0; i < GL8_X_N; ++i) {
      const double r = mid + half * GL8_X[i];
      const double r2 = r * r;
      // Rice density (unnormalized; i0e keeps it finite)
      const double p = half * GL8_W[i] * r *
                       std::exp(-0.5 * (r - nu) * (r - nu) / sigma2) *
                       i0e(r * nu / sigma2);
      total += p * cm_pdf_on(k, seg, (r2 - c) / (r2 + c));
      norm += p;
    }

    start = end;
    if (at_break) {
      seg = next;
      ++next;
    } else {
      ++n_panel;
    }
  }
  return norm > 0. ? 2. * total / norm : 1.;
}

// Gauss-Legendre integral over s in [a, b] of the transformed kernel, added
// to result: times P_l(mu(s)) for each order when bin < 0, else to
// result[bin] alone
NDPP_HD inline void gauss_s(const Kernel& k, double Eout, double beta, double a,
  double b, int bin, double* result)
{
  const double akt = k.awr * k.kT;
  const double inv_b = 1. / (2. * std::sqrt(k.Ein * Eout));
  const double h = b - a;
  if (h <= 0.)
    return;
  for (int i = 0; i < GL32_X_N; ++i) {
    const double s = a + h * GL32_X[i];
    const double q = s + beta / s;
    double f = h * GL32_W[i] * std::exp(-0.25 * q * q);
    double mu = (k.Ein + Eout - s * s * akt) * inv_b;
    if (mu > 1.) {
      mu = 1.;
    } else if (mu < -1.) {
      mu = -1.;
    }
    if (k.n_cm > 0)
      f *= cm_weight(k, Eout, mu);
    if (bin >= 0) {
      result[bin] += f;
      continue;
    }
    add_legendre_moments(k.n_moments, mu, f, result);
  }
}

// s = sqrt(alpha) at a lab cosine
NDPP_HD inline double s_of_mu(const Kernel& k, double Eout, double mu)
{
  const double alpha =
    (k.Ein + Eout - 2. * mu * std::sqrt(k.Ein * Eout)) / (k.awr * k.kT);
  return alpha > 0. ? std::sqrt(alpha) : 0.;
}

// gauss_s over [a, b], split at the integrand's peak if it falls inside
NDPP_HD inline void gauss_split(const Kernel& k, double Eout, double beta,
  double a, double b, double s_peak, int bin, double* result)
{
  if (a < s_peak && s_peak < b) {
    gauss_s(k, Eout, beta, a, s_peak, bin, result);
    gauss_s(k, Eout, beta, s_peak, b, bin, result);
  } else {
    gauss_s(k, Eout, beta, a, b, bin, result);
  }
}

// Moments of the kernel at Eout integrated over all lab cosines, limited to
// where the integrand is not negligible: |s + beta / s| <= R
NDPP_HD inline void mu_integral(const Kernel& k, double Eout, double* result)
{
  for (int l = 0; l < k.n_moments; ++l)
    result[l] = 0.;
  if (Eout <= 0.)
    return;

  const double akt = k.awr * k.kT;
  const double beta = (Eout - k.Ein) / k.kT;
  const double sqrt_ein = std::sqrt(k.Ein);
  const double sqrt_eout = std::sqrt(Eout);

  // Physical range of s, from mu = 1 to mu = -1
  double s_lo = std::fabs(sqrt_ein - sqrt_eout) / std::sqrt(akt);
  double s_hi = (sqrt_ein + sqrt_eout) / std::sqrt(akt);

  // Window where the integrand is not negligible
  const double q_min = beta > 0. ? beta : 0.;
  const double R = 2. * std::sqrt(q_min - std::log(THRESHOLD));
  const double disc = std::sqrt(R * R - 4. * beta);
  const double w_lo = beta > 0. ? 0.5 * (R - disc) : 0.5 * (disc - R);
  const double w_hi = 0.5 * (R + disc);
  if (w_lo > s_lo)
    s_lo = w_lo;
  if (w_hi < s_hi)
    s_hi = w_hi;
  if (s_hi <= s_lo)
    return;

  // Integrate on each side of the peak
  const double s_peak = std::sqrt(std::fabs(beta));
  if (k.mus == nullptr) {
    gauss_split(k, Eout, beta, s_lo, s_hi, s_peak, -1, result);
  } else {
    // s decreases with mu: bin b covers s in [s(mus[b + 1]), s(mus[b])]
    for (int b = 0; b < k.n_moments; ++b) {
      double a_b = s_of_mu(k, Eout, k.mus[b + 1]);
      double b_b = s_of_mu(k, Eout, k.mus[b]);
      if (a_b < s_lo)
        a_b = s_lo;
      if (b_b > s_hi)
        b_b = s_hi;
      if (b_b > a_b)
        gauss_split(k, Eout, beta, a_b, b_b, s_peak, b, result);
    }
  }

  // Constant factor of the change of variables
  const double factor = akt / (k.Ein * std::sqrt(4. * PI));
  for (int l = 0; l < k.n_moments; ++l)
    result[l] *= factor;
}

// Largest difference between the two-panel and one-panel Simpson estimates
// over all Legendre moments or cosine bins. Every moment is bounded by P0,
// so one absolute tolerance on the P0 scale applies to all of them; checking
// P0 alone leaves the higher moments under-resolved where their integrands
// have structure that P0's lacks (such as at incoming energies far below kT,
// especially for light targets).
NDPP_HD inline double error_estimate(
  const Kernel& k, const double* left, const double* right, const double* whole)
{
  double err = 0.;
  for (int l = 0; l < k.n_moments; ++l) {
    const double d = std::fabs(left[l] + right[l] - whole[l]);
    if (d > err)
      err = d;
  }
  return err;
}

// Adaptive Simpson integration over Eout in [a, b] of the cosine-integrated
// moments, added to result; tol is the absolute tolerance on every moment
NDPP_HD inline void simpson_E(
  const Kernel& k, double a, double b, double tol, double* result)
{
  double sa[MAX_STACK], sb[MAX_STACK], stol[MAX_STACK];
  int sdepth[MAX_STACK];
  double fa[MAX_STACK][MAX_MOMENTS], fm[MAX_STACK][MAX_MOMENTS];
  double fb[MAX_STACK][MAX_MOMENTS], whole[MAX_STACK][MAX_MOMENTS];
  double fl[MAX_MOMENTS], fr[MAX_MOMENTS];
  double left[MAX_MOMENTS], right[MAX_MOMENTS];
  const int n = k.n_moments;
  if (b <= a)
    return;

  // Initialize the stack with the whole interval
  int top = 0;
  sa[0] = a;
  sb[0] = b;
  stol[0] = tol;
  sdepth[0] = 0;
  mu_integral(k, a, fa[0]);
  mu_integral(k, 0.5 * (a + b), fm[0]);
  mu_integral(k, b, fb[0]);
  for (int l = 0; l < n; ++l) {
    whole[0][l] = (b - a) / 6. * (fa[0][l] + 4. * fm[0][l] + fb[0][l]);
  }

  while (top >= 0) {
    const double lo = sa[top];
    const double hi = sb[top];
    const double mid = 0.5 * (lo + hi);
    const double h = hi - lo;
    mu_integral(k, 0.5 * (lo + mid), fl);
    mu_integral(k, 0.5 * (mid + hi), fr);
    for (int l = 0; l < n; ++l) {
      left[l] = h / 12. * (fa[top][l] + 4. * fl[l] + fm[top][l]);
      right[l] = h / 12. * (fm[top][l] + 4. * fr[l] + fb[top][l]);
    }

    // Always halve the first few levels so that a narrow peak inside a wide
    // interval is not missed by the first error estimate
    bool split = sdepth[top] < 4;
    if (!split && sdepth[top] < MAX_DEPTH) {
      split = error_estimate(k, left, right, whole[top]) > 15. * stol[top];
    }

    if (!split) {
      // Converged: accept with the Richardson correction
      for (int l = 0; l < n; ++l) {
        result[l] +=
          left[l] + right[l] + (left[l] + right[l] - whole[top][l]) / 15.;
      }
      top -= 1;
    } else {
      // Replace this interval by its halves (right half on top of the left
      // one, so the left half is processed last)
      sa[top + 1] = mid;
      sb[top + 1] = hi;
      stol[top + 1] = 0.5 * stol[top];
      sdepth[top + 1] = sdepth[top] + 1;
      sb[top] = mid;
      stol[top] = 0.5 * stol[top];
      sdepth[top] += 1;
      for (int l = 0; l < n; ++l) {
        fa[top + 1][l] = fm[top][l];
        fm[top + 1][l] = fr[l];
        fb[top + 1][l] = fb[top][l];
        whole[top + 1][l] = right[l];
        fb[top][l] = fm[top][l];
        fm[top][l] = fl[l];
        whole[top][l] = left[l];
      }
      top += 1;
    }
  }
}

// Total over all cosines: P0 for Legendre moments, else the bin sum
NDPP_HD inline double sum_p0(const Kernel& k, const double* f)
{
  if (k.mus == nullptr)
    return f[0];
  double total = 0.;
  for (int l = 0; l < k.n_moments; ++l)
    total += f[l];
  return total;
}

// Estimate of the P0 integral over all outgoing energies (to an order of
// magnitude), to set the absolute tolerance: a midpoint rule on each side of
// the incoming energy
NDPP_HD inline double rough_total(const Kernel& k, double Emax)
{
  const int n = 256;
  double total = 0.;
  double f[MAX_MOMENTS];
  const double split = k.Ein < Emax ? k.Ein : Emax;
  double h = split / n;
  for (int i = 0; i < n; ++i) {
    const double E = (i + 0.5) * h;
    mu_integral(k, E, f);
    total += h * sum_p0(k, f);
  }
  if (Emax > split) {
    h = (Emax - split) / n;
    for (int i = 0; i < n; ++i) {
      const double E = split + (i + 0.5) * h;
      mu_integral(k, E, f);
      total += h * sum_p0(k, f);
    }
  }
  return total;
}

// Integrate the kernel over each outgoing group into out
// [(n_edges - 1) x k.n_moments], zeroed by the caller (not normalized)
NDPP_HD inline void integrate_groups(const Kernel& k, const double* Eouts,
  int n_edges, double tolerance, double* out)
{
  const double s =
    std::sqrt(k.Ein) + 40. * std::sqrt(k.kT * (k.awr + 1.) / k.awr);
  // The kernel is negligible beyond outgoing energies of the incoming energy
  // plus many times the target's thermal energy (in the lab frame)
  const double Emax = dmin(s * s, Eouts[n_edges - 1]);

  // Minimum outgoing energy of a target-at-rest collision; with Ein this
  // marks where the cosine-integrated kernel has kinks
  const double ratio = (k.awr - 1.) / (k.awr + 1.);
  const double alpha_tar = (ratio * ratio) * k.Ein;

  // Absolute tolerance on each group integral
  double tol = tolerance * rough_total(k, Emax);
  if (tol <= 0.)
    tol = tolerance;

  double total[MAX_MOMENTS];
  double pts[4];
  for (int g = 0; g < n_edges - 1; ++g) {
    const double lo = Eouts[g];
    const double hi = dmin(Eouts[g + 1], Emax);
    if (hi <= lo)
      continue;
    // Split the group at the break points that fall inside it
    int n_pts = 0;
    pts[n_pts++] = lo;
    if (lo < alpha_tar && alpha_tar < hi)
      pts[n_pts++] = alpha_tar;
    if (lo < k.Ein && k.Ein < hi)
      pts[n_pts++] = k.Ein;
    pts[n_pts++] = hi;
    for (int i = 0; i < n_pts - 1; ++i) {
      for (int l = 0; l < k.n_moments; ++l)
        total[l] = 0.;
      simpson_E(k, pts[i], pts[i + 1], tol, total);
      for (int l = 0; l < k.n_moments; ++l)
        out[g * k.n_moments + l] += total[l];
    }
  }
}

} // namespace freegas_sab
} // namespace ndpp
