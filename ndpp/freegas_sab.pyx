#cython: cdivision=True
#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: initializedcheck=False

r"""Accurate integration of the free-gas scattering kernel.

For elastic scattering that is isotropic in the center-of-mass frame from a
target with a constant cross section whose nuclei move with a Maxwellian
distribution, the double-differential scattering kernel is (up to a constant
factor that cancels when the result is normalized)

.. math::

    \sigma(E \rightarrow E', \mu) \propto \sqrt{\frac{E'}{E}}
    \frac{1}{\sqrt{4 \pi \alpha}}
    \exp\left(-\frac{(\alpha + \beta)^2}{4 \alpha}\right), \quad
    \alpha = \frac{E + E' - 2 \mu \sqrt{E E'}}{A k T}, \quad
    \beta = \frac{E' - E}{k T}

The kernel is singular at :math:`\alpha = 0` (forward scattering with no
energy change) and, at high incoming energies, nearly a delta function in
:math:`\mu`. Both difficulties disappear when the cosine integral is written
in terms of :math:`s = \sqrt{\alpha}`. Since :math:`\alpha` is linear in
:math:`\mu`, :math:`d\mu = -2 s\, ds / b` with
:math:`b = 2 \sqrt{E E'} / (A k T)`, and

.. math::

    \int \sigma(E \rightarrow E', \mu) P_l(\mu)\, d\mu \propto
    \frac{A k T}{E \sqrt{4 \pi}} \int_{s_{-}}^{s_{+}}
    \exp\left(-\frac{1}{4}\left(s + \frac{\beta}{s}\right)^2\right)
    P_l(\mu(s))\, ds,

with :math:`s_{\mp} = |\sqrt{E} \mp \sqrt{E'}| / \sqrt{A k T}`. The integrand
is a smooth, bounded bump peaked at :math:`s = \sqrt{|\beta|}`, so the
cosine integral is evaluated with fixed-order Gauss-Legendre quadrature on
each side of the peak, limited to where the integrand exceeds a small
fraction of its maximum. Because that quadrature is deterministic, the
resulting function of :math:`E'` is smooth, and the outgoing energy integral
over each group uses adaptive Simpson quadrature split at the incoming energy
and at the minimum outgoing energy of a target-at-rest collision, where it has
kinks.

Anisotropic center-of-mass scattering is included exactly, with the
center-of-mass cosine independent of the target velocity as in OpenMC: the
kernel at each (E', mu) is multiplied by the ratio computed in
:func:`cm_weight`.

The integrals are evaluated with an explicit stack and fixed-size arrays (no
recursion or allocation in the kernels) so that they map directly onto a
compiled or GPU implementation.

"""

from libc.math cimport exp, fabs, log, sqrt, M_PI

from scipy.special.cython_special cimport i0e

cimport numpy as np
import numpy as np


cdef enum:
    # Maximum number of Legendre moments or cosine bins held by the
    # fixed-size work arrays
    MAX_MOMENTS = 32
    # Maximum number of pending intervals in the adaptive Simpson stack
    MAX_STACK = 64
    # Maximum number of times an outgoing energy interval is halved
    MAX_DEPTH = 30
    # Number of Gauss-Legendre points on each side of the cosine peak
    N_GAUSS = 32

# Largest number of cosine bins (or Legendre moments) supported, for callers
MAX_BINS = MAX_MOMENTS

# The cosine integral is limited to where the integrand exceeds this fraction
# of its peak value at the same outgoing energy
cdef double _THRESHOLD = 1.e-14

# Gauss-Legendre nodes and weights on [0, 1]
cdef double _GL_X[N_GAUSS]
cdef double _GL_W[N_GAUSS]
_x, _w = np.polynomial.legendre.leggauss(N_GAUSS)
for _i in range(N_GAUSS):
    _GL_X[_i] = 0.5 * (_x[_i] + 1.)
    _GL_W[_i] = 0.5 * _w[_i]
del _x, _w, _i


cdef struct Kernel:
    # Parameters of the free-gas kernel at one incoming energy
    double Ein
    double awr
    double kT
    # Number of results per outgoing energy: Legendre moments, or cosine bins
    int n_moments
    # Lab cosine bin boundaries (n_moments + 1 of them), or NULL for the
    # Legendre representation
    double* mus
    # Center-of-mass cosine PDF, tabulated on n_cm points (n_cm = 0 for
    # isotropic scattering) with histogram (cm_histogram = True) or
    # linear-linear interpolation
    int n_cm
    bint cm_histogram
    double* cm_mu
    double* cm_pdf


cdef inline void legendre_moments(int n, double mu, double f,
                                  double* out) noexcept nogil:
    """Add f * P_l(mu) to out[l] for l = 0, ..., n - 1, with the Bonnet
    recursion."""
    cdef int l
    cdef double p_prev = 1., p = mu, p_next
    out[0] += f
    if n > 1:
        out[1] += f * mu
    for l in range(1, n - 1):
        p_next = ((2 * l + 1) * mu * p - l * p_prev) / (l + 1)
        out[l + 1] += f * p_next
        p_prev = p
        p = p_next


cdef void gauss_s(Kernel* k, double Eout, double beta, double a, double b,
                  int bin, double* result) noexcept nogil:
    """Gauss-Legendre integral over s in [a, b] of the transformed kernel,
    added to result: times P_l(mu(s)) for each order l when bin < 0, or to
    result[bin] alone otherwise."""
    cdef int i
    cdef double s, q, mu, f
    cdef double akt = k.awr * k.kT
    cdef double inv_b = 1. / (2. * sqrt(k.Ein * Eout))
    cdef double h = b - a
    if h <= 0.:
        return
    for i in range(N_GAUSS):
        s = a + h * _GL_X[i]
        q = s + beta / s
        f = h * _GL_W[i] * exp(-0.25 * q * q)
        mu = (k.Ein + Eout - s * s * akt) * inv_b
        if mu > 1.:
            mu = 1.
        elif mu < -1.:
            mu = -1.
        if k.n_cm > 0:
            f *= cm_weight(k, Eout, mu)
        if bin >= 0:
            result[bin] += f
            continue
        legendre_moments(k.n_moments, mu, f, result)


cdef inline double s_of_mu(Kernel* k, double Eout, double mu) noexcept nogil:
    """s = sqrt(alpha) at a lab cosine."""
    cdef double alpha = (k.Ein + Eout - 2. * mu * sqrt(k.Ein * Eout)) / \
        (k.awr * k.kT)
    return sqrt(alpha) if alpha > 0. else 0.


cdef inline void gauss_split(Kernel* k, double Eout, double beta, double a,
                             double b, double s_peak, int bin,
                             double* result) noexcept nogil:
    """gauss_s over [a, b], split at the peak of the integrand if it falls
    inside."""
    if a < s_peak < b:
        gauss_s(k, Eout, beta, a, s_peak, bin, result)
        gauss_s(k, Eout, beta, s_peak, b, bin, result)
    else:
        gauss_s(k, Eout, beta, a, b, bin, result)


cdef inline double cm_pdf(Kernel* k, double omega) noexcept nogil:
    """Center-of-mass cosine PDF at omega."""
    cdef int i
    cdef double f
    if omega <= k.cm_mu[0]:
        return k.cm_pdf[0]
    if omega >= k.cm_mu[k.n_cm - 1]:
        return k.cm_pdf[k.n_cm - 1]
    i = 0
    while k.cm_mu[i + 1] < omega:
        i += 1
    if k.cm_histogram:
        return k.cm_pdf[i]
    f = (omega - k.cm_mu[i]) / (k.cm_mu[i + 1] - k.cm_mu[i])
    return (1. - f) * k.cm_pdf[i] + f * k.cm_pdf[i + 1]


cdef double cm_weight(Kernel* k, double Eout, double mu) noexcept nogil:
    """Ratio of the anisotropic to the isotropic kernel at (Eout, mu).

    With v and v' the incoming and outgoing neutron velocities (in units
    where E = v^2) and q = v - v', elastic scattering requires the
    center-of-mass velocity to lie in the plane bisecting v and v'. At a
    distance r from the midpoint of v and v' in that plane, the
    center-of-mass cosine is omega = (r^2 - q^2 / 4) / (r^2 + q^2 / 4). The
    Maxwellian target distribution, restricted to that plane, is a 2D
    Gaussian with variance sigma^2 = A kT / (2 (A + 1)^2) per component,
    centered a distance nu = |d_perp| / (A + 1) from the midpoint, where
    d_perp is the component of d = ((A - 1) v + (A + 1) v') / 2 normal to q.
    So r follows a Rice distribution and the weight is 2 E[f(omega(r))],
    evaluated with Gauss-Legendre quadrature over nu +- 9 sigma. For
    isotropic scattering, f = 1/2, the weight is exactly 1."""
    cdef int i
    cdef double a, b, sin_t, qx, qz, q2, dx, dz, d_perp, nu, sigma2, sigma
    cdef double r_lo, r_hi, h, r, p, omega, total, norm
    a = sqrt(k.Ein)
    b = sqrt(Eout)
    sin_t = sqrt(max(1. - mu * mu, 0.))
    # v = (0, a) and v' = (b sin_t, b mu)
    qx = -b * sin_t
    qz = a - b * mu
    q2 = qx * qx + qz * qz
    dx = 0.5 * (k.awr + 1.) * b * sin_t
    dz = 0.5 * (k.awr - 1.) * a + 0.5 * (k.awr + 1.) * b * mu
    if q2 > 0.:
        d_perp = fabs(dx * qz - dz * qx) / sqrt(q2)
    else:
        d_perp = sqrt(dx * dx + dz * dz)
    nu = d_perp / (k.awr + 1.)
    sigma2 = k.awr * k.kT / (2. * (k.awr + 1.) * (k.awr + 1.))
    sigma = sqrt(sigma2)

    r_lo = nu - 9. * sigma
    if r_lo < 0.:
        r_lo = 0.
    r_hi = nu + 9. * sigma
    h = r_hi - r_lo
    total = 0.
    norm = 0.
    for i in range(N_GAUSS):
        r = r_lo + h * _GL_X[i]
        # Rice density (unnormalized; i0e keeps it finite)
        p = _GL_W[i] * r * exp(-0.5 * (r - nu) * (r - nu) / sigma2) * \
            i0e(r * nu / sigma2)
        omega = (r * r - 0.25 * q2) / (r * r + 0.25 * q2) if q2 > 0. else 1.
        total += p * cm_pdf(k, omega)
        norm += p
    return 2. * total / norm if norm > 0. else 1.


cdef void mu_integral(Kernel* k, double Eout, double* result) noexcept nogil:
    """Moments of the kernel at Eout, integrated over all lab cosines.

    The integral is taken in s = sqrt(alpha), where the integrand is
    exp(-(s + beta / s)^2 / 4). Its minimum exponent, q_min, is 0 for
    downscatter (at s = sqrt(-beta)) and beta for upscatter (at
    s = sqrt(beta)); the integrand is kept where the exponent is within
    -log(_THRESHOLD) of q_min, i.e. where |s + beta / s| <= R."""
    cdef int l, b
    cdef double akt, beta, sqrt_ein, sqrt_eout, s_lo, s_hi, s_peak
    cdef double q_min, R, disc, w_lo, w_hi, a_b, b_b, factor
    for l in range(k.n_moments):
        result[l] = 0.
    if Eout <= 0.:
        return

    akt = k.awr * k.kT
    beta = (Eout - k.Ein) / k.kT
    sqrt_ein = sqrt(k.Ein)
    sqrt_eout = sqrt(Eout)

    # Physical range of s, from mu = 1 to mu = -1
    s_lo = fabs(sqrt_ein - sqrt_eout) / sqrt(akt)
    s_hi = (sqrt_ein + sqrt_eout) / sqrt(akt)

    # Window where the integrand is not negligible: s + beta / s = +-R
    q_min = beta if beta > 0. else 0.
    R = 2. * sqrt(q_min - log(_THRESHOLD))
    disc = sqrt(R * R - 4. * beta)
    if beta > 0.:
        w_lo = 0.5 * (R - disc)
    else:
        w_lo = 0.5 * (disc - R)
    w_hi = 0.5 * (R + disc)
    if w_lo > s_lo:
        s_lo = w_lo
    if w_hi < s_hi:
        s_hi = w_hi
    if s_hi <= s_lo:
        return

    # Integrate on each side of the peak
    s_peak = sqrt(fabs(beta))
    if k.mus == NULL:
        gauss_split(k, Eout, beta, s_lo, s_hi, s_peak, -1, result)
    else:
        # s decreases with mu: bin b covers s in [s(mus[b + 1]), s(mus[b])]
        for b in range(k.n_moments):
            a_b = s_of_mu(k, Eout, k.mus[b + 1])
            b_b = s_of_mu(k, Eout, k.mus[b])
            if a_b < s_lo:
                a_b = s_lo
            if b_b > s_hi:
                b_b = s_hi
            if b_b > a_b:
                gauss_split(k, Eout, beta, a_b, b_b, s_peak, b, result)

    # Constant factor of the change of variables
    factor = akt / (k.Ein * sqrt(4. * M_PI))
    for l in range(k.n_moments):
        result[l] *= factor


cdef inline double error_estimate(Kernel* k, double* left, double* right,
                                  double* whole) noexcept nogil:
    """Difference between the two-panel and one-panel Simpson estimates: of
    P0 for Legendre moments, or the largest over the cosine bins."""
    cdef int l
    cdef double err = 0., d
    if k.mus == NULL:
        return fabs(left[0] + right[0] - whole[0])
    for l in range(k.n_moments):
        d = fabs(left[l] + right[l] - whole[l])
        if d > err:
            err = d
    return err


cdef void simpson_E(Kernel* k, double a, double b, double tol,
                    double* result) noexcept nogil:
    """Adaptive Simpson integration over Eout in [a, b] of the
    cosine-integrated kernel moments, added to result. tol is the absolute
    tolerance on P0."""
    # Each stack entry holds an interval, its function values at the ends and
    # middle, its Simpson estimate, its tolerance, and its depth
    cdef double sa[MAX_STACK]
    cdef double sb[MAX_STACK]
    cdef double stol[MAX_STACK]
    cdef int sdepth[MAX_STACK]
    cdef double fa[MAX_STACK][MAX_MOMENTS]
    cdef double fm[MAX_STACK][MAX_MOMENTS]
    cdef double fb[MAX_STACK][MAX_MOMENTS]
    cdef double whole[MAX_STACK][MAX_MOMENTS]
    cdef double fl[MAX_MOMENTS]
    cdef double fr[MAX_MOMENTS]
    cdef double left[MAX_MOMENTS]
    cdef double right[MAX_MOMENTS]
    cdef int n, top, l
    cdef bint split
    cdef double lo, hi, mid, h
    n = k.n_moments
    if b <= a:
        return

    # Initialize the stack with the whole interval
    top = 0
    sa[0] = a
    sb[0] = b
    stol[0] = tol
    sdepth[0] = 0
    mu_integral(k, a, fa[0])
    mu_integral(k, 0.5 * (a + b), fm[0])
    mu_integral(k, b, fb[0])
    for l in range(n):
        whole[0][l] = (b - a) / 6. * (fa[0][l] + 4. * fm[0][l] + fb[0][l])

    while top >= 0:
        lo = sa[top]
        hi = sb[top]
        mid = 0.5 * (lo + hi)
        h = hi - lo
        mu_integral(k, 0.5 * (lo + mid), fl)
        mu_integral(k, 0.5 * (mid + hi), fr)
        for l in range(n):
            left[l] = h / 12. * (fa[top][l] + 4. * fl[l] + fm[top][l])
            right[l] = h / 12. * (fm[top][l] + 4. * fr[l] + fb[top][l])

        # Always halve the first few levels so that a narrow peak inside a
        # wide interval is not missed by the first error estimate
        split = sdepth[top] < 4
        if not split and sdepth[top] < MAX_DEPTH:
            split = error_estimate(k, left, right, whole[top]) > \
                15. * stol[top]

        if not split:
            # Converged: accept with the Richardson correction
            for l in range(n):
                result[l] += left[l] + right[l] + \
                    (left[l] + right[l] - whole[top][l]) / 15.
            top -= 1
        else:
            # Replace this interval by its halves (right half on top of the
            # left one, so the left half is processed last)
            sa[top + 1] = mid
            sb[top + 1] = hi
            stol[top + 1] = 0.5 * stol[top]
            sdepth[top + 1] = sdepth[top] + 1
            sb[top] = mid
            stol[top] = 0.5 * stol[top]
            sdepth[top] += 1
            for l in range(n):
                fa[top + 1][l] = fm[top][l]
                fm[top + 1][l] = fr[l]
                fb[top + 1][l] = fb[top][l]
                whole[top + 1][l] = right[l]
                fb[top][l] = fm[top][l]
                fm[top][l] = fl[l]
                whole[top][l] = left[l]
            top += 1


cdef double rough_total(Kernel* k, double Emax) noexcept nogil:
    """Estimate of the P0 integral over all outgoing energies, to set the
    absolute tolerance of the adaptive integration. A midpoint rule is used
    on each side of the incoming energy, which only needs to be accurate to
    an order of magnitude."""
    cdef int i
    cdef int n = 256
    cdef double total = 0., E, h
    cdef double f[MAX_MOMENTS]
    cdef double split = k.Ein if k.Ein < Emax else Emax
    h = split / n
    for i in range(n):
        E = (i + 0.5) * h
        mu_integral(k, E, f)
        total += h * sum_p0(k, f)
    if Emax > split:
        h = (Emax - split) / n
        for i in range(n):
            E = split + (i + 0.5) * h
            mu_integral(k, E, f)
            total += h * sum_p0(k, f)
    return total


cdef inline double sum_p0(Kernel* k, double* f) noexcept nogil:
    """Total over all cosines: P0 for Legendre moments, else the bin sum."""
    cdef int l
    cdef double total = 0.
    if k.mus == NULL:
        return f[0]
    for l in range(k.n_moments):
        total += f[l]
    return total


def freegas_legendre(double Ein, double awr, double kT, double[::1] Eouts,
                     int order, double tolerance=1.e-8, cm_mu=None,
                     cm_pdf=None, cm_interpolation='linear-linear'):
    """Legendre moments of the free-gas kernel in each outgoing group.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    kT : float
        Target temperature in eV
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV
    order : int
        Legendre expansion order (at most 31)
    tolerance : float, optional
        Tolerance on the P0 moments relative to their sum
    cm_mu, cm_pdf : numpy.ndarray of float, optional
        Tabulated center-of-mass cosine PDF of the elastic data at `Ein`;
        isotropic if not given. As in OpenMC, the center-of-mass cosine is
        independent of the target velocity (see :func:`cm_weight`)
    cm_interpolation : {'linear-linear', 'histogram'}, optional
        Interpolation law of the cosine PDF

    Returns
    -------
    numpy.ndarray of float
        Moments indexed by [outgoing group, Legendre order], normalized so
        that the P0 moments sum to one

    """
    cdef Kernel k
    if order < 0 or order + 1 > MAX_MOMENTS:
        raise ValueError(f"Legendre order must be in [0, {MAX_MOMENTS - 1}]")
    k.n_moments = order + 1
    k.mus = NULL
    return _integrate_groups(&k, Ein, awr, kT, Eouts, tolerance, cm_mu,
                             cm_pdf, cm_interpolation)


def freegas_histogram(double Ein, double awr, double kT, double[::1] Eouts,
                      double[::1] mus, double tolerance=1.e-8, cm_mu=None,
                      cm_pdf=None, cm_interpolation='linear-linear'):
    """Free-gas kernel integrated over each outgoing group and lab cosine
    bin.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    kT : float
        Target temperature in eV
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV
    mus : numpy.ndarray of float
        Increasing lab cosine bin boundaries spanning [-1, 1] (at most 33)
    tolerance : float, optional
        Tolerance on each bin relative to the total
    cm_mu, cm_pdf : numpy.ndarray of float, optional
        Center-of-mass cosine PDF, as for :func:`freegas_legendre`
    cm_interpolation : {'linear-linear', 'histogram'}, optional
        Interpolation law of the cosine PDF

    Returns
    -------
    numpy.ndarray of float
        Integrals indexed by [outgoing group, cosine bin], normalized so that
        they sum to one

    """
    cdef Kernel k
    if mus.shape[0] < 2 or mus.shape[0] - 1 > MAX_MOMENTS:
        raise ValueError(f"Number of cosine bins must be in "
                         f"[1, {MAX_MOMENTS}]")
    k.n_moments = mus.shape[0] - 1
    k.mus = &mus[0]
    return _integrate_groups(&k, Ein, awr, kT, Eouts, tolerance, cm_mu,
                             cm_pdf, cm_interpolation)


cdef _integrate_groups(Kernel* k, double Ein, double awr, double kT,
                       double[::1] Eouts, double tolerance, cm_mu, cm_pdf,
                       cm_interpolation):
    """Integrate the kernel set up in k over each outgoing group; shared by
    freegas_legendre and freegas_histogram."""
    cdef int g, l, i, n_pts
    cdef double Emax, lo, hi, tol, alpha_tar
    cdef double pts[4]
    cdef double total[MAX_MOMENTS]
    cdef double[:, ::1] result

    cdef double[::1] x, p
    if Ein <= 0. or awr <= 0. or kT <= 0.:
        raise ValueError("Ein, awr, and kT must be positive")
    k.n_cm = 0
    if cm_mu is not None:
        x = np.ascontiguousarray(cm_mu, dtype=float)
        p = np.ascontiguousarray(cm_pdf, dtype=float)
        if x.shape[0] < 2 or x.shape[0] != p.shape[0]:
            raise ValueError("cm_mu and cm_pdf must have the same length, "
                             "at least 2")
        if cm_interpolation not in ('linear-linear', 'histogram'):
            raise ValueError(f"Unsupported interpolation "
                             f"'{cm_interpolation}'")
        k.n_cm = x.shape[0]
        k.cm_histogram = (cm_interpolation == 'histogram')
        k.cm_mu = &x[0]
        k.cm_pdf = &p[0]
    k.Ein = Ein
    k.awr = awr
    k.kT = kT

    # The kernel is negligible beyond outgoing energies of the incoming energy
    # plus many times the target's thermal energy (in the lab frame)
    Emax = (sqrt(Ein) + 40. * sqrt(kT * (awr + 1.) / awr))**2
    Emax = min(Emax, Eouts[Eouts.shape[0] - 1])

    # Minimum outgoing energy of a target-at-rest collision; together with Ein
    # this marks where the cosine-integrated kernel has kinks
    alpha_tar = ((awr - 1.) / (awr + 1.))**2 * Ein

    # Absolute tolerance on each group integral
    tol = tolerance * rough_total(k, Emax)
    if tol <= 0.:
        tol = tolerance

    result = np.zeros((Eouts.shape[0] - 1, k.n_moments))
    for g in range(Eouts.shape[0] - 1):
        lo = Eouts[g]
        hi = min(Eouts[g + 1], Emax)
        if hi <= lo:
            continue
        # Split the group at the break points that fall inside it
        n_pts = 0
        pts[n_pts] = lo
        n_pts += 1
        if lo < alpha_tar < hi:
            pts[n_pts] = alpha_tar
            n_pts += 1
        if lo < Ein < hi:
            pts[n_pts] = Ein
            n_pts += 1
        pts[n_pts] = hi
        n_pts += 1
        for i in range(n_pts - 1):
            for l in range(k.n_moments):
                total[l] = 0.
            simpson_E(k, pts[i], pts[i + 1], tol, total)
            for l in range(k.n_moments):
                result[g, l] += total[l]

    arr = np.asarray(result)
    if k.mus == NULL:
        norm = arr[:, 0].sum()
    else:
        norm = arr.sum()
    return arr / norm if norm > 0. else arr
