# cython: language_level=3
r"""Accurate integration of the free-gas scattering kernel.

For elastic scattering from a target with a constant cross section whose
nuclei move with a Maxwellian distribution, the double-differential
scattering kernel is (up to a constant factor that cancels when the result
is normalized)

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
kernel at each (E', mu) is multiplied by the ratio of the anisotropic to the
isotropic kernel. With :math:`v` and :math:`v'` the incoming and outgoing
neutron velocities and :math:`q = v - v'`, elastic scattering requires the
center-of-mass velocity to lie in the plane bisecting :math:`v` and
:math:`v'`; at a distance :math:`r` from their midpoint in that plane the
center-of-mass cosine is :math:`\omega = (r^2 - q^2/4) / (r^2 + q^2/4)`, and
:math:`r` follows a Rice distribution, so the ratio is twice the expectation
of the cosine PDF over it.

The computations are in the C++ core (``ndpp/core/freegas_sab.hpp``),
written with an explicit stack and fixed-size arrays (no recursion or
allocation) so that they map directly onto a GPU; this module binds them.

"""

import numpy as np

from ._core cimport Kernel, MAX_MOMENTS, integrate_groups

# Largest number of cosine bins (or Legendre moments) supported, for callers
MAX_BINS = MAX_MOMENTS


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
        independent of the target velocity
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
    """Integrate the kernel set up in k over each outgoing group and
    normalize; shared by freegas_legendre and freegas_histogram."""
    cdef double[::1] x, p
    cdef double[:, ::1] r
    if Ein <= 0. or awr <= 0. or kT <= 0.:
        raise ValueError("Ein, awr, and kT must be positive")
    k.n_cm = 0
    k.cm_histogram = False
    k.cm_mu = NULL
    k.cm_pdf = NULL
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

    arr = np.zeros((Eouts.shape[0] - 1, k.n_moments))
    r = arr
    integrate_groups(k[0], &Eouts[0], Eouts.shape[0], tolerance, &r[0, 0])

    if k.mus == NULL:
        norm = arr[:, 0].sum()
    else:
        norm = arr.sum()
    return arr / norm if norm > 0. else arr
