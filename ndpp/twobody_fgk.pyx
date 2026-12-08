# cython: language_level=3
"""Two-body elastic scattering from a target in thermal motion.

This integrates the free-gas kernel for an arbitrary center-of-mass angular
distribution and, optionally, a varying target cross section, following
Sanchez, Previti, and Mostacci (Annals of Nuclear Energy 87, 2016). For the
isotropic or tabulated, constant cross section case,
:mod:`ndpp.freegas_sab` integrates the kernel adaptively and is more
accurate. The computations, including the search for the range of outgoing
energies (Brent's methods, as in SciPy), are in the C++ core
(``ndpp/core/freegas.hpp``); this module binds them.

"""

import numpy as np

from ._core cimport TwoBodyFGK
from .distributions import as_angular_tabular, interpolation_code

include "_arrays.pxi"

# Whether the constant cross section approximation is in use
cdef bint _USE_CXS = True


def set_freegas_method(bint use_cxs):
    """Set the free-gas kernel used by :class:`TwoBody_FGK`.

    Parameters
    ----------
    use_cxs : bool
        Whether to use the constant cross section approximation ('cxs'), as
        opposed to the variation of the cross section with the relative
        energy ('doppler')

    """
    global _USE_CXS
    _USE_CXS = use_cxs


def freegas_uses_cxs():
    """Return whether the constant cross section free-gas kernel is in use.

    Returns
    -------
    bool
        The value last passed to :func:`set_freegas_method`

    """
    return _USE_CXS


cdef class TwoBody_FGK:
    """Free-gas two-body distribution at a single incoming energy.

    Parameters
    ----------
    adist : openmc.stats.Univariate or None
        Center-of-mass cosine distribution
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    kT : float
        Target temperature in eV
    xs : openmc.data.Tabulated1D
        Elastic cross section (used by the Doppler kernel)
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV

    """
    cdef TwoBodyFGK d
    cdef object _keep

    def __init__(self, adist, double Ein, double awr, double kT, xs,
                 double[::1] Eouts):
        adist = as_angular_tabular(adist)
        ax, ap = _f64(adist.x), _f64(adist.p)
        xx, xy = _f64(xs.x), _f64(xs.y)
        bp, it = _i64(xs.breakpoints), _i64(xs.interpolation)
        self._keep = (ax, ap, xx, xy, bp, it)
        self.d.kernel.adist.x = _dptr(ax)
        self.d.kernel.adist.p = _dptr(ap)
        self.d.kernel.adist.n = ax.shape[0]
        self.d.kernel.adist.interpolation = \
            interpolation_code(adist.interpolation)
        self.d.kernel.xs.x = _dptr(xx)
        self.d.kernel.xs.y = _dptr(xy)
        self.d.kernel.xs.n = xx.shape[0]
        self.d.kernel.xs.breakpoints = _lptr(bp)
        self.d.kernel.xs.interpolation = _lptr(it)
        self.d.kernel.xs.n_regions = bp.shape[0]
        self.d.kernel.constant_xs = _USE_CXS
        self.d.kernel.beta = (awr + 1.) / awr
        self.d.kernel.half_beta_2 = \
            0.25 * self.d.kernel.beta * self.d.kernel.beta
        self.d.kernel.alpha = awr / kT
        self.d.kernel.awr = awr
        self.d.kernel.kT = kT
        self.d.Ein = Ein
        status = self.d.set_range(Eouts[0], Eouts[Eouts.shape[0] - 1])
        if status != 0:
            raise RuntimeError(f"Could not bound the free-gas kernel at "
                               f"Ein = {Ein} eV (status {status})")

    @property
    def Eout_min(self):
        return self.d.Eout_min

    @property
    def Eout_max(self):
        return self.d.Eout_max

    def kernel(self, double[::1] mus, double Eout):
        """The free-gas kernel at lab cosines mus and outgoing energy Eout."""
        result = np.empty(mus.shape[0])
        cdef double[::1] r = result
        self.d.kernel.er_integral(_p1(mus), mus.shape[0], Eout, self.d.Ein,
                                  &r[0])
        return result

    def integrate_cm_legendre(self, double Ein, double[::1] Eouts, int order,
                              double[::1] mus_grid, double[:, ::1] wgts):
        """Legendre moments over each outgoing group, from the
        Lagrange-Gauss quadrature (mus_grid, wgts)."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        fmu = np.empty(mus_grid.shape[0])
        grid = np.empty(order + 1)
        cdef double[:, ::1] o = out
        cdef double[::1] fv = fmu
        cdef double[::1] gv = grid
        self.d.integrate_legendre(&Eouts[0], Eouts.shape[0], order,
                                  _p1(mus_grid), mus_grid.shape[0],
                                  _p2(wgts), &o[0, 0], &fv[0], &gv[0])
        return out

    def integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                               double[::1] mus):
        """Integrals over each outgoing group and lab cosine bin."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        grid = np.empty(mus.shape[0] - 1)
        cdef double[:, ::1] o = out
        cdef double[::1] gv = grid
        self.d.integrate_histogram(&Eouts[0], Eouts.shape[0], _p1(mus),
                                   mus.shape[0], &o[0, 0], &gv[0])
        return out
