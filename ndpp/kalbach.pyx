# cython: language_level=3
r"""Kalbach-Mann correlated energy-angle distributions (ENDF law 44).

At an incoming energy, the distribution is

.. math::

    f(E', \mu) = f(E') \frac{a}{2 \sinh a}
    \left[\cosh(a \mu) + r \sinh(a \mu)\right]

where :math:`f(E')` is the outgoing energy PDF, :math:`r` the precompound
fraction, and :math:`a` the angular slope, both tabulated in outgoing energy.
Kalbach-Mann data is given in the center-of-mass frame. The computations are
in the C++ core (``ndpp/core/distributions.hpp``); this module binds them.

"""

import numpy as np

from ._core cimport KalbachMann, integrate_cm_legendre, \
    integrate_cm_histogram
from .distributions import interpolation_code

include "_arrays.pxi"


cdef class KM:
    """Kalbach-Mann distribution at a single incoming energy.

    Parameters
    ----------
    slope : openmc.data.Tabulated1D
        Angular slope parameter, :math:`a`, as a function of outgoing energy
    precompound : openmc.data.Tabulated1D
        Precompound fraction, :math:`r`, as a function of outgoing energy;
        it shares the outgoing energy grid of `slope`
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """
    cdef KalbachMann d
    cdef object _keep

    def __init__(self, slope, precompound, edist):
        sx, sy = _f64(slope.x), _f64(slope.y)
        bp, it = _i64(slope.breakpoints), _i64(slope.interpolation)
        pre = _f64(precompound.y)
        ex, ep = _f64(edist.x), _f64(edist.p)
        self._keep = (sx, sy, bp, it, pre, ex, ep)
        self.d.slope.x = _dptr(sx)
        self.d.slope.y = _dptr(sy)
        self.d.slope.n = sx.shape[0]
        self.d.slope.breakpoints = _lptr(bp)
        self.d.slope.interpolation = _lptr(it)
        self.d.slope.n_regions = bp.shape[0]
        self.d.precompound = _dptr(pre)
        self.d.edist.x = _dptr(ex)
        self.d.edist.p = _dptr(ep)
        self.d.edist.n = ex.shape[0]
        self.d.edist.interpolation = interpolation_code(edist.interpolation)
        self.d.Eout_min = ex[0]
        self.d.Eout_max = ex[ex.shape[0] - 1]

    def __call__(self, double mu, double Eout):
        return self.d.eval(mu, Eout)

    def integrate_cm_legendre(self, double Ein, double[::1] Eouts, double awr,
                              int order):
        """Legendre moments over each lab-frame outgoing group, indexed by
        [outgoing group, order]."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        y = np.empty(order + 1)
        cdef double[:, ::1] o = out
        cdef double[::1] yv = y
        integrate_cm_legendre(self.d, Ein, &Eouts[0], Eouts.shape[0], awr,
                              order, &o[0, 0], &yv[0])
        return out

    def integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                               double awr, double[::1] mus):
        """Integrals over each lab-frame outgoing group and cosine bin,
        indexed by [outgoing group, cosine bin]."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        y = np.empty(mus.shape[0] - 1)
        cdef double[:, ::1] o = out
        cdef double[::1] yv = y
        integrate_cm_histogram(self.d, Ein, &Eouts[0], Eouts.shape[0], awr,
                               _p1(mus), mus.shape[0], &o[0, 0], &yv[0])
        return out

    def integrate_lab_legendre(self, Eouts, order, mus_grid, wgts):
        """Kalbach-Mann data is always in the center-of-mass frame."""
        return None

    def integrate_lab_histogram(self, Eouts, mus):
        """Kalbach-Mann data is always in the center-of-mass frame."""
        return None
