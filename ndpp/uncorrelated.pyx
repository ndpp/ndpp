# cython: language_level=3
r"""Uncorrelated energy-angle distributions.

The outgoing energy and cosine are independent:
:math:`f(E', \mu) = f(E') g(\mu)`. In the lab frame the outgoing group
integrals therefore separate into an energy integral and a cosine integral;
in the center-of-mass frame they are performed like those of the other
continuous distributions. The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module binds them.

"""

import numpy as np

from ._core cimport Uncorrelated as _Uncorrelated, integrate_cm_legendre, \
    integrate_cm_histogram
from .distributions import as_angular_tabular, interpolation_code

include "_arrays.pxi"


cdef class Uncorrelated:
    """Uncorrelated distribution at a single incoming energy.

    Parameters
    ----------
    adist : openmc.stats.Univariate or None
        Cosine distribution (converted with
        :func:`ndpp.distributions.as_angular_tabular`)
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """
    cdef _Uncorrelated d
    cdef object _keep

    def __init__(self, adist, edist):
        adist = as_angular_tabular(adist)
        ax, ap = _f64(adist.x), _f64(adist.p)
        ex, ep = _f64(edist.x), _f64(edist.p)
        self._keep = (ax, ap, ex, ep)
        self.d.adist.x = _dptr(ax)
        self.d.adist.p = _dptr(ap)
        self.d.adist.n = ax.shape[0]
        self.d.adist.interpolation = interpolation_code(adist.interpolation)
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
        """Legendre moments over each lab-frame outgoing group of
        center-of-mass data, indexed by [outgoing group, order]."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        y = np.empty(order + 1)
        cdef double[:, ::1] o = out
        cdef double[::1] yv = y
        integrate_cm_legendre(self.d, Ein, &Eouts[0], Eouts.shape[0], awr,
                              order, &o[0, 0], &yv[0])
        return out

    def integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                               double awr, double[::1] mus):
        """Integrals over each lab-frame outgoing group and cosine bin of
        center-of-mass data, indexed by [outgoing group, cosine bin]."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        y = np.empty(mus.shape[0] - 1)
        cdef double[:, ::1] o = out
        cdef double[::1] yv = y
        integrate_cm_histogram(self.d, Ein, &Eouts[0], Eouts.shape[0], awr,
                               _p1(mus), mus.shape[0], &o[0, 0], &yv[0])
        return out

    def integrate_lab_legendre(self, double[::1] Eouts, int order,
                               double[::1] mus_grid, double[:, ::1] wgts):
        """Legendre moments over each outgoing group of lab-frame data, from
        the Lagrange-Gauss quadrature (mus_grid, wgts)."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        moments = np.empty(order + 1)
        cdef double[:, ::1] o = out
        cdef double[::1] m = moments
        self.d.angle_moments(_p1(mus_grid), mus_grid.shape[0], _p2(wgts),
                             order + 1, &m[0])
        self.d.integrate_lab(&Eouts[0], Eouts.shape[0], &m[0], order + 1,
                             &o[0, 0])
        return out

    def integrate_lab_histogram(self, double[::1] Eouts, double[::1] mus):
        """Integrals over each outgoing group and cosine bin of lab-frame
        data."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        bins = np.empty(mus.shape[0] - 1)
        cdef double[:, ::1] o = out
        cdef double[::1] b = bins
        self.d.angle_bins(_p1(mus), mus.shape[0], &b[0])
        self.d.integrate_lab(&Eouts[0], Eouts.shape[0], &b[0],
                             mus.shape[0] - 1, &o[0, 0])
        return out
