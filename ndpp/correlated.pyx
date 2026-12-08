# cython: language_level=3
"""Correlated tabular energy-angle distributions (ENDF law 61).

At an incoming energy, each tabulated outgoing energy has its own cosine
distribution; as in OpenMC, the cosine distribution of the nearest tabulated
outgoing energy is used. Continuous cosine distributions are integrated with
quadrature and discrete ones exactly. The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module binds them.

"""

from openmc.stats import Tabular, Uniform, Discrete
import numpy as np

from ._core cimport Correlated as _Correlated, integrate_cm_legendre, \
    integrate_cm_histogram, ADIST_TABULAR, ADIST_UNIFORM, ADIST_DISCRETE, \
    LINLIN
from .distributions import interpolation_code

include "_arrays.pxi"


cdef class Correlated:
    """Correlated distribution at a single incoming energy.

    Parameters
    ----------
    adists : list of openmc.stats.Univariate
        Cosine distribution at each tabulated outgoing energy (tabular,
        uniform, or discrete)
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """
    cdef _Correlated d
    cdef object _keep

    def __init__(self, list adists, edist):
        cdef size_t n = len(adists)
        cdef size_t max_x = max(len(a.x) for a in adists)
        ax = np.zeros((n, max_x))
        ap = np.zeros((n, max_x))
        types = np.empty(n, dtype=np.intc)
        interps = np.empty(n, dtype=np.intc)
        dims = np.empty(n, dtype=np.intc)
        for i, a in enumerate(adists):
            dims[i] = len(a.x)
            ax[i, :dims[i]] = a.x
            ap[i, :dims[i]] = a.p
            # The interpolation law only applies to tabular distributions
            interps[i] = LINLIN
            if isinstance(a, Tabular):
                types[i] = ADIST_TABULAR
                interps[i] = interpolation_code(a.interpolation)
            elif isinstance(a, Uniform):
                types[i] = ADIST_UNIFORM
            elif isinstance(a, Discrete):
                types[i] = ADIST_DISCRETE
            else:
                raise ValueError("Invalid Angular Distribution Type")
        ex, ep = _f64(edist.x), _f64(edist.p)
        self._keep = (ax, ap, types, interps, dims, ex, ep)
        cdef double[:, ::1] axv = ax
        cdef double[:, ::1] apv = ap
        cdef int[::1] tv = types
        cdef int[::1] iv = interps
        cdef int[::1] dv = dims
        self.d.n_adists = n
        self.d.max_points = max_x
        self.d.adists_x = &axv[0, 0]
        self.d.adists_p = &apv[0, 0]
        self.d.adists_type = &tv[0]
        self.d.adists_interp = &iv[0]
        self.d.adists_dim = &dv[0]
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
        """Legendre moments over each outgoing group of lab-frame data,
        indexed by [outgoing group, order]. Continuous cosine distributions
        use the Lagrange-Gauss quadrature (mus_grid, wgts)."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        moments = np.empty((self.d.n_adists, order + 1))
        cdef double[:, ::1] o = out
        cdef double[:, ::1] m = moments
        self.d.adist_moments(_p1(mus_grid), mus_grid.shape[0], _p2(wgts),
                             order + 1, &m[0, 0])
        self.d.integrate_pieces(&Eouts[0], Eouts.shape[0], &m[0, 0],
                                order + 1, &o[0, 0])
        return out

    def integrate_lab_histogram(self, double[::1] Eouts, double[::1] mus):
        """Integrals over each outgoing group and cosine bin of lab-frame
        data, indexed by [outgoing group, cosine bin]."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        bins = np.empty((self.d.n_adists, mus.shape[0] - 1))
        cdef double[:, ::1] o = out
        cdef double[:, ::1] b = bins
        self.d.adist_bins(_p1(mus), mus.shape[0], &b[0, 0])
        self.d.integrate_pieces(&Eouts[0], Eouts.shape[0], &b[0, 0],
                                mus.shape[0] - 1, &o[0, 0])
        return out
