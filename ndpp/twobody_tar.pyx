# cython: language_level=3
r"""Two-body scattering from a target at rest.

Elastic and discrete-level inelastic scattering determine the outgoing energy
from the center-of-mass cosine :math:`w`, so only the angular distribution is
integrated. With :math:`R = A \sqrt{1 + Q (A + 1) / (A E_{in})}`, the lab
cosine is

.. math::

    \mu = \frac{1 + R w}{\sqrt{1 + R^2 + 2 R w}}

and the integrals over each outgoing group are taken over the range of
:math:`w` that maps into the group. The computations are in the C++ core
(``ndpp/core/twobody_tar.hpp``); this module binds them.

"""

from libc.math cimport sqrt
import numpy as np

from ._core cimport TwoBodyTAR
from .distributions import as_angular_tabular, interpolation_code

include "_arrays.pxi"


cdef class TwoBody_TAR:
    """Target-at-rest two-body distribution at a single incoming energy.

    Parameters
    ----------
    adist : openmc.stats.Univariate or None
        Center-of-mass cosine distribution
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    q_value : float
        Reaction Q-value in eV

    """
    cdef TwoBodyTAR d
    cdef object _keep

    def __init__(self, adist, double Ein, double awr, double q_value):
        adist = as_angular_tabular(adist)
        ax, ap = _f64(adist.x), _f64(adist.p)
        self._keep = (ax, ap)
        self.d.adist.x = _dptr(ax)
        self.d.adist.p = _dptr(ap)
        self.d.adist.n = ax.shape[0]
        self.d.adist.interpolation = interpolation_code(adist.interpolation)
        self.d.R = awr * sqrt((1. + q_value * (awr + 1.) / (awr * Ein)))
        self.d.awr = awr

    def to_lab(self, double w):
        """Lab cosine of a center-of-mass cosine."""
        return self.d.to_lab(w)

    def integrate_cm_legendre(self, double Ein, double[::1] Eouts, int order):
        """Legendre moments over each outgoing group, indexed by
        [outgoing group, order]."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        cdef double[:, ::1] o = out
        self.d.integrate_legendre(Ein, &Eouts[0], Eouts.shape[0], order,
                                  &o[0, 0])
        return out

    def integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                               double[::1] mus):
        """Integrals over each outgoing group and lab cosine bin, indexed by
        [outgoing group, cosine bin]."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        points = np.empty(TwoBodyTAR.max_points(mus.shape[0]))
        cdef double[:, ::1] o = out
        cdef double[::1] pv = points
        self.d.integrate_histogram(Ein, &Eouts[0], Eouts.shape[0], _p1(mus),
                                   mus.shape[0], &o[0, 0], &pv[0])
        return out
