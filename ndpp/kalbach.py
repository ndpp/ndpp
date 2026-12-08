r"""Kalbach-Mann correlated energy-angle distributions (ENDF law 44).

At an incoming energy, the distribution is

.. math::

    f(E', \mu) = f(E') \frac{a}{2 \sinh a}
    \left[\cosh(a \mu) + r \sinh(a \mu)\right]

where :math:`f(E')` is the outgoing energy PDF, :math:`r` the precompound
fraction, and :math:`a` the angular slope, both tabulated in outgoing energy.
Kalbach-Mann data is given in the center-of-mass frame. The computations are
in the C++ core (``ndpp/core/distributions.hpp``); this module builds them from OpenMC data.

"""


import numpy as np

from . import _core
from .distributions import interpolation_code


class KM(_core.KalbachMann):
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

    def __init__(self, slope, precompound, edist):
        super().__init__(_f64(slope.x), _f64(slope.y),
                         _i64(slope.breakpoints), _i64(slope.interpolation),
                         _f64(precompound.y), _f64(edist.x), _f64(edist.p),
                         interpolation_code(edist.interpolation))

    def integrate_lab_legendre(self, Eouts, order, mus_grid, wgts):
        """Kalbach-Mann data is always in the center-of-mass frame."""
        return None

    def integrate_lab_histogram(self, Eouts, mus):
        """Kalbach-Mann data is always in the center-of-mass frame."""
        return None


def _f64(a):
    return np.ascontiguousarray(a, dtype=np.float64)


def _i64(a):
    return np.ascontiguousarray(a, dtype=np.int64)
