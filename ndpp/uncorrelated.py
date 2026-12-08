r"""Uncorrelated energy-angle distributions.

The outgoing energy and cosine are independent:
:math:`f(E', \mu) = f(E') g(\mu)`. In the lab frame the outgoing group
integrals therefore separate into an energy integral and a cosine integral;
in the center-of-mass frame they are performed like those of the other
continuous distributions. The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module builds them from OpenMC data.

"""


import numpy as np

from . import _core
from .distributions import as_angular_tabular, interpolation_code


class Uncorrelated(_core.Uncorrelated):
    """Uncorrelated distribution at a single incoming energy.

    Parameters
    ----------
    adist : openmc.stats.Univariate or None
        Cosine distribution (converted with
        :func:`ndpp.distributions.as_angular_tabular`)
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """

    def __init__(self, adist, edist):
        adist = as_angular_tabular(adist)
        super().__init__(_f64(adist.x), _f64(adist.p),
                         interpolation_code(adist.interpolation),
                         _f64(edist.x), _f64(edist.p),
                         interpolation_code(edist.interpolation))


def _f64(a):
    return np.ascontiguousarray(a, dtype=np.float64)
