r"""Two-body scattering from a target at rest.

Elastic and discrete-level inelastic scattering determine the outgoing energy
from the center-of-mass cosine :math:`w`, so only the angular distribution is
integrated. With :math:`R = A \sqrt{1 + Q (A + 1) / (A E_{in})}`, the lab
cosine is

.. math::

    \mu = \frac{1 + R w}{\sqrt{1 + R^2 + 2 R w}}

and the integrals over each outgoing group are taken over the range of
:math:`w` that maps into the group. The computations are in the C++ core
(``ndpp/core/twobody_tar.hpp``); this module builds them from OpenMC data.

"""


import numpy as np

from . import _core
from .distributions import as_angular_tabular, interpolation_code


class TwoBody_TAR(_core.TwoBodyTAR):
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

    def __init__(self, adist, Ein, awr, q_value):
        adist = as_angular_tabular(adist)
        R = awr * np.sqrt((1. + q_value * (awr + 1.) / (awr * Ein)))
        super().__init__(np.ascontiguousarray(adist.x, dtype=np.float64),
                         np.ascontiguousarray(adist.p, dtype=np.float64),
                         interpolation_code(adist.interpolation), R, awr)
