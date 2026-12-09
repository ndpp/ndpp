"""Correlated tabular energy-angle distributions (ENDF law 61).

At an incoming energy, each tabulated outgoing energy has its own cosine
distribution; as in OpenMC, the cosine distribution of the nearest tabulated
outgoing energy is used. Continuous cosine distributions are integrated with
quadrature and discrete ones exactly. The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module builds them from OpenMC data.

"""


import numpy as np
from openmc.stats import Tabular, Uniform, Discrete

from . import _core
from .distributions import interpolation_code


class Correlated(_core.Correlated):
    """Correlated distribution at a single incoming energy.

    Parameters
    ----------
    adists : list of openmc.stats.Univariate
        Cosine distribution at each tabulated outgoing energy (tabular,
        uniform, or discrete)
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """

    def __init__(self, adists, edist):
        n = len(adists)
        max_x = max(len(a.x) for a in adists)
        # The cosine distributions are padded to a common length
        ax = np.zeros((n, max_x))
        ap = np.zeros((n, max_x))
        types, interps, dims = [], [], []
        for i, a in enumerate(adists):
            dims.append(len(a.x))
            ax[i, :dims[i]] = a.x
            ap[i, :dims[i]] = a.p
            # The interpolation law only applies to tabular distributions
            if isinstance(a, Tabular):
                types.append(_core.ADIST_TABULAR)
                interps.append(interpolation_code(a.interpolation))
            elif isinstance(a, Uniform):
                types.append(_core.ADIST_UNIFORM)
                interps.append(_core.LINLIN)
            elif isinstance(a, Discrete):
                types.append(_core.ADIST_DISCRETE)
                interps.append(_core.LINLIN)
            else:
                raise ValueError("Invalid Angular Distribution Type")
        super().__init__(ax, ap, types, interps, dims,
                         np.ascontiguousarray(edist.x, dtype=np.float64),
                         np.ascontiguousarray(edist.p, dtype=np.float64),
                         interpolation_code(edist.interpolation))
