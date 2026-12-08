"""Two-body elastic scattering from a target in thermal motion.

This integrates the free-gas kernel for an arbitrary center-of-mass angular
distribution and, optionally, a varying target cross section, following
Sanchez, Previti, and Mostacci (Annals of Nuclear Energy 87, 2016). For the
isotropic or tabulated, constant cross section case,
:mod:`ndpp.freegas_sab` integrates the kernel adaptively and is more
accurate. The computations, including the search for the range of outgoing
energies (Brent's methods, as in SciPy), are in the C++ core
(``ndpp/core/freegas.hpp``); this module builds them from OpenMC data.

"""


import numpy as np

from . import _core
from .distributions import as_angular_tabular, interpolation_code

# Whether the constant cross section approximation is in use
_USE_CXS = True


def set_freegas_method(use_cxs):
    """Set the free-gas kernel used by :class:`TwoBody_FGK`.

    Parameters
    ----------
    use_cxs : bool
        Whether to use the constant cross section approximation ('cxs'), as
        opposed to the variation of the cross section with the relative
        energy ('doppler')

    """
    global _USE_CXS
    _USE_CXS = bool(use_cxs)


def freegas_uses_cxs():
    """Return whether the constant cross section free-gas kernel is in use.

    Returns
    -------
    bool
        The value last passed to :func:`set_freegas_method`

    """
    return _USE_CXS


class TwoBody_FGK(_core.TwoBodyFGK):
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

    def __init__(self, adist, Ein, awr, kT, xs, Eouts):
        adist = as_angular_tabular(adist)
        f64 = lambda a: np.ascontiguousarray(a, dtype=np.float64)  # noqa
        i64 = lambda a: np.ascontiguousarray(a, dtype=np.int64)  # noqa
        super().__init__(f64(adist.x), f64(adist.p),
                         interpolation_code(adist.interpolation), f64(xs.x),
                         f64(xs.y), i64(xs.breakpoints),
                         i64(xs.interpolation), _USE_CXS, Ein, awr, kT,
                         Eouts[0], Eouts[-1])
