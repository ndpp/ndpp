r"""N-body phase space distributions (ENDF law 6).

The center-of-mass outgoing energy PDF of one of :math:`n` particles is

.. math::

    f(E') = C_n \sqrt{E'} \left(E_{max} - E'\right)^{3n/2 - 4}

isotropic in the center-of-mass frame, where :math:`E_{max}` is the maximum
center-of-mass energy available to the particle and :math:`C_n` normalizes
the PDF (see the ENDF-6 manual). The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module builds them from OpenMC data.

"""


import numpy as np

from . import _core


class NBody(_core.NBody):
    """N-body phase space distribution at a single incoming energy.

    Parameters
    ----------
    this : openmc.data.NBodyPhaseSpace
        Distribution data
    Ein : float
        Incoming energy in eV

    """

    def __init__(self, this, Ein):
        Ap = this.total_mass
        awr = this.atomic_weight_ratio
        Emax = (Ap - 1.) / Ap * (awr / (awr + 1.) * Ein + this.q_value)
        # Estar is also ECM in some of the ENDF/NJOY references
        Estar = Ein * (1. / (awr + 1.))
        if this.n_particles == 3:
            C = 4. / (np.pi * (Emax * Emax))
            exponent = 0.5
        elif this.n_particles == 4:
            C = 105. / (32. * np.sqrt(Emax**7))
            exponent = 2.
        elif this.n_particles == 5:
            C = 256. / (14. * np.pi * (Emax**5))
            exponent = 3.5
        else:
            raise ValueError(f"Unsupported number of particles: "
                             f"{this.n_particles}")
        super().__init__(Emax, Estar, C, exponent)

    def integrate_lab_legendre(self, Eouts, order, mus_grid=None, wgts=None):
        """Legendre moments over each outgoing group of lab-frame data."""
        return super().integrate_lab_legendre(Eouts, order)
