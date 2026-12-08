# cython: language_level=3
r"""N-body phase space distributions (ENDF law 6).

The center-of-mass outgoing energy PDF of one of :math:`n` particles is

.. math::

    f(E') = C_n \sqrt{E'} \left(E_{max} - E'\right)^{3n/2 - 4}

isotropic in the center-of-mass frame, where :math:`E_{max}` is the maximum
center-of-mass energy available to the particle and :math:`C_n` normalizes
the PDF (see the ENDF-6 manual). The computations are in the C++ core
(``ndpp/core/distributions.hpp``); this module binds them.

"""

from libc.math cimport sqrt
import numpy as np

from ._core cimport NBody as _NBody, integrate_cm_legendre, \
    integrate_cm_histogram

include "_arrays.pxi"

_PI = np.pi


cdef class NBody:
    """N-body phase space distribution at a single incoming energy.

    Parameters
    ----------
    this : openmc.data.NBodyPhaseSpace
        Distribution data
    Ein : float
        Incoming energy in eV

    """
    cdef _NBody d

    def __init__(self, this, Ein):
        Ap = this.total_mass
        Emax = (Ap - 1.) / Ap * \
            (this.atomic_weight_ratio / (this.atomic_weight_ratio + 1.) *
             Ein + this.q_value)
        # Estar is also ECM in some of the ENDF/NJOY references
        self.d.Emax = Emax
        self.d.Estar = Ein * (1. / (this.atomic_weight_ratio + 1.))
        if this.n_particles == 3:
            self.d.C = 4. / (_PI * (Emax * Emax))
            self.d.exponent = 0.5
        elif this.n_particles == 4:
            self.d.C = 105. / (32. * sqrt(Emax**7))
            self.d.exponent = 2
        elif this.n_particles == 5:
            self.d.C = 256. / (14. * _PI * (Emax**5))
            self.d.exponent = 3.5
        self.d.Eout_min = 0.
        self.d.Eout_max = Emax

    @property
    def Emax(self):
        return self.d.Emax

    @property
    def Estar(self):
        return self.d.Estar

    @property
    def C(self):
        return self.d.C

    @property
    def exponent(self):
        return self.d.exponent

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
        """Legendre moments over each outgoing group of lab-frame data."""
        out = np.zeros((Eouts.shape[0] - 1, order + 1))
        grid = np.empty(order + 1)
        cdef double[:, ::1] o = out
        cdef double[::1] gv = grid
        self.d.integrate_lab(&Eouts[0], Eouts.shape[0], NULL, 0, order + 1,
                             &o[0, 0], &gv[0])
        return out

    def integrate_lab_histogram(self, double[::1] Eouts, double[::1] mus):
        """Integrals over each outgoing group and cosine bin of lab-frame
        data."""
        out = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        grid = np.empty(mus.shape[0] - 1)
        cdef double[:, ::1] o = out
        cdef double[::1] gv = grid
        self.d.integrate_lab(&Eouts[0], Eouts.shape[0], _p1(mus), mus.shape[0],
                             mus.shape[0] - 1, &o[0, 0], &gv[0])
        return out
