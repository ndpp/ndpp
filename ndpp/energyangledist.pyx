#cython: cdivision=True
#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: initializedcheck=False

"""Base class for the continuous energy-angle distributions.

The Kalbach-Mann, correlated, uncorrelated, and N-body phase space kernels all
derive from :class:`EnergyAngle_Cython`; each provides :meth:`eval`, the
joint density of the outgoing energy and cosine in the frame the data is given
in. This module provides the integration of center-of-mass (CM) frame data
over lab-frame outgoing energy groups and cosines, which is common to all of
them.

For a CM-frame density :math:`f(E', \\mu')`, the lab-frame density is

.. math::

    f_L(E, \\mu) = f\\left(E', \\mu'\\right) J, \\quad
    E' = E \\left(1 + c^2 - 2 c \\mu\\right), \\quad
    \\mu' = J (\\mu - c), \\quad J = \\left(1 + c^2 - 2 c \\mu\\right)^{-1/2}

where :math:`c = \\sqrt{E_{in} / E} / (A + 1)` and :math:`J` is the Jacobian
of the transformation. Only lab cosines that map to CM energies within
:math:`[E'_{min}, E'_{max}]` contribute.

"""

import numpy as np


cdef class EnergyAngle_Cython:
    """Common data and integration routines for the continuous energy-angle
    distributions (Kalbach-Mann, correlated, uncorrelated, and N-body).

    Derived classes set the outgoing energy PDF (:attr:`edist_x`,
    :attr:`edist_p`, :attr:`edist_interpolation`) and its range
    (:attr:`Eout_min`, :attr:`Eout_max`) and implement :meth:`eval`.

    """

    cdef double eval(self, double mu, double Eout):
        """Joint density of the outgoing cosine and energy, in the frame of
        the data. Implemented by each derived class."""
        pass

    cdef double eval_cm(self, double mu_l, double Eo_l, double c, double J,
                        double Ein):
        """Evaluate the CM-frame density at the CM point corresponding to a
        lab-frame cosine and outgoing energy (without the Jacobian).

        Parameters
        ----------
        mu_l : double
            Lab-frame cosine
        Eo_l : double
            Lab-frame outgoing energy in eV
        c : double
            :math:`\\sqrt{E_{in} / E_{out}} / (A + 1)`
        J : double
            :math:`(1 + c^2 - 2 c \\mu_l)^{-1/2}`
        Ein : double
            Incoming energy in eV (unused; kept for derived classes)

        """
        cdef double Eo_cm, mu_cm
        Eo_cm = Eo_l / (J * J)
        mu_cm = J * (mu_l - c)
        return self.eval(mu_cm, Eo_cm)

    cdef bint lab_mu_range(self, double Ein, double Eout, double inv_awrp1,
                           double* c, double* mu_lo, double* mu_hi):
        """Find the lab cosines that map to valid CM outgoing energies.

        Parameters
        ----------
        Ein : double
            Incoming energy in eV
        Eout : double
            Lab-frame outgoing energy in eV
        inv_awrp1 : double
            :math:`1 / (A + 1)`
        c : double*
            Set to :math:`\\sqrt{E_{in} / E_{out}} / (A + 1)`
        mu_lo, mu_hi : double*
            Set to the lowest and highest contributing lab cosines

        Returns
        -------
        bint
            Whether any lab cosine contributes at Eout

        """
        if Eout <= 0.:
            return False
        c[0] = inv_awrp1 * sqrt(Ein / Eout)
        # E' = E (1 + c^2 - 2 c mu) decreases with mu, so the largest CM
        # energy gives the lowest lab cosine and vice versa
        mu_lo[0] = max(-1., (1. + c[0] * c[0] - self.Eout_max / Eout) /
                       (2. * c[0]))
        mu_hi[0] = min(1., (1. + c[0] * c[0] - self.Eout_min / Eout) /
                       (2. * c[0]))
        return mu_lo[0] < mu_hi[0]

    cdef void lab_legendre_moments(self, double Ein, double Eout,
                                   double inv_awrp1, double[::1] y):
        """Legendre moments of the lab-frame density at one outgoing energy.

        Integrates :math:`P_l(\\mu) f_L(E_{out}, \\mu)` over the contributing
        lab cosines with Gauss-Legendre quadrature.

        Parameters
        ----------
        Ein : double
            Incoming energy in eV
        Eout : double
            Lab-frame outgoing energy in eV
        inv_awrp1 : double
            :math:`1 / (A + 1)`
        y : double[::1]
            Set to the moments, one per Legendre order

        """
        cdef int l, p
        cdef double c, mu_lo, mu_hi, dmu, u, J

        for l in range(y.shape[0]):
            y[l] = 0.
        if not self.lab_mu_range(Ein, Eout, inv_awrp1, &c, &mu_lo, &mu_hi):
            return

        dmu = mu_hi - mu_lo
        for p in range(_N_QUAD):
            u = _POINTS[p] * dmu + mu_lo
            J = 1. / sqrt(1. + c * c - 2. * c * u)
            _FMU[p] = _WEIGHTS[p] * self.eval_cm(u, Eout, c, J, Ein) * J
        for l in range(y.shape[0]):
            for p in range(_N_QUAD):
                u = _POINTS[p] * dmu + mu_lo
                y[l] += _FMU[p] * eval_legendre(l, u)
            y[l] *= dmu

    cdef void lab_histogram_bins(self, double Ein, double Eout,
                                 double inv_awrp1, double[::1] mus,
                                 double[::1] y):
        """Integrals of the lab-frame density over each lab cosine bin at one
        outgoing energy.

        Parameters
        ----------
        Ein : double
            Incoming energy in eV
        Eout : double
            Lab-frame outgoing energy in eV
        inv_awrp1 : double
            :math:`1 / (A + 1)`
        mus : double[::1]
            Lab-frame cosine bin boundaries
        y : double[::1]
            Set to the integral over each bin

        """
        cdef int l, p
        cdef double c, mu_lo, mu_hi, lo, hi, dmu, u, J, value

        for l in range(y.shape[0]):
            y[l] = 0.
        if not self.lab_mu_range(Ein, Eout, inv_awrp1, &c, &mu_lo, &mu_hi):
            return

        for l in range(mus.shape[0] - 1):
            lo = max(mus[l], mu_lo)
            hi = min(mus[l + 1], mu_hi)
            if hi <= lo:
                continue
            dmu = hi - lo
            value = 0.
            for p in range(_N_QUAD):
                u = _POINTS[p] * dmu + lo
                J = 1. / sqrt(1. + c * c - 2. * c * u)
                value += _WEIGHTS[p] * self.eval_cm(u, Eout, c, J, Ein) * J
            y[l] = value * dmu

    cdef bint lab_energy_range(self, double Ein, double awr,
                               double[::1] Eouts, double* lo, double* hi):
        """Find the range of lab-frame outgoing energies, limited to the
        group structure.

        Returns
        -------
        bint
            Whether the range is non-empty

        """
        cdef double inv_awrp1 = 1. / (awr + 1.)
        lo[0] = Ein * (sqrt(self.Eout_min / Ein) - inv_awrp1)**2
        hi[0] = Ein * (sqrt(self.Eout_max / Ein) + inv_awrp1)**2
        # When Eout_min is below the CM-frame energy of the lab-frame rest
        # point, a lab energy of zero is reachable
        if sqrt(self.Eout_min / Ein) < inv_awrp1 and \
                sqrt(self.Eout_max / Ein) >= inv_awrp1:
            lo[0] = 0.
        lo[0] = max(Eouts[0], lo[0])
        hi[0] = min(Eouts[Eouts.shape[0] - 1], hi[0])
        return lo[0] < hi[0]

    cpdef integrate_cm_legendre(self, double Ein, double[::1] Eouts,
                                double awr, int order):
        """Integrate this CM-frame distribution over each lab-frame outgoing
        energy group, expanding the lab-frame angular dependence in Legendre
        polynomials.

        Within each group the outgoing energy integral is performed with the
        composite Simpson's 3/8 rule on :data:`_N_EOUT` points.

        Parameters
        ----------
        Ein : double
            Incoming energy in eV
        Eouts : double[::1]
            Outgoing energy group boundaries in eV
        awr : double
            Atomic weight ratio of the target
        order : int
            Legendre expansion order

        Returns
        -------
        numpy.ndarray of float
            Moments indexed by [outgoing group, Legendre order]

        """
        cdef int g, eo, l
        cdef double Eout_l_min, Eout_l_max, lo, hi, dE, Eout
        cdef double inv_awrp1 = 1. / (awr + 1.)
        cdef double[::1] y = np.zeros(order + 1)
        cdef np.ndarray[np.double_t, ndim=2] integral

        integral = np.zeros((Eouts.shape[0] - 1, order + 1))
        if not self.lab_energy_range(Ein, awr, Eouts, &Eout_l_min,
                                     &Eout_l_max):
            return integral

        for g in range(Eouts.shape[0] - 1):
            lo = max(Eouts[g], Eout_l_min)
            hi = min(Eouts[g + 1], Eout_l_max)
            if hi <= lo:
                continue
            dE = (hi - lo) / (_N_EOUT_DOUBLE - 1.)
            for eo in range(_N_EOUT):
                Eout = hi if eo == _N_EOUT - 1 else lo + eo * dE
                self.lab_legendre_moments(Ein, Eout, inv_awrp1, y)
                for l in range(order + 1):
                    integral[g, l] += _SIMPSON_WEIGHTS[eo] * y[l]
            for l in range(order + 1):
                integral[g, l] *= dE

        return integral

    cpdef integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                                 double awr, double[::1] mus):
        """Integrate this CM-frame distribution over each lab-frame outgoing
        energy group and lab-frame cosine bin.

        Parameters
        ----------
        Ein : double
            Incoming energy in eV
        Eouts : double[::1]
            Outgoing energy group boundaries in eV
        awr : double
            Atomic weight ratio of the target
        mus : double[::1]
            Lab-frame cosine bin boundaries

        Returns
        -------
        numpy.ndarray of float
            Integrals indexed by [outgoing group, cosine bin]

        """
        cdef int g, eo, l
        cdef double Eout_l_min, Eout_l_max, lo, hi, dE, Eout
        cdef double inv_awrp1 = 1. / (awr + 1.)
        cdef double[::1] y = np.zeros(mus.shape[0] - 1)
        cdef np.ndarray[np.double_t, ndim=2] integral

        integral = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        if not self.lab_energy_range(Ein, awr, Eouts, &Eout_l_min,
                                     &Eout_l_max):
            return integral

        for g in range(Eouts.shape[0] - 1):
            lo = max(Eouts[g], Eout_l_min)
            hi = min(Eouts[g + 1], Eout_l_max)
            if hi <= lo:
                continue
            dE = (hi - lo) / (_N_EOUT_DOUBLE - 1.)
            for eo in range(_N_EOUT):
                Eout = hi if eo == _N_EOUT - 1 else lo + eo * dE
                self.lab_histogram_bins(Ein, Eout, inv_awrp1, mus, y)
                for l in range(y.shape[0]):
                    integral[g, l] += _SIMPSON_WEIGHTS[eo] * y[l]
            for l in range(y.shape[0]):
                integral[g, l] *= dE

        return integral

    cpdef integrate_lab_legendre(self, double[::1] Eouts, int order,
                                 double[::1] mus_grid, double[:, ::1] wgts):
        """Integrate lab-frame data with Legendre moments; implemented by the
        derived classes that support lab-frame data."""
        pass

    cpdef integrate_lab_histogram(self, double[::1] Eouts, double[::1] mus):
        """Integrate lab-frame data over cosine bins; implemented by the
        derived classes that support lab-frame data."""
        pass
