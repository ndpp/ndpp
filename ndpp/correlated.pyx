#cython: cdivision=True
#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: initializedcheck=False

"""Correlated tabular energy-angle distributions (ENDF law 61).

At an incoming energy, each tabulated outgoing energy has its own cosine
distribution; as in OpenMC, the cosine distribution of the nearest tabulated
outgoing energy is used. Continuous cosine distributions are integrated with
quadrature and discrete ones exactly.

"""

from openmc.stats import Tabular, Uniform, Discrete
import numpy as np

from .distributions import interpolation_code


cdef class Correlated(EnergyAngle_Cython):
    """ Class to contain the data and methods for a correlated distribution;
    """

    def __init__(self, list adists, edist):
        cdef size_t num_adists = len(adists)
        cdef size_t max_x, i, j

        # Find the maximum dimension for the angular distribution data
        max_x = 0
        for i in range(num_adists):
            if len(adists[i].x) > max_x:
                max_x = len(adists[i].x)

        # Now store the data
        self.adists_x = cvarray(shape=(num_adists, max_x),
                                itemsize=sizeof(double), format="d")
        self.adists_p = cvarray(shape=(num_adists, max_x),
                                itemsize=sizeof(double), format="d")
        self.adists_type = cvarray(shape=(num_adists,), itemsize=sizeof(int),
                                   format="i")
        self.adists_interp = cvarray(shape=(num_adists,),
                                     itemsize=sizeof(int), format="i")
        self.adists_dim = cvarray(shape=(num_adists,), itemsize=sizeof(int),
                                  format="i")

        for i in range(num_adists):
            self.adists_dim[i] = len(adists[i].x)
            for j in range(self.adists_dim[i]):
                self.adists_x[i, j] = adists[i].x[j]
                self.adists_p[i, j] = adists[i].p[j]
            # The interpolation law only applies to tabular distributions
            self.adists_interp[i] = LINLIN
            if isinstance(adists[i], Tabular):
                self.adists_type[i] = _ADIST_TYPE_TABULAR
                self.adists_interp[i] = \
                    interpolation_code(adists[i].interpolation)
            elif isinstance(adists[i], Uniform):
                self.adists_type[i] = _ADIST_TYPE_UNIFORM
            elif isinstance(adists[i], Discrete):
                self.adists_type[i] = _ADIST_TYPE_DISCRETE
            else:
                raise ValueError("Invalid Angular Distribution Type")

        self.edist_x = edist.x
        self.edist_p = edist.p
        self.edist_interpolation = interpolation_code(edist.interpolation)

        # Set the Eout min and max attributes
        self.Eout_min = self.edist_x[0]
        self.Eout_max = self.edist_x[self.edist_x.shape[0] - 1]

    def __call__(self, double mu, double Eout):
        return self.eval(mu, Eout)

    cdef size_t nearest_adist(self, double Eout, double* f_Eout):
        """Evaluate the outgoing energy PDF at Eout and return the index of
        the angular distribution to use there.

        The angular distribution of the nearest tabulated outgoing energy is
        used, consistent with OpenMC. If two consecutive outgoing energies
        are equal, the lower distribution is used.
        """
        cdef size_t i
        cdef double interpolant

        f_Eout[0] = tabular_eval_w_search_params(
            self.edist_x, self.edist_p, self.edist_x.shape[0] - 1,
            self.edist_interpolation, Eout, &i)

        # At (or within round-off of) the top tabulated energy the search
        # returns the last index, which has no upper neighbor to compare to
        if i >= <size_t>(self.edist_x.shape[0] - 1):
            return self.edist_x.shape[0] - 1

        interpolant = self.edist_x[i + 1] - self.edist_x[i]
        if interpolant > 0.:
            interpolant = (Eout - self.edist_x[i]) / interpolant
            if interpolant > 0.5:
                i += 1
        return i

    cdef double adist_eval(self, size_t i, double mu):
        """Evaluate the density of continuous angular distribution i at mu.

        Discrete distributions have no density and evaluate to zero here;
        the integration routines treat them separately.
        """
        if self.adists_type[i] == _ADIST_TYPE_TABULAR:
            return tabular_eval(self.adists_x[i, :], self.adists_p[i, :],
                                self.adists_dim[i] - 1, self.adists_interp[i],
                                mu)
        elif self.adists_type[i] == _ADIST_TYPE_UNIFORM:
            return 0.5
        return 0.

    cdef double eval(self, double mu, double Eout):
        # Compute f(Eout) * g(mu, Eout) for the correlated distribution
        cdef double f
        cdef size_t i

        i = self.nearest_adist(Eout, &f)
        return f * self.adist_eval(i, mu)

    cpdef integrate_lab_legendre(self, double[::1] Eouts, int order,
                                 double[::1] mus_grid, double[:, ::1] wgts):
        """Integrate this lab-frame distribution over each outgoing energy
        group, expanding the angular dependence in Legendre polynomials.

        Parameters
        ----------
        Eouts : numpy.ndarray of float
            Outgoing energy group boundaries in eV
        order : int
            Legendre expansion order
        mus_grid : numpy.ndarray of float
            Cosines at which continuous angular distributions are evaluated
        wgts : numpy.ndarray of float
            Quadrature weights mapping values at mus_grid to Legendre moments,
            indexed by [point, order]

        Returns
        -------
        numpy.ndarray of float
            Moments indexed by [outgoing group, Legendre order]

        """

        cdef int g, eo, l, p
        cdef size_t i, k
        cdef double Eout_hi, Eout_lo, dE, Eout, value, f
        cdef np.ndarray[np.double_t, ndim=2] integral
        cdef np.ndarray[np.double_t, ndim=1] grid

        integral = np.zeros((Eouts.shape[0] - 1, order + 1))
        grid = np.empty(integral.shape[1])

        for g in range(Eouts.shape[0] - 1):
            Eout_lo = Eouts[g]
            Eout_hi = Eouts[g + 1]

            # Skip groups below the possible outgoing energies
            if Eout_hi < self.Eout_min:
                continue
            # If our group is above the max energy then we are all done
            if Eout_lo > self.Eout_max:
                break

            Eout_lo = max(self.Eout_min, Eout_lo)
            Eout_hi = min(self.Eout_max, Eout_hi)

            dE = (Eout_hi - Eout_lo) / (_N_EOUT_DOUBLE - 1.)

            for eo in range(_N_EOUT):
                Eout = Eout_lo + ((<double>eo) * dE)
                i = self.nearest_adist(Eout, &f)

                for l in range(grid.shape[0]):
                    grid[l] = 0.
                if self.adists_type[i] == _ADIST_TYPE_DISCRETE:
                    # The moments of discrete cosines are sums over the
                    # points: sum_k p_k P_l(mu_k)
                    for k in range(<size_t>self.adists_dim[i]):
                        for l in range(grid.shape[0]):
                            grid[l] += self.adists_p[i, k] * \
                                eval_legendre(l, self.adists_x[i, k])
                else:
                    for p in range(mus_grid.shape[0]):
                        value = self.adist_eval(i, mus_grid[p])
                        for l in range(grid.shape[0]):
                            grid[l] += value * wgts[p, l]

                for l in range(integral.shape[1]):
                    integral[g, l] += _SIMPSON_WEIGHTS[eo] * f * grid[l]
            for l in range(integral.shape[1]):
                integral[g, l] *= dE

        return integral

    cpdef integrate_lab_histogram(self, double[::1] Eouts, double[::1] mus):
        """Integrate this lab-frame distribution over each outgoing energy
        group and each lab-frame cosine bin.

        Parameters
        ----------
        Eouts : numpy.ndarray of float
            Outgoing energy group boundaries in eV
        mus : numpy.ndarray of float
            Cosine bin boundaries

        Returns
        -------
        numpy.ndarray of float
            Integrals indexed by [outgoing group, cosine bin]

        """

        cdef int g, eo, l, p
        cdef size_t i, k
        cdef double Eout_hi, Eout_lo, dE, Eout, dmu, u, value, f, mu_k
        cdef np.ndarray[np.double_t, ndim=2] integral
        cdef np.ndarray[np.double_t, ndim=1] grid

        integral = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))
        grid = np.empty(integral.shape[1])

        for g in range(Eouts.shape[0] - 1):
            Eout_lo = Eouts[g]
            Eout_hi = Eouts[g + 1]

            # Skip groups below the possible outgoing energies
            if Eout_hi < self.Eout_min:
                continue
            # If our group is above the max energy then we are all done
            if Eout_lo > self.Eout_max:
                break

            Eout_lo = max(self.Eout_min, Eout_lo)
            Eout_hi = min(self.Eout_max, Eout_hi)

            dE = (Eout_hi - Eout_lo) / (_N_EOUT_DOUBLE - 1.)

            for eo in range(_N_EOUT):
                Eout = Eout_lo + ((<double>eo) * dE)
                i = self.nearest_adist(Eout, &f)

                if self.adists_type[i] == _ADIST_TYPE_DISCRETE:
                    # Put each discrete cosine's probability in its bin; a
                    # cosine on the upper boundary goes in the last bin
                    for l in range(grid.shape[0]):
                        grid[l] = 0.
                    for k in range(<size_t>self.adists_dim[i]):
                        mu_k = self.adists_x[i, k]
                        if mu_k < mus[0] or mu_k > mus[mus.shape[0] - 1]:
                            continue
                        l = min(<int>bisect(mus, mu_k) - 1,
                                <int>grid.shape[0] - 1)
                        grid[l] += self.adists_p[i, k]
                else:
                    for l in range(mus.shape[0] - 1):
                        value = 0.
                        dmu = mus[l + 1] - mus[l]
                        for p in range(_N_QUAD):
                            u = _POINTS[p] * dmu + mus[l]
                            value += _WEIGHTS[p] * self.adist_eval(i, u)
                        grid[l] = value * dmu

                for l in range(integral.shape[1]):
                    integral[g, l] += _SIMPSON_WEIGHTS[eo] * f * grid[l]
            for l in range(integral.shape[1]):
                integral[g, l] *= dE

        return integral
