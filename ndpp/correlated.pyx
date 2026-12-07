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

    cdef double edist_integral(self, size_t j, double a, double b):
        """Integrate the outgoing energy PDF over [a, b], which lies within
        tabulated interval j (between edist_x[j] and edist_x[j + 1]).

        Histogram and linear-linear data are integrated exactly; the
        logarithmic laws, which are smooth on the interval, use Gauss-Legendre
        quadrature.
        """
        cdef double xi = self.edist_x[j]
        cdef double xi1 = self.edist_x[j + 1]
        cdef double pi = self.edist_p[j]
        cdef double pi1 = self.edist_p[j + 1]
        cdef double h = b - a
        cdef double value
        cdef int q

        if self.edist_interpolation == HISTOGRAM:
            return pi * h
        elif self.edist_interpolation == LINLIN:
            # Trapezoid rule on the linear segment is exact
            return 0.5 * h * (pi + (a - xi) / (xi1 - xi) * (pi1 - pi) +
                              pi + (b - xi) / (xi1 - xi) * (pi1 - pi))
        value = 0.
        for q in range(_N_QUAD):
            value += _WEIGHTS[q] * fast_tabulated1d_eval(
                a + _POINTS[q] * h, xi, xi1, pi, pi1,
                self.edist_interpolation)
        return value * h

    cdef void integrate_pieces(self, double[::1] Eouts,
                               double[:, ::1] adist_values,
                               double[:, ::1] integral):
        """Integrate the outgoing energy PDF times each angular
        distribution's values over each outgoing group.

        OpenMC uses the angular distribution of the tabulated outgoing energy
        nearest to the sampled one (see :meth:`nearest_adist`), so on each
        tabulated interval the angular distribution is that of its lower
        point up to the interval's midpoint and of its upper point above it.
        Integrating piece by piece over these sub-intervals is therefore
        exact for histogram and linear-linear outgoing energy data, however
        finely the data is tabulated within a group (a fixed-point rule over
        the whole group was not: for thermal S(a,b) tables with hundreds of
        outgoing energies, it gave mean cosines off by 0.1 at 1e-4 eV).

        Parameters
        ----------
        Eouts : numpy.ndarray of float
            Outgoing energy group boundaries in eV
        adist_values : numpy.ndarray of float
            Quantity to integrate for each angular distribution (Legendre
            moments or cosine bin probabilities), indexed by
            [distribution, moment or bin]
        integral : numpy.ndarray of float
            Result, indexed by [outgoing group, moment or bin]; added to

        """
        cdef size_t n = self.edist_x.shape[0]
        cdef size_t j, m
        cdef int g
        cdef double lo, hi, a, b, mid, w

        for g in range(Eouts.shape[0] - 1):
            lo = max(Eouts[g], self.Eout_min)
            hi = min(Eouts[g + 1], self.Eout_max)
            if hi <= lo:
                continue

            # First tabulated interval that overlaps the group
            j = bisect(self.edist_x, lo, lo=0, hi=n)
            j = j - 1 if j > 0 else 0
            while j < n - 1 and self.edist_x[j] < hi:
                a = max(self.edist_x[j], lo)
                b = min(self.edist_x[j + 1], hi)
                if b > a:
                    mid = 0.5 * (self.edist_x[j] + self.edist_x[j + 1])
                    # Lower half: angular distribution of point j
                    if a < mid:
                        w = self.edist_integral(j, a, min(b, mid))
                        for m in range(<size_t>integral.shape[1]):
                            integral[g, m] += w * adist_values[j, m]
                    # Upper half: angular distribution of point j + 1
                    if b > mid:
                        w = self.edist_integral(j, max(a, mid), b)
                        for m in range(<size_t>integral.shape[1]):
                            integral[g, m] += w * adist_values[j + 1, m]
                j += 1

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

        cdef size_t i, k
        cdef int l, p
        cdef double value
        cdef size_t n_adists = self.adists_type.shape[0]
        cdef np.ndarray[np.double_t, ndim=2] integral
        cdef np.ndarray[np.double_t, ndim=2] moments

        integral = np.zeros((Eouts.shape[0] - 1, order + 1))

        # Legendre moments of each angular distribution
        moments = np.zeros((n_adists, order + 1))
        for i in range(n_adists):
            if self.adists_type[i] == _ADIST_TYPE_DISCRETE:
                # The moments of discrete cosines are sums over the points:
                # sum_k p_k P_l(mu_k)
                for k in range(<size_t>self.adists_dim[i]):
                    for l in range(order + 1):
                        moments[i, l] += self.adists_p[i, k] * \
                            eval_legendre(l, self.adists_x[i, k])
            else:
                for p in range(mus_grid.shape[0]):
                    value = self.adist_eval(i, mus_grid[p])
                    for l in range(order + 1):
                        moments[i, l] += value * wgts[p, l]

        self.integrate_pieces(Eouts, moments, integral)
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

        cdef size_t i, k
        cdef int l, p
        cdef double dmu, u, value, mu_k
        cdef size_t n_adists = self.adists_type.shape[0]
        cdef int n_bins = mus.shape[0] - 1
        cdef np.ndarray[np.double_t, ndim=2] integral
        cdef np.ndarray[np.double_t, ndim=2] bins

        integral = np.zeros((Eouts.shape[0] - 1, n_bins))

        # Probability of each cosine bin for each angular distribution
        bins = np.zeros((n_adists, n_bins))
        for i in range(n_adists):
            if self.adists_type[i] == _ADIST_TYPE_DISCRETE:
                # Put each discrete cosine's probability in its bin; a cosine
                # on the upper boundary goes in the last bin
                for k in range(<size_t>self.adists_dim[i]):
                    mu_k = self.adists_x[i, k]
                    if mu_k < mus[0] or mu_k > mus[n_bins]:
                        continue
                    l = min(<int>bisect(mus, mu_k) - 1, n_bins - 1)
                    bins[i, l] += self.adists_p[i, k]
            else:
                for l in range(n_bins):
                    value = 0.
                    dmu = mus[l + 1] - mus[l]
                    for p in range(_N_QUAD):
                        u = _POINTS[p] * dmu + mus[l]
                        value += _WEIGHTS[p] * self.adist_eval(i, u)
                    bins[i, l] = value * dmu

        self.integrate_pieces(Eouts, bins, integral)
        return integral
