#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: initializedcheck=False

r"""Two-body scattering from a target at rest.

Elastic and discrete-level inelastic scattering determine the outgoing energy
from the center-of-mass cosine :math:`w`, so only the angular distribution is
integrated. With :math:`R = A \sqrt{1 + Q (A + 1) / (A E_{in})}`, the lab
cosine is

.. math::

    \mu = \frac{1 + R w}{\sqrt{1 + R^2 + 2 R w}}

and the integrals over each outgoing group are taken over the range of
:math:`w` that maps into the group.

"""

import numpy as np

from .distributions import as_angular_tabular, interpolation_code

cdef double to_lab(double R, double w):
    return (1. + R * w) / sqrt(1. + R * R + 2. * R * w)


cdef double to_lab_R_is_1(double R, double w):
    cdef double u
    # There is a divide by zero at w = -1, so lets avoid that
    if w == - 1.:
        u = -1.
    else:
        u = (1. + R * w) / sqrt(1. + R * R + 2. * R * w)
    return u


cdef double to_lab_R_lt_1(double R, double w):
    cdef double u, f
    if w < -R:
        # Avoid non-physical results for w=[-1, -R]
        # Do this by assuming a linear shape to u(w)
        # within [-1, -R)
        u = sqrt(1. - R * R)
        f = (w + 1.) / (-R - 1.)
        u = f * (u + 1.) - 1.
    else:
        u = (1. + R * w) / sqrt(1. + R * R + 2. * R * w)

    return u


cdef class TwoBody_TAR:
    """ Class to contain the data and methods for a Target-at-Rest Two-Body
    distribution.
    """

    def __init__(self, adist, Ein, awr, q_value):
        adist = as_angular_tabular(adist)
        self.adist_x = np.ascontiguousarray(adist.x, dtype=float)
        self.adist_p = np.ascontiguousarray(adist.p, dtype=float)
        self.adist_interp = interpolation_code(adist.interpolation)
        self.R = awr * sqrt((1. + q_value * (awr + 1.) / (awr * Ein)))
        self.awr = awr
        self.q_value = q_value

        if self.R > 1.:
            self.to_lab = to_lab
        elif self.R < 1.:
            self.to_lab = to_lab_R_lt_1
        else:
            self.to_lab = to_lab_R_is_1

    cdef double adist_eval(self, double w):
        return tabular_eval(self.adist_x, self.adist_p,
                            self.adist_x.shape[0] - 1, self.adist_interp, w)

    cdef double eval(self, double w, int l):
        return eval_legendre(l, self.to_lab(self.R, w)) * self.adist_eval(w)

    cpdef integrate_cm_legendre(self, double Ein, double[::1] Eouts,
                                int order):
        """This function performs the group-wise integration of a two-body
        kinematic event assuming the target atom is at rest. This function is
        specific to the case of Legendre expansions
        """

        cdef double onep_awr2, Ein_1pR2, inv_2REin, wlo, whi
        cdef int g
        cdef double dmu, u
        cdef int l, p
        cdef np.ndarray[np.double_t, ndim=2] integral

        integral = np.zeros((Eouts.shape[0] - 1, order + 1))

        # Calculate the reduced mass and other shorthand parameters
        Ein_1pR2 = Ein * (1. + self.R * self.R)
        onep_awr2 = (1. + self.awr) * (1. + self.awr)
        inv_2REin = 0.5 / (self.R * Ein)

        for g in range(Eouts.shape[0] - 1):
            wlo = (Eouts[g] * onep_awr2 - Ein_1pR2) * inv_2REin
            whi = (Eouts[g + 1] * onep_awr2 - Ein_1pR2) * inv_2REin

            # Adjust to make sure we are in the correct bounds while also
            # skipping the groups we dont need to consider because the
            # energies are too low, and exit if the energies are too
            # high (since we finished all groups)
            if wlo < -1.:
                wlo = -1.
            elif wlo > 1.:
                break
            if whi < -1.:
                continue
            elif whi > 1.:
                whi = 1.

            dmu = whi - wlo
            for l in range(integral.shape[1]):
                integral[g, l] = 0.
                for p in range(_N_QUAD):
                    u = _POINTS[p] * dmu + wlo
                    integral[g, l] += _WEIGHTS[p] * self.eval(u, l)
                integral[g, l] *= dmu

        return integral

    cpdef integrate_cm_histogram(self, double Ein, double[::1] Eouts,
                                 double[::1] mus):
        """This function performs the group-wise integration of a two-body
        kinematic event assuming the target atom is at rest. This function is
        specific to histogram integration.
        """

        cdef double onep_awr2, Ein_1pR2, inv_2REin, wlo, whi
        cdef int g
        cdef np.ndarray[np.double_t, ndim=2] integral

        integral = np.zeros((Eouts.shape[0] - 1, mus.shape[0] - 1))

        # Calculate the reduced mass and other shorthand parameters
        Ein_1pR2 = Ein * (1. + self.R * self.R)
        onep_awr2 = (1. + self.awr) * (1. + self.awr)
        inv_2REin = 0.5 / (self.R * Ein)

        for g in range(Eouts.shape[0] - 1):
            wlo = (Eouts[g] * onep_awr2 - Ein_1pR2) * inv_2REin
            whi = (Eouts[g + 1] * onep_awr2 - Ein_1pR2) * inv_2REin

            # Adjust to make sure we are in the correct bounds
            if wlo < -1.:
                wlo = -1.
            elif wlo > 1.:
                wlo = 1.
            if whi < -1.:
                whi = -1.
            elif whi > 1.:
                whi = 1.

            # Skip the groups we dont need to consider because the
            # energies are too low, and exit if the energies are too
            # high (since we finished all groups)
            if wlo == whi:
                if wlo == -1.:
                    continue
                elif wlo == 1.:
                    break

            self.bin_cm_range(wlo, whi, mus, integral[g])

        return integral

    cdef void bin_cm_range(self, double wlo, double whi, double[::1] mus,
                           double[:] row):
        """Add the integral of the angular distribution over center-of-mass
        cosines in [wlo, whi] to the lab cosine bins defined by mus.

        The range is split wherever the lab cosine of the center-of-mass
        cosine crosses a bin boundary (found by scanning and bisection, since
        the mapping need not be monotonic), and each piece is integrated with
        Gauss-Legendre quadrature into the bin containing its lab cosines.
        """
        cdef int k, m, _it, p, b, n_scan = 64
        cdef double w0, w1, f0, f1, a, c, fa, mid, u, value, h
        cdef list points = [wlo, whi]
        if whi <= wlo:
            return
        for k in range(n_scan):
            w0 = wlo + (whi - wlo) * k / n_scan
            w1 = wlo + (whi - wlo) * (k + 1) / n_scan
            for m in range(1, mus.shape[0] - 1):
                f0 = self.to_lab(self.R, w0) - mus[m]
                f1 = self.to_lab(self.R, w1) - mus[m]
                if f0 == 0.:
                    points.append(w0)
                elif f0 * f1 < 0.:
                    a = w0
                    c = w1
                    fa = f0
                    for _it in range(60):
                        mid = 0.5 * (a + c)
                        if (self.to_lab(self.R, mid) - mus[m]) * fa > 0.:
                            a = mid
                        else:
                            c = mid
                    points.append(0.5 * (a + c))
        points.sort()
        for k in range(len(points) - 1):
            w0 = points[k]
            w1 = points[k + 1]
            h = w1 - w0
            if h <= 0.:
                continue
            u = self.to_lab(self.R, 0.5 * (w0 + w1))
            b = 0
            while b < mus.shape[0] - 2 and u >= mus[b + 1]:
                b += 1
            value = 0.
            for p in range(_N_QUAD):
                value += _WEIGHTS[p] * self.adist_eval(_POINTS[p] * h + w0)
            row[b] += value * h
