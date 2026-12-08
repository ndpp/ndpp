#cython: cdivision=True
#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: initializedcheck=False

r"""Kalbach-Mann correlated energy-angle distributions (ENDF law 44).

At an incoming energy, the distribution is

.. math::

    f(E', \mu) = f(E') \frac{a}{2 \sinh a}
    \left[\cosh(a \mu) + r \sinh(a \mu)\right]

where :math:`f(E')` is the outgoing energy PDF, :math:`r` the precompound
fraction, and :math:`a` the angular slope, both tabulated in outgoing energy.
Kalbach-Mann data is given in the center-of-mass frame and is integrated by
the routines of :class:`ndpp.energyangledist.EnergyAngle_Cython`.

"""

from .distributions import interpolation_code


cdef class KM(EnergyAngle_Cython):
    """Kalbach-Mann distribution at a single incoming energy.

    Parameters
    ----------
    slope : openmc.data.Tabulated1D
        Angular slope parameter, :math:`a`, as a function of outgoing energy
    precompound : openmc.data.Tabulated1D
        Precompound fraction, :math:`r`, as a function of outgoing energy;
        it shares the outgoing energy grid of `slope`
    edist : openmc.stats.Tabular
        Outgoing energy distribution

    """

    def __init__(self, slope, precompound, edist):
        # Set our slope, precompound, and edist data

        self.slope_x = slope.x
        self.slope_y = slope.y
        self.slope_breakpoints = slope.breakpoints
        self.slope_interpolation = slope.interpolation

        # The KM slope and precompound have the same x grid, breakpoints, and
        # interpolation rules, so we dont need to store again
        self.precompound_y = precompound.y

        self.edist_x = edist.x
        self.edist_p = edist.p
        self.edist_interpolation = interpolation_code(edist.interpolation)

        # Set the Eout min and max attributes
        self.Eout_min = self.edist_x[0]
        self.Eout_max = self.edist_x[self.edist_x.shape[0] - 1]

    def __call__(self, double mu, double Eout):
        return self.eval(mu, Eout)

    cdef double eval(self, double mu, double Eout):
        # Compute f(Eout) * g(mu, Eout) for the KM distribution

        cdef double a, r, f_Eout
        cdef int interp_type
        cdef size_t idx
        a = tabulated1d_eval_w_search_params(self.slope_x, self.slope_y,
                                             self.slope_x.shape[0] - 1,
                                             self.slope_breakpoints,
                                             self.slope_interpolation, Eout,
                                             &idx, &interp_type)

        if a == 0.:
            return 0.
        else:
            # The precompound factor is tabulated on the slope's grid, so
            # reuse the interval found above. At the top point (idx is the
            # last index) or on a zero-width interval there is nothing to
            # interpolate between: take the tabulated value.
            if (idx + 1 >= <size_t>self.slope_x.shape[0] or
                    self.slope_x[idx + 1] <= self.slope_x[idx]):
                r = self.precompound_y[idx]
            else:
                r = fast_tabulated1d_eval(Eout, self.slope_x[idx],
                                          self.slope_x[idx + 1],
                                          self.precompound_y[idx],
                                          self.precompound_y[idx + 1],
                                          interp_type)

            f_Eout = tabular_eval(self.edist_x, self.edist_p,
                                  self.edist_x.shape[0] - 1,
                                  self.edist_interpolation, Eout)
            return f_Eout * 0.5 * a / sinh(a) * (cosh(a * mu) +
                                                 r * sinh(a * mu))
