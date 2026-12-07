"""Interpolation of openmc.data and openmc.stats distributions in incoming
energy.

Secondary distributions are tabulated at a set of incoming energies. Before
integrating at an arbitrary incoming energy, NDPP builds the distribution at
that energy from the two bounding tables, using unit-base interpolation
(scaling each table's outgoing domain to [0, 1]) unless noted otherwise.

"""

from numbers import Real

import numpy as np

import openmc.checkvalue as cv
import openmc.data
import openmc.stats

from .distributions import pdf, energy_domain, tabulate_energy_distribution


# Linearization tolerance for EnergyDistribution objects
_LIN_TOL = 0.00001


# Unit-base points closer than this are the same point up to round-off
_UNIT_BASE_TOLERANCE = 1e-12


def _merge_close(ub_x):
    """Merge sorted unit-base points that differ only by round-off.

    Mapping two grids to [0, 1] can turn a shared endpoint into two values
    a few ulps apart (e.g., 1.0 and 0.9999999999999999). Mapped back to
    outgoing energy they become the same float, leaving an interval of zero
    width. Of each cluster of close points, the last is kept so that 1 stays
    the last point.

    Parameters
    ----------
    ub_x : numpy.ndarray
        Sorted, unique unit-base points

    Returns
    -------
    numpy.ndarray
        `ub_x` without the points that are within round-off of the next one

    """
    keep = np.append(np.diff(ub_x) > _UNIT_BASE_TOLERANCE, True)
    return ub_x[keep]


def interpolate_kalbach(this, Ein):
    """Interpolate a Kalbach-Mann distribution to an incoming energy.

    Parameters
    ----------
    this : openmc.data.KalbachMann
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.stats.Univariate
        Outgoing energy distribution
    openmc.data.Tabulated1D
        Precompound factor versus outgoing energy
    openmc.data.Tabulated1D
        Angular distribution slope versus outgoing energy

    """
    if Ein >= this.energy[-1]:
        i = len(this.energy) - 2
    elif Ein <= this.energy[0]:
        i = 0
    else:
        i = np.searchsorted(this.energy, Ein) - 1

    edist = \
        interpolate_function(this.energy_out[i], this.energy_out[i + 1],
                             Ein, this.energy[i], this.energy[i + 1],
                             interp_type='unit-base')
    precompound = \
        interpolate_function(this.precompound[i],
                             this.precompound[i + 1], Ein,
                             this.energy[i], this.energy[i + 1],
                             interp_type='unit-base')
    slope = \
        interpolate_function(this.slope[i], this.slope[i + 1],
                             Ein, this.energy[i], this.energy[i + 1],
                             interp_type='unit-base')

    return edist, precompound, slope


def interpolate_uncorr(this, Ein):
    """Interpolate an uncorrelated angle-energy distribution to an incoming
    energy.

    Parameters
    ----------
    this : openmc.data.UncorrelatedAngleEnergy
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.stats.Univariate
        Outgoing energy distribution
    openmc.stats.Univariate
        Angular distribution (isotropic if the data has none)

    """
    edist = interpolate_distribution(this.energy, Ein)

    if this.angle:
        adist = interpolate_distribution(this._angle, Ein)
    else:
        adist = openmc.stats.Uniform(-1., 1.)

    return edist, adist


def interpolate_corr(this, Ein):
    """Interpolate a correlated angle-energy distribution to an incoming
    energy.

    The outgoing energy distribution is interpolated with unit-base
    interpolation. For each of its outgoing energies, the angular
    distribution is found at the corresponding unit-base position in the
    lower and upper incoming energy tables, then interpolated between them.

    Parameters
    ----------
    this : openmc.data.CorrelatedAngleEnergy
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.stats.Univariate
        Outgoing energy distribution
    list of openmc.stats.Univariate
        Angular distribution at each outgoing energy point of the outgoing
        energy distribution

    """
    if Ein >= this.energy[-1]:
        i = len(this.energy) - 2
    elif Ein <= this.energy[0]:
        i = 0
    else:
        i = np.searchsorted(this.energy, Ein) - 1
    edist = interpolate_function(this.energy_out[i],
                                 this.energy_out[i + 1], Ein,
                                 this.energy[i], this.energy[i + 1],
                                 'unit-base')

    domain_low = energy_domain(this.energy_out[i], Ein)
    domain_high = energy_domain(this.energy_out[i + 1], Ein)
    domain_interp = energy_domain(edist, Ein)
    dE_low = domain_low[1] - domain_low[0]
    dE_high = domain_high[1] - domain_high[0]
    dE_interp = domain_interp[1] - domain_interp[0]

    adists = []
    for eo, Eout in enumerate(edist.x):
        x = (Eout - domain_interp[0]) / dE_interp
        # Now find what the corresponding outgoing energy would be in
        # the low grid for its own value of x
        Eout_low = x * dE_low + domain_low[0]

        # Now find the angular distribution at this Eout on the low grid
        if Eout_low >= domain_low[1]:
            j = len(this.energy_out[i].x) - 2
        elif Eout_low <= domain_low[0]:
            j = 0
        else:
            j = np.searchsorted(this.energy_out[i].x, Eout_low) - 1

        adist_low = \
            interpolate_function(this.mu[i][j], this.mu[i][j + 1],
                                 Eout_low, this.energy_out[i].x[j],
                                 this.energy_out[i].x[j + 1], 'unit-base')

        # Do the same for the high point
        Eout_high = x * dE_high + domain_high[0]
        if Eout_high >= domain_high[1]:
            j = len(this.energy_out[i + 1].x) - 2
        elif Eout_high <= domain_high[0]:
            j = 0
        else:
            j = np.searchsorted(this.energy_out[i + 1].x, Eout_high) - 1
        adist_high = \
            interpolate_function(this.mu[i + 1][j],
                                 this.mu[i + 1][j + 1],
                                 Eout_high, this.energy_out[i + 1].x[j],
                                 this.energy_out[i + 1].x[j + 1],
                                 'unit-base')

        # We now have an angular distribution from the low and high
        # distributions, lets just interpolate between the two to find our
        # current Ein, Eout pair's angular distribution
        adist = interpolate_function(adist_low, adist_high, Ein,
                                     this.energy[i], this.energy[i + 1],
                                     'unit-base')
        adists.append(adist)

    return edist, adists


def interpolate_distribution(this, Ein):
    """Interpolate on an energy or angle distribution given the incoming energy

    Parameters
    ----------
    Ein : Real
        Incoming energy

    Returns
    -------
        openmc.data.EnergyDistribution, or openmc.data.AngleDistribution
        Interpolated distribution with interpolated data

    """

    cv.check_type('Ein', Ein, Real)
    cv.check_greater_than('Ein', Ein, 0, equality=True)

    if isinstance(this, openmc.data.AngleDistribution):
        return _interpolate_AngleDistribution(this, Ein)
    elif isinstance(this, openmc.data.ContinuousTabular):
        return _interpolate_ContinuousTabularDistribution(this, Ein)
    elif isinstance(this, openmc.data.ArbitraryTabulated):
        return _interpolate_ArbitraryTabulatedDistribution(this, Ein)
    elif isinstance(this, (openmc.data.Evaporation,
                           openmc.data.GeneralEvaporation,
                           openmc.data.MaxwellEnergy,
                           openmc.data.WattEnergy)):
        return tabulate_energy_distribution(this, Ein, tolerance=_LIN_TOL)
    else:
        raise ValueError("Invalid class provided: " + str(type(this)))


def interpolate_function(this, that, my_in, this_in, that_in, interp_type):
    """Interpolates a new object made up of this and that at a point my_in
    where this and that come from this_in and that_in, respectively.

    Parameters
    ----------
    this : {openmc.data.Function1D, or openmc.stats.Univariate}
        Bottom data point to interpolate to.
    that : {openmc.data.Function1D, or openmc.stats.Univariate}
        Other data point to interpolate to.
    my_in : float
        Value to interpolate to
    this_in : float
        Value of this on the interpolating grid
    that_in : float
        Value of that on the interpolating grid
    interp_type : {'unit-base', 'nearest', 'linear'}:
        Which type of interpolating to perform: either unit-base, nearest
        point, or linear interpolation.

    Returns
    -------
    {openmc.data.Function1D, or openmc.stats.Univariate}
        New object which resulted from the interpolation. The resultant type
        will be the same as the types of this and that, unless this and that
        are provided as openmc.stats.Uniform objects; these will be returned
        as openmc.stats.Tabular objects since inerpolation of a uniform grid
        requires representation with a non-uniform format.

    """

    cv.check_type('that', that, type(this))
    cv.check_type('my_in', my_in, Real)
    cv.check_type('this_in', this_in, Real)
    cv.check_type('that_in', that_in, Real)
    cv.check_value('interpolation type', interp_type,
                   ['unit-base', 'nearest', 'linear'])

    if isinstance(this, openmc.data.Tabulated1D):
        return _interpolate_Tabulated1D(this, that, my_in, this_in, that_in,
                                        interp_type)
    elif isinstance(this, openmc.data.Polynomial):
        return _interpolate_Polynomial(this, that, my_in, this_in, that_in,
                                       interp_type)
    elif isinstance(this, openmc.stats.Discrete):
        return _interpolate_Discrete(this, that, my_in, this_in, that_in,
                                     interp_type)
    elif isinstance(this, openmc.stats.Uniform):
        return _interpolate_Uniform(this, that, my_in, this_in, that_in,
                                    interp_type)
    elif isinstance(this, openmc.stats.Maxwell):
        return _interpolate_Maxwell(this, that, my_in, this_in, that_in,
                                    interp_type)
    elif isinstance(this, openmc.stats.Watt):
        return _interpolate_Watt(this, that, my_in, this_in, that_in,
                                 interp_type)
    elif isinstance(this, openmc.stats.Tabular):
        return _interpolate_Tabular(this, that, my_in, this_in, that_in,
                                    interp_type)
    elif isinstance(this, openmc.stats.Legendre):
        return _interpolate_Legendre(this, that, my_in, this_in, that_in,
                                     interp_type)
    elif isinstance(this, openmc.stats.Mixture):
        return _interpolate_Mixture(this, that, my_in, this_in, that_in,
                                    interp_type)
    elif this is None:
        # Then we have an isotropic distribution
        return openmc.stats.Tabular(np.array([-1., 1.]), np.array([.5, .5]),
                                    'histogram', ignore_negative=True)
    else:
        # In addition to unforeseen configurations, it is also possible
        # that this is a None, but that is not (or vice versa); this would also
        # put us here. If that shows up, address it.
        raise ValueError("Invalid class provided!", type(this))


def _interpolate_AngleDistribution(this, Ein):
    """Interpolate an angular distribution to an incoming energy.

    Parameters
    ----------
    this : openmc.data.AngleDistribution
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.stats.Univariate
        Distribution at Ein

    """
    if Ein >= this.energy[-1]:
        i = len(this.energy) - 2
    elif Ein <= this.energy[0]:
        i = 0
    else:
        i = np.searchsorted(this.energy, Ein) - 1

    return interpolate_function(this.mu[i], this.mu[i + 1], Ein,
                                this.energy[i], this.energy[i + 1],
                                interp_type='unit-base')


def _interpolate_ContinuousTabularDistribution(this, Ein):
    """Interpolate a tabular outgoing energy distribution to an incoming
    energy (the lower table is used for histogram interpolation).

    Parameters
    ----------
    this : openmc.data.ContinuousTabular
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.stats.Univariate
        Distribution at Ein

    """
    if Ein >= this.energy[-1]:
        i = len(this.energy) - 2
    elif Ein <= this.energy[0]:
        i = 0
    else:
        i = np.searchsorted(this.energy, Ein) - 1

    # Read number of interpolation regions and incoming energies
    if len(this.interpolation) == 1:
        histogram_interp = (this.interpolation[0] == 1)
    else:
        histogram_interp = False

    # If histogram interpolation, we will just be using the i-th bin
    if histogram_interp:
        # Then just take our current point
        return this.energy_out[i]
    else:
        return interpolate_function(this.energy_out[i],
                                    this.energy_out[i + 1], Ein,
                                    this.energy[i], this.energy[i + 1],
                                    interp_type='unit-base')


def _interpolate_ArbitraryTabulatedDistribution(this, Ein):
    """Interpolate an arbitrary tabulated energy distribution to an incoming
    energy.

    Parameters
    ----------
    this : openmc.data.ArbitraryTabulated
        Distribution to interpolate
    Ein : float
        Incoming energy in eV

    Returns
    -------
    openmc.data.Tabulated1D
        Distribution at Ein

    """
    if Ein >= this.energy[-1]:
        i = len(this.energy) - 2
    elif Ein <= this.energy[0]:
        i = 0
    else:
        i = np.searchsorted(this.energy, Ein) - 1

    new = interpolate_function(this.pdf[i], this.pdf[i + 1], Ein,
                               this.energy[i], this.energy[i + 1],
                               interp_type='unit-base')

    return new


def _interpolate_Tabulated1D(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two tabulated functions.

    Parameters
    ----------
    this : openmc.data.Tabulated1D
        Distribution at the lower tabulated point
    that : openmc.data.Tabulated1D
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.data.Tabulated1D
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            x, y = this.x, this.y
        else:
            x, y = that.x, that.y
    elif interp_type == 'linear':
        f = (my_in - this_in) / (that_in - this_in)
        if np.array_equal(this.x, that.x):
            x = this.x
            y = (1. - f) * this.y + f * that.y

        else:
            x = np.union1d(this.x, that.x)
            y = (1. - f) * this(x) + f * that(x)
    elif interp_type == 'unit-base':
        # The first step is to convert this and that to a 'unit-base',
        # that is, an x,y grid whose domain is [0,1] instead of its current
        # domain.
        # First, get a common x grid structure between this and that
        this_dx = this.x[-1] - this.x[0]
        if this_dx > 0.:
            inv_dx = 1. / this_dx
        else:
            inv_dx = 0.
        ub_this_x = inv_dx * (this.x - this.x[0])

        that_dx = that.x[-1] - that.x[0]
        if that_dx > 0.:
            inv_dx = 1. / that_dx
        else:
            inv_dx = 0.
        ub_that_x = inv_dx * (that.x - that.x[0])

        ub_x = _merge_close(np.union1d(ub_this_x, ub_that_x))
        ub_x_this = this.x[0] + ub_x * this_dx
        ub_x_that = that.x[0] + ub_x * that_dx

        # Get our interpolant
        f = (my_in - this_in) / (that_in - this_in)
        y = (1. - f) * this(ub_x_this) + f * that(ub_x_that)

        # Now get a new energy grid
        x = (1. - f) * ub_x_this + f * ub_x_that

    # Assume we can use breakpoints and interpolation from this
    new = openmc.data.Tabulated1D(x, y, this.breakpoints, this.interpolation)
    return new


def _interpolate_Polynomial(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two polynomials.

    Parameters
    ----------
    this : openmc.data.Polynomial
        Distribution at the lower tabulated point
    that : openmc.data.Polynomial
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.data.Polynomial
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return this
        else:
            return that
    elif interp_type == 'unit-base':
        # The first step is to convert this and that to a 'unit-base',
        # that is, an x,y grid whose domain is [0,1] instead of its current
        # domain.

        # With polynomials this is easy
        ub_this = this.convert(domain=[0, 1])
        ub_that = that.convert(domain=[0, 1])

        # Get our interpolant
        f = (my_in - this_in) / (that_in - this_in)
        ub = np.polynomial.polynomial.polyadd((1. - f) * ub_this, f * ub_that)
        x_lo = ((1. - f) * this.domain[0] + f * that.domain[0])
        x_hi = ((1. - f) * this.domain[1] + (this.domain[1] - this.domain[0]) +
                f * that.domain[1] + (that.domain[1] - that.domain[0]))
        new = ub.convert(domain=[x_lo, x_hi])

        return new


def _interpolate_Discrete(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two discrete distributions.

    A discrete distribution cannot be interpolated point-by-point the way a
    density can. Instead, consistent with how OpenMC samples these
    distributions (choosing the lower or upper table with probability
    1 - f or f), the result is the probability-weighted mixture of the two
    tables, with the interpolation factor f limited to [0, 1].

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return openmc.stats.Discrete(this.x, this.p)
        return openmc.stats.Discrete(that.x, that.p)

    if that_in != this_in:
        f = (my_in - this_in) / (that_in - this_in)
    else:
        f = 0.
    f = min(max(f, 0.), 1.)

    # Combine the points of both tables, merging coincident points
    x = np.concatenate((this.x, that.x))
    p = np.concatenate(((1. - f) * np.asarray(this.p),
                        f * np.asarray(that.p)))
    x, inverse = np.unique(x, return_inverse=True)
    p = np.bincount(inverse, weights=p)

    # Normalize
    total = np.sum(p)
    if total > 0.:
        p = p / total

    return openmc.stats.Discrete(x, p)


def _interpolate_Uniform(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two uniform distributions; the result is tabular
    since the bounds can change.

    Parameters
    ----------
    this : openmc.stats.Uniform
        Distribution at the lower tabulated point
    that : openmc.stats.Uniform
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Tabular
        Interpolated distribution

    """

    tab_this = _uniform_to_tabular(this)
    tab_that = _uniform_to_tabular(that)

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            new = tab_this
        else:
            new = tab_that
    else:
        new = _interpolate_Tabular(tab_this, tab_that, my_in, this_in,
                                   that_in, interp_type)

    return new


def _interpolate_Maxwell(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two Maxwell distributions by interpolating the
    temperature.

    Parameters
    ----------
    this : openmc.stats.Maxwell
        Distribution at the lower tabulated point
    that : openmc.stats.Maxwell
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Maxwell
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return this
        else:
            return that
    elif interp_type in ['unit-base', 'linear']:
        # Interpolating a Maxwell is simply a matter of interpolating on
        # theta
        # Get our interpolant
        f = (my_in - this_in) / (that_in - this_in)
        theta = (1. - f) * this.theta + f * that.theta
        new = openmc.stats.Maxwell(theta)
        return new


def _interpolate_Watt(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two Watt distributions by interpolating their
    parameters.

    Parameters
    ----------
    this : openmc.stats.Watt
        Distribution at the lower tabulated point
    that : openmc.stats.Watt
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Watt
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return this
        else:
            return that
    elif interp_type in ['unit-base', 'linear']:
        # Interpolating a Watt is simply a matter of interpolating on
        # a and b
        # Get our interpolant
        f = (my_in - this_in) / (that_in - this_in)
        a = (1. - f) * this.a + f * that.a
        b = (1. - f) * this.b + f * that.b
        new = openmc.stats.Watt(a, b)
        return new


def _interpolate_Tabular(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two tabular distributions; the result is
    renormalized.

    Parameters
    ----------
    this : openmc.stats.Tabular
        Distribution at the lower tabulated point
    that : openmc.stats.Tabular
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Tabular
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            x, p = this.x, this.p
        else:
            x, p = that.x, that.p

    elif interp_type == 'linear':
        f = (my_in - this_in) / (that_in - this_in)
        if np.array_equal(this.x, that.x):
            x = this.x
            p = (1. - f) * this.p + f * that.p

        else:
            x = np.union1d(this.x, that.x)
            p = (1. - f) * pdf(this, x) + f * pdf(that, x)

    elif interp_type == 'unit-base':
        # The first step is to convert this and that to a 'unit-base',
        # that is, an x grid whose domain is [0,1] instead of its current
        # domain.
        # First, get a common x grid structure between this and that
        this_dx = this.x[-1] - this.x[0]
        if this_dx > 0.:
            inv_dx = 1. / this_dx
        else:
            inv_dx = 0.
        ub_this_x = inv_dx * (this.x - this.x[0])

        that_dx = that.x[-1] - that.x[0]
        if that_dx > 0.:
            inv_dx = 1. / that_dx
        else:
            inv_dx = 0.
        ub_that_x = inv_dx * (that.x - that.x[0])

        ub_x = _merge_close(np.union1d(ub_this_x, ub_that_x))
        ub_x_this = this.x[0] + ub_x * this_dx
        ub_x_that = that.x[0] + ub_x * that_dx

        # Get our interpolant
        if that_in - this_in > 0.:
            f = (my_in - this_in) / (that_in - this_in)
        else:
            f = 0.

        p = (1. - f) * pdf(this, ub_x_this) + f * pdf(that, ub_x_that)

        # Now get a new x grid
        x = (1. - f) * ub_x_this + f * ub_x_that

    # Make sure any negative values of p from f.p. error are set to 0.
    p[p < 0] = 0.

    # Make sure that p is normalized still
    if this.interpolation == 'histogram':
        area = np.sum(np.diff(x) * p[:-1])
    else:
        area = np.trapezoid(p, x)
    if area > 0.:
        p = np.divide(p, area)
    new = openmc.stats.Tabular(x, p, this.interpolation,
                               ignore_negative=True)

    return new


def _interpolate_Legendre(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two Legendre expansions by interpolating their
    coefficients.

    Parameters
    ----------
    this : openmc.stats.Legendre
        Distribution at the lower tabulated point
    that : openmc.stats.Legendre
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Legendre
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return this
        else:
            return that
    elif interp_type in ['linear', 'unit-base']:
        # Find the interpolant
        f = (my_in - this_in) / (that_in - this_in)
        n = max(len(this.coefficients), len(that.coefficients))
        coeffs = np.zeros(n)
        coeffs[:len(this.coefficients)] += (1. - f) * this.coefficients
        coeffs[:len(that.coefficients)] += f * that.coefficients
        return openmc.stats.Legendre(coeffs)


def _interpolate_Mixture(this, that, my_in, this_in, that_in, interp_type):
    """Interpolate between two mixtures with the same number of
    distributions, component by component.

    Parameters
    ----------
    this : openmc.stats.Mixture
        Distribution at the lower tabulated point
    that : openmc.stats.Mixture
        Distribution at the upper tabulated point
    my_in : float
        Value to interpolate to
    this_in : float
        Tabulated value corresponding to `this`
    that_in : float
        Tabulated value corresponding to `that`
    interp_type : {'unit-base', 'nearest', 'linear'}
        Interpolation scheme

    Returns
    -------
    openmc.stats.Mixture
        Interpolated distribution

    """

    if interp_type == 'nearest':
        if np.abs(my_in - this_in) <= np.abs(my_in - that_in):
            return this
        else:
            return that
    elif interp_type in ['unit-base', 'linear']:
        # Find the interpolant
        f = (my_in - this_in) / (that_in - this_in)
        if len(this.probability) == len(that.probability):
            prob = np.zeros_like(this.probability)
            dist = [None] * len(this.probability)
            for i in range(len(this.probability)):
                prob[i] = (1. - f) * this.probability[i] + \
                    f * that.probability[i]
                dist[i] = interpolate_function(
                    this.distribution[i], that.distribution[i], my_in,
                    this_in, that_in, interp_type)
            new = openmc.stats.Mixture(prob, dist)
            return new
        else:
            raise ValueError("Can not interpolate on openmc.stats.Mixture "
                             "objects with different number of "
                             "distributions")


def _uniform_to_tabular(this):
    """Represent a uniform distribution as a histogram tabular distribution.

    Parameters
    ----------
    this : openmc.stats.Uniform
        Distribution to convert

    Returns
    -------
    openmc.stats.Tabular

    """
    prob = 1. / (this.b - this.a)
    t = openmc.stats.Tabular(np.array([this.a, this.b]),
                             np.array([prob, prob]), 'histogram')
    return t
