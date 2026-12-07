"""Helpers that evaluate openmc.data / openmc.stats distributions in the forms
NDPP's integration routines need.

The distribution classes themselves come from OpenMC; this module only adds
what NDPP needs on top of them and that OpenMC does not provide:

* pointwise PDF evaluation of a :class:`openmc.stats.Tabular` for every ENDF
  interpolation law (OpenMC's ``Tabular.evaluate`` handles only histogram and
  linear-linear), and of :class:`openmc.stats.Discrete`,
  :class:`openmc.stats.Uniform` and :class:`openmc.stats.Legendre`;
* the outgoing-energy domain and PDF of the analytic
  :class:`openmc.data.EnergyDistribution` forms at a given incoming energy;
* conversion of any supported angular distribution to a tabular form whose
  arrays can be handed to the compiled integration kernels.

"""

from numbers import Real

import numpy as np
from scipy.special import erf

import openmc.data
import openmc.stats

# Integer codes used by the compiled kernels for interpolation laws; these
# follow the ENDF convention
HISTOGRAM = 1
LINLIN = 2
LINLOG = 3
LOGLIN = 4
LOGLOG = 5

INTERPOLATION_CODES = {
    'histogram': HISTOGRAM,
    'linear-linear': LINLIN,
    'linear-log': LINLOG,
    'log-linear': LOGLIN,
    'log-log': LOGLOG,
}

# Number of points used to tabulate an angular distribution that has no
# native tabular form (e.g., a Legendre expansion)
_N_MU_TABULATE = 401

# Low energy point to use when a domain starts at zero and a logarithmic
# quantity would otherwise be evaluated there
_LOW_ENERGY = 1.e-5


def interpolation_code(interpolation):
    """Return the integer interpolation code for an openmc.stats string."""
    try:
        return INTERPOLATION_CODES[interpolation]
    except KeyError:
        raise ValueError(f"Unsupported interpolation '{interpolation}'")


def _tabular_pdf(dist, x):
    xs = np.asarray(dist.x, dtype=float)
    ps = np.asarray(dist.p, dtype=float)
    x = np.asarray(x, dtype=float)
    scalar = (x.ndim == 0)
    x = np.atleast_1d(x)
    result = np.zeros_like(x)

    inside = (x >= xs[0]) & (x <= xs[-1])
    if not np.any(inside):
        return result[0] if scalar else result

    xi = x[inside]
    if dist.interpolation == 'histogram':
        i = np.clip(np.searchsorted(xs, xi, side='right') - 1, 0,
                    len(xs) - 2)
        result[inside] = ps[i]
    else:
        i = np.clip(np.searchsorted(xs, xi, side='right') - 1, 0,
                    len(xs) - 2)
        x0, x1 = xs[i], xs[i + 1]
        p0, p1 = ps[i], ps[i + 1]
        with np.errstate(divide='ignore', invalid='ignore'):
            law = dist.interpolation
            if law == 'linear-linear':
                t = np.where(x1 > x0, (xi - x0) / (x1 - x0), 0.)
                y = p0 + t * (p1 - p0)
            elif law == 'linear-log':
                t = np.where(x1 > x0, np.log(xi / x0) / np.log(x1 / x0), 0.)
                y = p0 + t * (p1 - p0)
            elif law == 'log-linear':
                t = np.where(x1 > x0, (xi - x0) / (x1 - x0), 0.)
                y = p0 * np.exp(t * np.log(p1 / p0))
            elif law == 'log-log':
                t = np.where(x1 > x0, np.log(xi / x0) / np.log(x1 / x0), 0.)
                y = p0 * np.exp(t * np.log(p1 / p0))
            else:
                raise ValueError(f"Unsupported interpolation '{law}'")
        result[inside] = np.nan_to_num(y)

    return result[0] if scalar else result


def _discrete_pdf(dist, x):
    # A discrete distribution has no density; mirror the previous NDPP
    # behaviour of returning the point probability where x matches a point
    xs = np.asarray(dist.x, dtype=float)
    ps = np.asarray(dist.p, dtype=float)
    x = np.asarray(x, dtype=float)
    scalar = (x.ndim == 0)
    x = np.atleast_1d(x)
    i = np.clip(np.searchsorted(xs, x), 0, len(xs) - 1)
    result = np.where(np.isclose(xs[i], x, rtol=1.e-12, atol=0.), ps[i], 0.)
    return result[0] if scalar else result


def pdf(dist, x):
    """Evaluate the probability density of an openmc.stats distribution.

    Parameters
    ----------
    dist : openmc.stats.Univariate or openmc.data.Function1D
        Distribution to evaluate
    x : float or numpy.ndarray
        Location(s) at which to evaluate the density

    Returns
    -------
    float or numpy.ndarray
        Density at x

    """
    if isinstance(dist, openmc.stats.Tabular):
        return _tabular_pdf(dist, x)
    elif isinstance(dist, openmc.stats.Discrete):
        return _discrete_pdf(dist, x)
    elif isinstance(dist, openmc.stats.Legendre):
        # openmc.stats.Legendre evaluates its normalized series via __call__
        return dist(x)
    elif isinstance(dist, openmc.stats.Mixture):
        return sum(p * pdf(d, x) for p, d in
                   zip(dist.probability, dist.distribution))
    elif isinstance(dist, (openmc.stats.Uniform, openmc.stats.Maxwell,
                           openmc.stats.Watt)):
        return dist.evaluate(x)
    elif isinstance(dist, openmc.data.Function1D):
        return dist(x)
    else:
        raise TypeError(f"Cannot evaluate a {type(dist).__name__}")


def as_angular_tabular(adist):
    """Convert an angular distribution on [-1, 1] to openmc.stats.Tabular.

    The compiled kernels evaluate angular PDFs from (x, p, interpolation)
    arrays. Tabular distributions are passed through unchanged; uniform
    distributions become a two-point histogram and Legendre expansions are
    tabulated on an equally spaced grid.

    Parameters
    ----------
    adist : openmc.stats.Univariate or None
        Angular distribution; None denotes isotropic scattering

    Returns
    -------
    openmc.stats.Tabular

    """
    if adist is None:
        return openmc.stats.Tabular([-1., 1.], [0.5, 0.5], 'histogram')
    if isinstance(adist, openmc.stats.Tabular):
        return adist
    if isinstance(adist, openmc.stats.Uniform):
        p = 1. / (adist.b - adist.a)
        return openmc.stats.Tabular([adist.a, adist.b], [p, p], 'histogram')
    if isinstance(adist, (openmc.stats.Legendre, openmc.stats.Mixture)):
        mu = np.linspace(-1., 1., _N_MU_TABULATE)
        p = np.clip(pdf(adist, mu), 0., None)
        return openmc.stats.Tabular(mu, p, 'linear-linear',
                                    ignore_negative=True)
    raise NotImplementedError(
        f"Angular distributions of type {type(adist).__name__} are not "
        "supported")


def energy_domain(edist, Ein):
    """Return the (low, high) outgoing energy domain of an energy
    distribution at the incoming energy Ein.

    Works on the analytic openmc.data.EnergyDistribution forms (which carry a
    restriction energy, u) and on openmc.stats univariates.

    """
    if isinstance(edist, (openmc.data.MaxwellEnergy, openmc.data.Evaporation,
                          openmc.data.WattEnergy,
                          openmc.data.GeneralEvaporation)):
        return 0., max(Ein - edist.u, 0.)
    if isinstance(edist, (openmc.stats.Tabular, openmc.stats.Discrete)):
        return edist.x[0], edist.x[-1]
    if isinstance(edist, openmc.stats.Uniform):
        return edist.a, edist.b
    if isinstance(edist, (openmc.stats.Maxwell, openmc.stats.Watt)):
        return 0., np.inf
    raise TypeError(f"Cannot get the domain of a {type(edist).__name__}")


def energy_pdf(edist, Eout, Ein):
    """Evaluate the outgoing energy PDF of an analytic
    openmc.data.EnergyDistribution at Eout for an incoming energy Ein.

    Parameters
    ----------
    edist : openmc.data.MaxwellEnergy, openmc.data.Evaporation,
            openmc.data.WattEnergy or openmc.data.GeneralEvaporation
        Energy distribution
    Eout : float or numpy.ndarray
        Outgoing energy in eV
    Ein : float
        Incoming energy in eV

    Returns
    -------
    float or numpy.ndarray

    """
    Eout = np.asarray(Eout, dtype=float)
    lo, hi = energy_domain(edist, Ein)
    inside = (Eout > lo) & (Eout <= hi)

    if isinstance(edist, openmc.data.MaxwellEnergy):
        theta = edist.theta(Ein)
        x = (Ein - edist.u) / theta
        norm = theta**1.5 * (0.5 * np.sqrt(np.pi) * erf(np.sqrt(x)) -
                             np.sqrt(x) * np.exp(-x))
        value = np.sqrt(Eout) / norm * np.exp(-Eout / theta)
    elif isinstance(edist, openmc.data.Evaporation):
        theta = edist.theta(Ein)
        x = (Ein - edist.u) / theta
        norm = theta * theta * (1. - np.exp(-x) * (1. + x))
        value = Eout / norm * np.exp(-Eout / theta)
    elif isinstance(edist, openmc.data.WattEnergy):
        a = edist.a(Ein)
        b = edist.b(Ein)
        x = (Ein - edist.u) / a
        root_x = np.sqrt(x)
        ab_4 = 0.25 * a * b
        root_ab_4 = np.sqrt(ab_4)
        # ENDF-6 manual, File 5 LF=11: the first term carries a^(3/2)
        norm = 0.5 * a * np.sqrt(np.pi * a * b / 4.) * np.exp(ab_4) * \
            (erf(root_x - root_ab_4) + erf(root_x + root_ab_4)) - \
            a * np.exp(-x) * np.sinh(np.sqrt(b * (Ein - edist.u)))
        value = np.exp(-Eout / a) / norm * np.sinh(np.sqrt(b * Eout))
    elif isinstance(edist, openmc.data.GeneralEvaporation):
        # Not normalized here; callers re-normalize the tabulated result
        theta = edist.theta(Ein)
        value = edist.g(Eout / theta)
    else:
        raise TypeError(f"Cannot evaluate a {type(edist).__name__}")

    return np.where(inside, value, 0.)


def tabulate_energy_distribution(edist, Ein, tolerance=1.e-5):
    """Linearize an analytic energy distribution at Ein into an
    openmc.stats.Tabular, using openmc.data.linearize.

    The linearization starts from the endpoints of the outgoing energy
    domain (with a zero lower bound moved to a small positive energy), as the
    reference pyndpp implementation did.

    """
    lo, hi = energy_domain(edist, Ein)
    if lo == 0.:
        lo = _LOW_ENERGY
    if hi <= lo:
        return openmc.stats.Tabular([lo, lo * (1. + 1.e-8)], [0., 0.])
    x, p = openmc.data.linearize([lo, hi],
                                 lambda E: float(energy_pdf(edist, E, Ein)),
                                 tolerance=tolerance)
    return openmc.stats.Tabular(x, p, 'linear-linear', ignore_negative=True)


def integrate(dist, lo, hi):
    """Integrate the density of a tabular or discrete openmc.stats
    distribution over [lo, hi].

    Histogram and linear-linear laws are integrated exactly; the logarithmic
    laws use 8-point Gauss-Legendre quadrature on each tabulated interval.

    """
    if hi <= lo:
        return 0.
    if isinstance(dist, openmc.stats.Discrete):
        xs = np.asarray(dist.x)
        return float(np.sum(np.asarray(dist.p)[(xs >= lo) & (xs < hi)]))
    if not isinstance(dist, openmc.stats.Tabular):
        raise TypeError(f"Cannot integrate a {type(dist).__name__}")

    xs = np.asarray(dist.x, dtype=float)
    lo = max(lo, xs[0])
    hi = min(hi, xs[-1])
    if hi <= lo:
        return 0.

    # Interval edges clipped to [lo, hi]
    inner = xs[(xs > lo) & (xs < hi)]
    edges = np.concatenate(([lo], inner, [hi]))
    a, b = edges[:-1], edges[1:]

    if dist.interpolation in ('histogram', 'linear-linear'):
        if dist.interpolation == 'histogram':
            return float(np.sum(_tabular_pdf(dist, a) * (b - a)))
        return float(np.sum(0.5 * (_tabular_pdf(dist, a) +
                                   _tabular_pdf(dist, b)) * (b - a)))

    points, weights = np.polynomial.legendre.leggauss(8)
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    x = mid[:, None] + half[:, None] * points[None, :]
    return float(np.sum(half[:, None] * weights[None, :] *
                        _tabular_pdf(dist, x.ravel()).reshape(x.shape)))
