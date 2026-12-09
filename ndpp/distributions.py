"""Helpers that put openmc.stats distributions in the forms the C++ core
needs.

The distribution classes themselves come from OpenMC; this module only adds
what NDPP needs on top of them and that OpenMC does not provide:

* pointwise PDF evaluation of a :class:`openmc.stats.Tabular` for every ENDF
  interpolation law (OpenMC's ``Tabular.evaluate`` handles only histogram and
  linear-linear), and of :class:`openmc.stats.Discrete`,
  :class:`openmc.stats.Uniform` and :class:`openmc.stats.Legendre`;
* conversion of any supported angular distribution (such as a Legendre
  expansion) to a tabular form whose arrays can be handed to the C++ core;
* the ENDF interpolation codes of the openmc.stats interpolation laws.

"""


import numpy as np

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
