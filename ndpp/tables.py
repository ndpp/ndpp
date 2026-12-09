"""Energy-dependent distributions in the C++ core.

The classes of ``ndpp._core`` named ``*Table`` hold a secondary distribution
at all of its tabulated incoming energies and do the interpolation to an
incoming energy (``ndpp/core/tables.hpp``) as well as the integration, so
that no Python object is built per incoming energy. This module converts
openmc.data distributions to them and keeps the converted tables for reuse.

Data the C++ tables do not represent (for example outgoing energy
distributions with discrete lines) raises :class:`UnsupportedDataError`,
which names what is not supported.

"""

import weakref

import numpy as np

import openmc.data
import openmc.stats

from . import _core
from .distributions import as_angular_tabular, interpolation_code
from .thermal import IE_POINTS, IE_WEIGHTS


class UnsupportedDataError(NotImplementedError):
    """Nuclear data that NDPP cannot process, such as an outgoing energy
    distribution with discrete lines."""


# Converted tables, by id() of the openmc.data object (with the parameters of
# the conversion for two-body tables); a weak reference to the object guards
# against reuse of the id after it is deleted
_CACHE = {}


def tabular_set(dists):
    """Store tabular distributions end to end.

    Parameters
    ----------
    dists : Iterable of openmc.stats.Tabular
        Distributions to store

    Returns
    -------
    ndpp._core.TabularSet
        The distributions, in order

    """
    lengths = [len(d.x) for d in dists]
    offset = np.zeros(len(lengths) + 1, dtype=np.uint64)
    offset[1:] = np.cumsum(lengths)
    x = np.concatenate([np.asarray(d.x, dtype=np.float64) for d in dists])
    p = np.concatenate([np.asarray(d.p, dtype=np.float64) for d in dists])
    interp = np.array([interpolation_code(d.interpolation) for d in dists],
                      dtype=np.int32)
    return _core.TabularSet(offset, x, p, interp)


def tabulated1d_set(funcs):
    """Store tabulated functions end to end.

    Parameters
    ----------
    funcs : Iterable of openmc.data.Tabulated1D
        Functions to store

    Returns
    -------
    ndpp._core.Tabulated1DSet
        The functions, in order

    """
    lengths = [len(f.x) for f in funcs]
    offset = np.zeros(len(lengths) + 1, dtype=np.uint64)
    offset[1:] = np.cumsum(lengths)
    n_regions = [len(f.breakpoints) for f in funcs]
    region_offset = np.zeros(len(n_regions) + 1, dtype=np.uint64)
    region_offset[1:] = np.cumsum(n_regions)
    x = np.concatenate([np.asarray(f.x, dtype=np.float64) for f in funcs])
    y = np.concatenate([np.asarray(f.y, dtype=np.float64) for f in funcs])
    bp = np.concatenate([np.asarray(f.breakpoints, dtype=np.int64)
                         for f in funcs])
    it = np.concatenate([np.asarray(f.interpolation, dtype=np.int64)
                         for f in funcs])
    return _core.Tabulated1DSet(offset, x, y, region_offset, bp, it)


def kalbach_mann_table(dist):
    """Convert Kalbach-Mann data to the C++ core.

    Parameters
    ----------
    dist : openmc.data.KalbachMann
        Distribution to convert

    Returns
    -------
    ndpp._core.KalbachMannTable
        The distribution

    Raises
    ------
    UnsupportedDataError
        If an outgoing energy distribution is not tabular (one with discrete
        lines is an openmc.stats.Mixture), or the slope and precompound
        fraction of an incoming energy are on different grids

    """
    _check_tabular(dist.energy_out, 'Kalbach-Mann outgoing energy')
    if any(not np.array_equal(s.x, r.x)
           for s, r in zip(dist.slope, dist.precompound)):
        raise UnsupportedDataError(
            'Kalbach-Mann slope and precompound fraction on different '
            'outgoing energy grids')
    return _core.KalbachMannTable(
        np.ascontiguousarray(dist.energy, dtype=np.float64),
        tabular_set(dist.energy_out), tabulated1d_set(dist.slope),
        tabulated1d_set(dist.precompound))


def _check_tabular(dists, what):
    """Raise UnsupportedDataError unless every distribution is tabular."""
    for d in dists:
        if type(d) is not openmc.stats.Tabular:
            raise UnsupportedDataError(
                f'{what} distributions of type {type(d).__name__}')


def _as_mu_table(mu):
    """A cosine distribution as tabular or discrete: uniform ones as
    two-point histograms, and Legendre expansions and mixtures tabulated
    (:func:`ndpp.distributions.as_angular_tabular`)."""
    if type(mu) is openmc.stats.Tabular:
        return mu
    if type(mu) is openmc.stats.Uniform:
        prob = 1. / (mu.b - mu.a)
        return openmc.stats.Tabular(np.array([mu.a, mu.b]),
                                    np.array([prob, prob]), 'histogram')
    if type(mu) is openmc.stats.Discrete:
        return mu
    if type(mu) in (openmc.stats.Legendre, openmc.stats.Mixture):
        return as_angular_tabular(mu)
    raise UnsupportedDataError(
        f'cosine distributions of type {type(mu).__name__}')


def correlated_table(dist):
    """Convert correlated angle-energy data to the C++ core.

    Parameters
    ----------
    dist : openmc.data.CorrelatedAngleEnergy
        Distribution to convert

    Returns
    -------
    ndpp._core.CorrelatedTable
        The distribution

    Raises
    ------
    UnsupportedDataError
        If an outgoing energy distribution is not tabular, the cosine
        distributions mix discrete and continuous ones, or their number does
        not match the outgoing energies

    """
    _check_tabular(dist.energy_out, 'correlated outgoing energy')
    mus = [_as_mu_table(mu) for mu_Ein in dist.mu for mu in mu_Ein]
    discrete = [type(mu) is openmc.stats.Discrete for mu in mus]
    if any(discrete) and not all(discrete):
        raise UnsupportedDataError(
            'correlated cosine distributions that mix discrete and '
            'continuous ones')
    if any(len(mu_Ein) != len(e.x)
           for mu_Ein, e in zip(dist.mu, dist.energy_out)):
        raise UnsupportedDataError(
            'correlated data without a cosine distribution for each '
            'outgoing energy')

    mu_offset = np.zeros(len(dist.mu) + 1, dtype=np.uint64)
    mu_offset[1:] = np.cumsum([len(mu_Ein) for mu_Ein in dist.mu])
    if all(discrete):
        # Discrete tables are stored as tabular ones whose law is not used
        mus = [openmc.stats.Tabular(mu.x, mu.p, 'linear-linear',
                                    ignore_negative=True) for mu in mus]
        mu_type = _core.ADIST_DISCRETE
    else:
        mu_type = _core.ADIST_TABULAR
    return _core.CorrelatedTable(
        np.ascontiguousarray(dist.energy, dtype=np.float64),
        tabular_set(dist.energy_out), mu_offset, tabular_set(mus), mu_type)


def uncorrelated_table(dist):
    """Convert uncorrelated angle-energy data to the C++ core.

    Parameters
    ----------
    dist : openmc.data.UncorrelatedAngleEnergy
        Distribution to convert

    Returns
    -------
    ndpp._core.UncorrelatedTable
        The distribution

    Raises
    ------
    UnsupportedDataError
        Unless the outgoing energy distribution is an
        openmc.data.ContinuousTabular of tabular densities, or an
        openmc.data.MaxwellEnergy, Evaporation, WattEnergy or
        GeneralEvaporation, and the cosine distribution is absent
        (isotropic) or an openmc.data.AngleDistribution of continuous
        densities

    """
    edist = dist.energy
    analytic = _analytic_energy(edist)
    if analytic is not None:
        return _core.UncorrelatedTable(*analytic, *_angle_tables(dist.angle))
    if type(edist) is not openmc.data.ContinuousTabular:
        raise UnsupportedDataError(
            f'outgoing energy distributions of type {type(edist).__name__}')
    if len(edist.energy) < 2:
        raise UnsupportedDataError(
            'tabulated outgoing energy distributions at a single incoming '
            'energy')
    _check_tabular(edist.energy_out, 'outgoing energy')
    # A single histogram interpolation region between the incoming energies
    # takes the lower table, as OpenMC samples it; otherwise the tables are
    # interpolated with unit-base interpolation
    histogram = bool(len(edist.interpolation) == 1 and
                     edist.interpolation[0] == 1)

    angle_energy, adist = _angle_tables(dist.angle)
    return _core.UncorrelatedTable(
        np.ascontiguousarray(edist.energy, dtype=np.float64),
        tabular_set(edist.energy_out), histogram, angle_energy, adist)


def _analytic_energy(edist):
    """Arguments of the analytic ndpp._core.UncorrelatedTable constructor
    before the cosine tables: (law, theta or a, b, g, u), or None if edist is
    not an analytic law."""
    b = g = None
    if type(edist) is openmc.data.MaxwellEnergy:
        law, f = _core.MAXWELL, edist.theta
    elif type(edist) is openmc.data.Evaporation:
        law, f = _core.EVAPORATION, edist.theta
    elif type(edist) is openmc.data.WattEnergy:
        law, f = _core.WATT, edist.a
        b = _function1d_checked(edist.b, 'Watt b parameter')
    elif type(edist) is openmc.data.GeneralEvaporation:
        law, f = _core.GENERAL_EVAPORATION, edist.theta
        if type(edist.g) is not openmc.data.Tabulated1D or \
                len(edist.g.breakpoints) != 1:
            raise UnsupportedDataError(
                'the function g of a general evaporation spectrum must be a '
                'Tabulated1D with one interpolation region')
        g = _tabulated1d(edist.g)
    else:
        return None
    return law, _function1d_checked(f, 'analytic spectrum parameter'), b, g, \
        float(edist.u)


def _angle_tables(angle):
    """Cosine tables of an AngleDistribution as (energy, TabularSet), with
    no tables for isotropic scattering; raises UnsupportedDataError for
    discrete cosines or a single table."""
    if not angle:
        return np.zeros(0), _core.TabularSet(
            np.zeros(1, dtype=np.uint64), np.zeros(0), np.zeros(0),
            np.zeros(0, dtype=np.int32))
    mus = [_as_mu_table(mu) for mu in angle.mu]
    if any(type(mu) is not openmc.stats.Tabular for mu in mus):
        raise UnsupportedDataError(
            'discrete cosine distributions of uncorrelated or two-body data')
    if len(mus) < 2:
        raise UnsupportedDataError(
            'cosine distributions at a single incoming energy')
    return np.ascontiguousarray(angle.energy, dtype=np.float64), \
        tabular_set(mus)


def twobody_tar_table(dist, awr, q_value):
    """Convert two-body scattering data to the C++ core.

    Parameters
    ----------
    dist : openmc.data.UncorrelatedAngleEnergy
        Two-body distribution (center-of-mass cosine data only)
    awr : float
        Atomic weight ratio of the target
    q_value : float
        Reaction Q-value in eV

    Returns
    -------
    ndpp._core.TwoBodyTARTable
        The distribution

    Raises
    ------
    UnsupportedDataError
        If its cosine distributions are discrete

    """
    return _core.TwoBodyTARTable(*_angle_tables(dist.angle), float(awr),
                                 float(q_value))


def compiled_table(dist):
    """C++ table of a distribution, converted on first use.

    Parameters
    ----------
    dist : openmc.data.AngleEnergy
        Distribution

    Returns
    -------
    ndpp._core.KalbachMannTable, ndpp._core.CorrelatedTable,
    ndpp._core.UncorrelatedTable, or ndpp._core.NBodyTable
        The table

    Raises
    ------
    UnsupportedDataError
        If the distribution has no C++ representation

    """
    key = id(dist)
    entry = _CACHE.get(key)
    if entry is not None and entry[0]() is dist:
        return entry[1]

    if isinstance(dist, openmc.data.KalbachMann):
        table = kalbach_mann_table(dist)
    elif isinstance(dist, openmc.data.CorrelatedAngleEnergy):
        table = correlated_table(dist)
    elif isinstance(dist, openmc.data.UncorrelatedAngleEnergy):
        table = uncorrelated_table(dist)
    elif isinstance(dist, openmc.data.NBodyPhaseSpace):
        if dist.n_particles not in (3, 4, 5):
            raise UnsupportedDataError(
                f'N-body phase space with {dist.n_particles} particles')
        table = _core.NBodyTable(
            float(dist.total_mass), float(dist.atomic_weight_ratio),
            float(dist.q_value), int(dist.n_particles))
    else:
        raise UnsupportedDataError(
            f'angle-energy distributions of type {type(dist).__name__}')

    return _store(key, dist, table)


def compiled_twobody_table(dist, awr, q_value):
    """C++ two-body table of a distribution, converted on first use.

    Parameters
    ----------
    dist : openmc.data.UncorrelatedAngleEnergy
        Two-body distribution
    awr : float
        Atomic weight ratio of the target
    q_value : float
        Reaction Q-value in eV

    Returns
    -------
    ndpp._core.TwoBodyTARTable
        The table

    """
    key = (id(dist), float(awr), float(q_value))
    entry = _CACHE.get(key)
    if entry is not None and entry[0]() is dist:
        return entry[1]
    return _store(key, dist, twobody_tar_table(dist, awr, q_value))


def _store(key, dist, table):
    """Cache the table of a distribution and return it."""
    # Drop entries of deleted distributions before adding this one
    for k in [k for k, (ref, _) in _CACHE.items() if ref() is None]:
        del _CACHE[k]
    _CACHE[key] = (weakref.ref(dist), table)
    return table


def _tabulated1d(f):
    """An openmc.data.Tabulated1D as ndpp._core.Tabulated1D."""
    return _core.Tabulated1D(
        np.ascontiguousarray(f.x, dtype=np.float64),
        np.ascontiguousarray(f.y, dtype=np.float64),
        np.ascontiguousarray(f.breakpoints, dtype=np.int64),
        np.ascontiguousarray(f.interpolation, dtype=np.int64))


def function1d(f):
    """Convert a function of incoming energy to the C++ core.

    Parameters
    ----------
    f : openmc.data.Function1D
        Function to convert

    Returns
    -------
    ndpp._core.Function1D or None
        The function, or None unless it is an openmc.data.Tabulated1D or an
        openmc.data.Polynomial

    """
    if type(f) is openmc.data.Tabulated1D:
        return _core.Function1D(_tabulated1d(f))
    if type(f) is openmc.data.Polynomial:
        # numpy evaluates a Polynomial at off + scl * x, then by Horner's
        # rule
        off, scl = np.polynomial.polyutils.mapparms(f.domain, f.window)
        return _core.Function1D(np.ascontiguousarray(f.coef,
                                                     dtype=np.float64),
                                float(off), float(scl))
    return None


def _function1d_checked(f, what):
    """:func:`function1d`, raising UnsupportedDataError for other types."""
    out = function1d(f)
    if out is None:
        raise UnsupportedDataError(f'{what} of type {type(f).__name__}')
    return out


def is_two_body(dist):
    """Whether a distribution is two-body scattering: uncorrelated data with
    no outgoing energy distribution (elastic) or a discrete level."""
    return isinstance(dist, openmc.data.UncorrelatedAngleEnergy) and \
        (dist.energy is None or
         isinstance(dist.energy, openmc.data.LevelInelastic))


def reaction_table(rxn, product, xs, awr):
    """Convert a reaction product to the C++ driver.

    Parameters
    ----------
    rxn : openmc.data.Reaction
        Reaction
    product : openmc.data.Product
        Outgoing neutron
    xs : openmc.data.Tabulated1D
        Reaction cross section at the temperature of interest
    awr : float
        Atomic weight ratio of the target

    Returns
    -------
    ndpp._core.ReactionTable
        The reaction

    Raises
    ------
    UnsupportedDataError
        If any of its data has no C++ representation

    """
    if type(xs) is not openmc.data.Tabulated1D:
        raise UnsupportedDataError(
            f'reaction cross sections of type {type(xs).__name__}')
    yield_ = _function1d_checked(product.yield_, 'product yield')
    _check_frame(product, rxn.center_of_mass)
    dists, applicability = _product_distributions(product, awr,
                                                  rxn.q_reaction)
    return _core.ReactionTable(_tabulated1d(xs), yield_, dists, applicability,
                               bool(rxn.center_of_mass),
                               float(rxn.q_reaction))


def _check_frame(product, center_of_mass):
    """Raise UnsupportedDataError for distributions that the C++ core does
    not integrate in the frame of their reaction: Kalbach-Mann data in the
    laboratory frame, and correlated data with discrete cosines in the
    center-of-mass frame."""
    for dist in product.distribution:
        if isinstance(dist, openmc.data.KalbachMann) and not center_of_mass:
            raise UnsupportedDataError(
                'Kalbach-Mann data in the laboratory frame')
        if isinstance(dist, openmc.data.CorrelatedAngleEnergy) and \
                center_of_mass and \
                any(type(mu) is openmc.stats.Discrete
                    for mu_Ein in dist.mu for mu in mu_Ein):
            raise UnsupportedDataError(
                'correlated data with discrete cosines in the '
                'center-of-mass frame')


def check_free_gas_angles(product):
    """Make sure the free-gas kernel can use the center-of-mass cosine
    distributions of an elastic scattering product.

    The kernel (:mod:`ndpp.freegas_sab`) integrates histogram or
    linear-linear cosine tables that span [-1, 1]; uniform distributions and
    Legendre expansions are converted to such tables.

    Parameters
    ----------
    product : openmc.data.Product
        Outgoing neutron of elastic scattering

    Raises
    ------
    UnsupportedDataError
        If a cosine table uses another interpolation law or does not span
        [-1, 1]

    """
    for dist in product.distribution:
        if not is_two_body(dist) or not dist.angle:
            continue
        for mu in dist.angle.mu:
            mu = _as_mu_table(mu)
            if type(mu) is not openmc.stats.Tabular:
                continue
            if mu.interpolation not in ('histogram', 'linear-linear') or \
                    mu.x[0] != -1. or mu.x[-1] != 1.:
                raise UnsupportedDataError(
                    'free-gas elastic scattering with center-of-mass cosine '
                    'tables that are not histogram or linear-linear on '
                    '[-1, 1]')


def _product_distributions(product, awr, q_value):
    """Distribution tables and applicabilities of a product, as the C++
    ReactionTable and ChiTable use them."""
    dists = []
    for dist in product.distribution:
        if is_two_body(dist):
            table = compiled_twobody_table(dist, awr, q_value)
        else:
            table = compiled_table(dist)
        dists.append(table)
    # The applicabilities are used only when there is more than one;
    # otherwise each distribution has a weight of one
    applicability = []
    if len(product.applicability) > 1:
        if len(product.applicability) != len(dists):
            raise UnsupportedDataError(
                'products with a different number of applicabilities and '
                'distributions')
        for a in product.applicability:
            applicability.append(_function1d_checked(a, 'applicability'))
    elif len(dists) > 1:
        one = _core.Function1D(np.ones(1), 0., 1.)
        applicability = [one] * len(dists)
    return dists, applicability


def chi_table(rxn, awr, n_delayed):
    """Convert the fission neutron products of a reaction to the C++
    driver.

    Parameters
    ----------
    rxn : openmc.data.Reaction
        Fission reaction
    awr : float
        Atomic weight ratio of the target
    n_delayed : int
        Number of delayed neutron precursor groups

    Returns
    -------
    ndpp._core.ChiTable
        The spectra

    Raises
    ------
    UnsupportedDataError
        If any of the data has no C++ representation

    """
    products = []
    delay_index = 0
    for product in rxn.products:
        if product.particle != 'neutron':
            continue
        if product.emission_mode in ('prompt', 'total'):
            column = 1
        elif product.emission_mode == 'delayed':
            column = 2 + delay_index
            delay_index += 1
        else:
            continue
        if column > 1 + n_delayed:
            raise ValueError('more delayed neutron products than the '
                             f'{n_delayed} precursor groups')
        yield_ = _function1d_checked(product.yield_, 'fission neutron yield')
        converted = _product_distributions(product, awr, rxn.q_reaction)
        products.append((column, yield_) + converted)
    return _core.ChiTable(products, int(n_delayed), bool(rxn.center_of_mass),
                          float(rxn.q_reaction))


def thermal_elastic(xs, dist):
    """Convert one thermal elastic component to the C++ core.

    Parameters
    ----------
    xs : openmc.data.Function1D
        Cross section of the component
    dist : openmc.data.AngleEnergy
        Its distribution (see :func:`ndpp.thermal.sab_elastic_parts`)

    Returns
    -------
    ndpp._core.ThermalElastic
        The component

    Raises
    ------
    UnsupportedDataError
        If it has no C++ representation

    """
    if isinstance(dist, openmc.data.CoherentElasticAE):
        if not isinstance(xs, openmc.data.CoherentElastic):
            raise UnsupportedDataError(
                f'coherent elastic cross sections of type {type(xs).__name__}')
        return _core.ThermalElastic.coherent(
            np.ascontiguousarray(xs.bragg_edges, dtype=np.float64),
            np.ascontiguousarray(xs.factors, dtype=np.float64))
    elif isinstance(dist, openmc.data.IncoherentElasticAEDiscrete):
        mu_out = np.asarray(dist.mu_out, dtype=np.float64)
        if type(xs) is not openmc.data.Tabulated1D or mu_out.ndim != 2 or \
                mu_out.shape[0] != len(xs.x):
            raise UnsupportedDataError(
                'discrete incoherent elastic data without a Tabulated1D cross '
                'section and a row of cosines at each of its energies')
        return _core.ThermalElastic.incoherent_discrete(
            _tabulated1d(xs), np.ascontiguousarray(mu_out.ravel()),
            mu_out.shape[1])
    elif isinstance(dist, openmc.data.IncoherentElasticAE):
        W = float(dist.debye_waller)
        if type(xs) is openmc.data.Tabulated1D:
            return _core.ThermalElastic.incoherent(
                _tabulated1d(xs), 0., 0., W, IE_POINTS, IE_WEIGHTS)
        elif isinstance(xs, openmc.data.IncoherentElastic):
            return _core.ThermalElastic.incoherent(
                None, float(xs.bound_xs), float(xs.debye_waller), W,
                IE_POINTS, IE_WEIGHTS)
        raise UnsupportedDataError(
            f'incoherent elastic cross sections of type {type(xs).__name__}')
    raise UnsupportedDataError(
        f'thermal elastic distributions of type {type(dist).__name__}')


def thermal_table(inelastic_xs, inelastic_args, continuous, elastic_parts,
                  energy_max):
    """Gather the thermal scattering data of one temperature for the C++
    core (:func:`ndpp._core.process_thermal`).

    Parameters
    ----------
    inelastic_xs : openmc.data.Function1D
        Inelastic cross section
    inelastic_args : tuple
        For discrete data, (outgoing energies, cosines, weights): outgoing
        energies indexed by [incoming energy, outgoing energy], cosines by
        [incoming energy, outgoing energy, cosine], and the weight of each
        outgoing energy and cosine; for continuous data, (tabulated
        energies, tables, nearest): the normalized results of each tabulated
        incoming energy, indexed by [table, outgoing group, order or bin],
        and whether the nearest table is used between them (else linear
        interpolation)
    continuous : bool
        Whether the inelastic data is continuous
    elastic_parts : list of 2-tuple
        (cross section, distribution) pairs of the elastic components
    energy_max : float
        Maximum energy of the thermal scattering table in eV

    Returns
    -------
    ndpp._core.ThermalTable
        The data

    Raises
    ------
    UnsupportedDataError
        If some of it has no C++ representation

    """
    if type(inelastic_xs) is not openmc.data.Tabulated1D:
        raise UnsupportedDataError(
            'thermal inelastic cross sections of type '
            f'{type(inelastic_xs).__name__}')
    elastic = [thermal_elastic(xs, dist) for xs, dist in elastic_parts]
    empty = np.zeros(0)
    if continuous:
        energy, tables, nearest = inelastic_args
        tables = np.asarray(tables, dtype=np.float64)
        if len(energy) < 2:
            raise UnsupportedDataError(
                'continuous thermal inelastic data at a single incoming '
                'energy')
        return _core.ThermalTable(
            _tabulated1d(inelastic_xs), True, empty, empty, empty, 1,
            np.ascontiguousarray(energy, dtype=np.float64),
            np.ascontiguousarray(tables.ravel()), bool(nearest), elastic,
            float(energy_max))
    Eout_data, mu_data, wgt = (np.asarray(a, dtype=np.float64)
                               for a in inelastic_args)
    if Eout_data.ndim != 2 or mu_data.ndim != 3 or \
            Eout_data.shape[0] != len(inelastic_xs.x) or \
            mu_data.shape[:2] != Eout_data.shape or \
            len(wgt) != Eout_data.shape[1]:
        raise UnsupportedDataError(
            'discrete thermal inelastic data whose outgoing energies, '
            'cosines and weights do not match its incoming energies')
    return _core.ThermalTable(
        _tabulated1d(inelastic_xs), False,
        np.ascontiguousarray(Eout_data.ravel()),
        np.ascontiguousarray(mu_data.ravel()), np.ascontiguousarray(wgt),
        mu_data.shape[2], empty, empty, False, elastic, float(energy_max))
