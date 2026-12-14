"""Tests of thermal scattering (S(a,b)) processing against independent
references.

Each test builds a small openmc.data.ThermalScattering library and evaluates
the C++ table that :class:`ndpp.Ndpp` builds from it at single incoming
energies (:func:`ndpp._core.evaluate_thermal`), comparing with references
computed directly from the definitions of the data.

"""

import numpy as np
import pytest
from scipy import integrate
from scipy.special import eval_legendre

import openmc.data
import openmc.mgxs
from openmc.data import K_BOLTZMANN

import ndpp
from ndpp import _core
from ndpp.ndpp import FREEGAS_TOLERANCE
from ndpp.tables import compiled_table, thermal_table
from ndpp.thermal import sab_table_breakpoints

import references

T = 294
STR_T = f'{T}K'
KT = T * K_BOLTZMANN
AWR = 11.9
EDGES = np.array([0., 0.01, 0.05, 0.625, 1e3, 2e7])
ORDER = 3


def _library(inelastic_xs, inelastic_dist, elastic=None):
    """A thermal scattering library with the given data at T."""
    tsl = openmc.data.ThermalScattering('c_Test', AWR, 10., [KT])
    tsl.inelastic = openmc.data.ThermalScatteringReaction(
        {STR_T: inelastic_xs}, {STR_T: inelastic_dist})
    if elastic is not None:
        xs, dist = elastic
        tsl.elastic = openmc.data.ThermalScatteringReaction(
            {STR_T: xs}, {STR_T: dist})
    return tsl


def _no_inelastic():
    """Inelastic data with a zero cross section, to test elastic data."""
    Ein = np.array([1e-5, 10.])
    dist = openmc.data.IncoherentInelasticAEDiscrete(
        np.array([[0.5 * E, 2. * E] for E in Ein]),
        np.zeros((2, 2, 2)), skewed=False)
    return openmc.data.Tabulated1D(Ein, [0., 0.]), dist


def _evaluate(tsl, Ein, order=ORDER, mus=None):
    """Results at Ein, as ndpp.Ndpp computes them."""
    fmt = 'legendre' if mus is None else 'histogram'
    # ndpp.Ndpp builds its grids from the group structure with its lowest
    # boundary raised from zero (as Ndpp.process does)
    groups = openmc.mgxs.EnergyGroups(EDGES.copy())
    groups.group_edges[0] = 1e-5
    n = ndpp.Ndpp(tsl.name, None, False, groups, fmt,
                  order if mus is None else len(mus) - 1, library=tsl,
                  num_threads=1)
    table, _ = n._thermal_table(KT, STR_T, mus)
    legendre = mus is None
    return _core.evaluate_thermal(
        table, Ein, EDGES, legendre, order if legendre else 0, mus, AWR, KT,
        0., FREEGAS_TOLERANCE)


def _moments(mus, weights, order=ORDER):
    """sum_i w_i P_l(mu_i) for l = 0..order."""
    return np.array([np.sum(weights * eval_legendre(l, np.asarray(mus)))
                     for l in range(order + 1)])


def _group(E):
    return int(np.searchsorted(EDGES, E, side='right')) - 1


@pytest.mark.parametrize('Ein', [3e-3, 0.02, 0.2])
def test_coherent_elastic(Ein):
    # Each Bragg edge E_i below Ein scatters with probability s_i / Ein
    # (s_i the increments of the cumulative factors) to the lab cosine
    # 1 - 2 E_i / Ein, without a change of energy
    edges = np.array([2e-3, 5e-3, 1.2e-2, 3e-2, 0.1])
    factors = np.cumsum([0.01, 0.02, 0.015, 0.03, 0.02])
    xs = openmc.data.CoherentElastic(edges, factors)
    dist = openmc.data.CoherentElasticAE(xs)
    tsl = _library(*_no_inelastic(), elastic=(xs, dist))
    result = _evaluate(tsl, Ein)

    below = edges < Ein
    s = np.diff(np.concatenate(([0.], factors)))[below]
    ref = np.zeros((len(EDGES) - 1, ORDER + 1))
    ref[_group(Ein)] = _moments(1. - 2. * edges[below] / Ein, s / Ein)
    assert np.allclose(result, ref, rtol=1e-13, atol=0.)


@pytest.mark.parametrize('Ein', [1e-3, 0.03, 1.5])
def test_incoherent_elastic(Ein):
    # Analytic incoherent elastic scattering: cosine PDF proportional to
    # exp(-2 E W (1 - mu)), cross section sigma_b / 2 (1 - exp(-4 E W)) /
    # (2 E W)
    bound_xs, W = 80., 2.5
    xs = openmc.data.IncoherentElastic(bound_xs, W)
    dist = openmc.data.IncoherentElasticAE(W)
    tsl = _library(*_no_inelastic(), elastic=(xs, dist))
    result = _evaluate(tsl, Ein)

    def pdf(mu):
        return np.exp(-2. * Ein * W * (1. - mu))

    norm = integrate.quad(pdf, -1., 1.)[0]
    ref = np.zeros((len(EDGES) - 1, ORDER + 1))
    for l in range(ORDER + 1):
        ref[_group(Ein), l] = xs(Ein) * integrate.quad(
            lambda mu: pdf(mu) * eval_legendre(l, mu), -1., 1.,
            epsabs=0., epsrel=1e-13)[0] / norm
    # The higher moments of this nearly isotropic distribution are tiny
    assert np.allclose(result, ref, rtol=0., atol=1e-13 * ref[:, 0].sum())


def test_incoherent_elastic_discrete():
    # Equiprobable cosines at each tabulated incoming energy; between two
    # tabulated energies the cosines are interpolated linearly, as OpenMC
    # samples this data
    Ein_tab = np.array([1e-3, 2e-2, 1.])
    mu_out = np.array([np.linspace(-0.8, 0.95, 6),
                       np.linspace(-0.5, 0.99, 6),
                       np.linspace(0.2, 1., 6)])
    xs = openmc.data.Tabulated1D(Ein_tab, [2., 3., 4.])
    dist = openmc.data.IncoherentElasticAEDiscrete(mu_out)
    tsl = _library(*_no_inelastic(), elastic=(xs, dist))
    for Ein in (2e-2, 0.5):
        f = (Ein - Ein_tab[1]) / (Ein_tab[2] - Ein_tab[1])
        mus = (1. - f) * mu_out[1] + f * mu_out[2]
        sigma = 3. + f
        result = _evaluate(tsl, Ein)
        ref = np.zeros((len(EDGES) - 1, ORDER + 1))
        # Each cosine smeared uniformly over the smaller gap to its
        # neighbors, as OpenMC samples it
        ref[_group(Ein)] = references.smeared(mus, sigma / 6., ORDER)
        assert np.allclose(result, ref, rtol=1e-12, atol=1e-13)
        mu_bins = np.linspace(-1., 1., 9)
        result = _evaluate(tsl, Ein, mus=mu_bins)
        ref = np.zeros((len(EDGES) - 1, len(mu_bins) - 1))
        ref[_group(Ein)] = references.smeared(mus, sigma / 6.,
                                              mus=mu_bins)
        assert np.allclose(result, ref, rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize('skewed', [False, True])
def test_discrete_inelastic(skewed):
    # At a tabulated incoming energy, each outgoing energy has weight 1 / N
    # (with skewed data the first and last two have relative weights 0.1 and
    # 0.4) and each of its cosines an equal share of it
    Ein_tab = np.array([1e-3, 0.1, 1.])
    n_eout, n_mu = 6, 4
    rng = np.random.default_rng(3)
    e_out = np.array([E * np.sort(rng.uniform(0.05, 3., n_eout))
                      for E in Ein_tab])
    mu_out = rng.uniform(-1., 1., (len(Ein_tab), n_eout, n_mu))
    xs = openmc.data.Tabulated1D(Ein_tab, [5., 4., 3.])
    dist = openmc.data.IncoherentInelasticAEDiscrete(e_out, mu_out,
                                                     skewed=skewed)
    tsl = _library(xs, dist)

    i = 1
    result = _evaluate(tsl, Ein_tab[i])
    w = np.ones(n_eout)
    if skewed:
        w[[0, -1]] = 0.1
        w[[1, -2]] = 0.4
    w /= w.sum()
    ref = np.zeros((len(EDGES) - 1, ORDER + 1))
    for j in range(n_eout):
        ref[_group(e_out[i, j])] += _moments(
            mu_out[i, j], np.full(n_mu, 4. * w[j] / n_mu))
    assert np.allclose(result, ref, rtol=1e-12, atol=1e-15)

    # The histogram bins of each outgoing energy hold its cosines
    mus = np.linspace(-1., 1., 9)
    result = _evaluate(tsl, Ein_tab[i], mus=mus)
    ref = np.zeros((len(EDGES) - 1, len(mus) - 1))
    for j in range(n_eout):
        k = np.searchsorted(mus, mu_out[i, j], side='right') - 1
        np.add.at(ref[_group(e_out[i, j])], k, 4. * w[j] / n_mu)
    assert np.allclose(result, ref, rtol=1e-12, atol=1e-15)


# Continuous inelastic data: three tabulated incoming energies, each with a
# linear-linear outgoing energy table that scales with the incoming energy,
# and four equally probable cosines at each outgoing energy, different at
# each
ENERGY = np.array([1., 2., 4.])
FRAC = np.array([0., 0.5, 1., 1.5, 3.])
SHAPE = np.array([0., 1., 2., 1., 0.])
XS = openmc.data.Tabulated1D([0.5, 10.], [3., 3.])
FINE = np.array([0., 0.25, 0.5, 0.8, 1., 1.3, 1.5, 2., 2.5, 3., 4., 5., 6.,
                 8., 12., 20.])
TWO_GROUPS = np.array([0., 5., 20.])


def _continuous_dist():
    tables, cosines = [], []
    for E in ENERGY:
        t = openmc.stats.Tabular(E * FRAC, SHAPE, 'linear-linear')
        t.normalize()
        tables.append(t)
        row = []
        for j in range(len(FRAC)):
            d = openmc.stats.Discrete(
                np.array([-0.7, -0.3, 0.1, 0.8]) * (1. - 0.15 * j) + 0.05 * j
                + 0.02 * E, np.full(4, 0.25))
            d.c = np.cumsum(d.p)
            row.append(d)
        cosines.append(row)
    return openmc.data.IncoherentInelasticAE(
        np.array([len(ENERGY)]), np.array([2]), ENERGY, tables, cosines)


DIST = _continuous_dist()


def _continuous(Ein, nearest, edges=TWO_GROUPS, order=1, mus=None):
    table = thermal_table(
        XS, (ENERGY, nearest, compiled_table(DIST)), True, [], 10.)
    return _core.evaluate_thermal(
        table, Ein, edges, mus is None, order, mus, AWR, KT, 0.,
        FREEGAS_TOLERANCE)


def _table_reference(i, edges, order=None, mus=None):
    """Normalized results of table i at its own incoming energy"""
    t = DIST.energy_out[i]
    cosines = [d.x for d in DIST.mu[i]]
    r = references.thermal_continuous(t.x, t.p, cosines, edges, order, mus)
    return r / (r[:, 0].sum() if mus is None else r.sum())


def _sample_openmc(Ein, n, rng, cosines=False):
    """Outgoing energies (and, with cosines, cosines) sampled as OpenMC's
    IncoherentInelasticAE samples them: the nearest table (the lower one at
    a midpoint, the first below the data and the last above it), an
    outgoing energy from its linear-linear PDF, and then the shift to Ein.
    The cosine is one of the equiprobable cosines interpolated between the
    two bracketing outgoing energies with the CDF fraction, then smeared
    uniformly over the smaller distance to its interpolated neighbors."""
    i = min(max(np.searchsorted(ENERGY, Ein, side='right') - 1, 0),
            len(ENERGY) - 2)
    f = (Ein - ENERGY[i]) / (ENERGY[i + 1] - ENERGY[i])
    near = i + 1 if f > 0.5 else i
    t = DIST.energy_out[near]
    x, p, c = t.x, t.p, t.cdf()
    r = rng.random(n)
    j = np.minimum(np.searchsorted(c, r, side='right') - 1, len(x) - 2)
    frac = (p[j + 1] - p[j]) / (x[j + 1] - x[j])
    with np.errstate(divide='ignore', invalid='ignore'):
        E = np.where(frac == 0., x[j] + (r - c[j]) / p[j],
                     x[j] + (np.sqrt(np.maximum(
                         0., p[j]**2 + 2. * frac * (r - c[j]))) - p[j])
                     / frac)
    E_l = ENERGY[near]
    E = np.where(E < 0.5 * E_l, E * (2. * Ein / E_l - 1.), E + Ein - E_l)
    if not cosines:
        return E
    table = np.array([d.x for d in DIST.mu[near]])
    n_mu = table.shape[1]
    fc = (r - c[j]) / (c[j + 1] - c[j])
    mu_all = (1. - fc)[:, None] * table[j] + fc[:, None] * table[j + 1]
    k = rng.integers(n_mu, size=n)
    rows = np.arange(n)
    mu = mu_all[rows, k]
    left = np.where(k == 0, -2. - mu,
                    mu_all[rows, np.maximum(k - 1, 0)])
    right = np.where(k == n_mu - 1, 2. - mu,
                     mu_all[rows, np.minimum(k + 1, n_mu - 1)])
    mu = mu + np.minimum(mu - left, right - mu) * (rng.random(n) - 0.5)
    return E, mu


@pytest.mark.parametrize('Ein', [0.7, 1., 1.3, 1.5, 1.6, 2., 2.9, 3.2, 4.,
                                 6.])
def test_nearest_table(Ein):
    # Group probabilities against Monte Carlo sampling of the data as
    # OpenMC samples it, including the shift of the outgoing energy from
    # the nearest table's incoming energy to Ein
    rng = np.random.default_rng(12345)
    n = 2_000_000
    E = _sample_openmc(Ein, n, rng)
    counts = np.histogram(E, FINE)[0]
    ref = counts / counts.sum()
    sigma = np.sqrt(ref * (1. - ref) / n) + 1e-12
    result = _continuous(Ein, True, FINE, 0)[:, 0] / 3.
    assert np.isclose(result.sum(), 1.)
    assert np.all(np.abs(result - ref) < 5. * sigma + 1e-4 * ref)


def test_nearest_table_tabulated():
    # At a tabulated energy there is no shift: the table's own group
    # probabilities, from the integral of its linear-linear PDF
    for i, Ein in enumerate(ENERGY):
        t = DIST.energy_out[i]

        def cdf(E):
            # Exact integral of the linear-linear PDF up to E
            total = 0.
            for j in range(len(t.x) - 1):
                a, b = t.x[j], min(t.x[j + 1], E)
                if b <= a:
                    break
                pb = np.interp(b, t.x, t.p)
                total += 0.5 * (t.p[j] + pb) * (b - a)
            return total

        cdf = np.array([cdf(E) for E in FINE])
        result = _continuous(Ein, True, FINE, 0)[:, 0] / 3.
        assert np.allclose(result, np.diff(cdf) / cdf[-1], rtol=0.,
                           atol=1e-13)


def test_linear_between_tables():
    # Legacy linear interpolation: the normalized results of the two
    # bracketing tables at their own energies, interpolated in Ein
    def linear(Ein):
        table = thermal_table(XS, (ENERGY, False, compiled_table(DIST)),
                              True, [], 10.)
        return _core.evaluate_thermal(
            table, Ein, TWO_GROUPS, True, 1, None, AWR, KT, 0.,
            FREEGAS_TOLERANCE)
    t1 = _table_reference(1, TWO_GROUPS, 1)
    t2 = _table_reference(2, TWO_GROUPS, 1)
    assert np.allclose(linear(3.), 3. * 0.5 * (t1 + t2), rtol=1e-9)
    assert np.allclose(linear(2.), 3. * t1, rtol=1e-9)


@pytest.mark.parametrize('histogram', [False, True])
def test_smeared_cosines_tabulated(histogram):
    # At each tabulated energy: cosines interpolated within each outgoing
    # energy interval and smeared, against adaptive quadrature
    # (references.thermal_continuous)
    mus = np.linspace(-1., 1., 11) if histogram else None
    order = None if histogram else 3
    for i, Ein in enumerate(ENERGY):
        result = _continuous(Ein, True, FINE, 3, mus) / 3.
        ref = _table_reference(i, FINE, order, mus)
        assert np.allclose(result, ref, rtol=0., atol=1e-10)


@pytest.mark.parametrize('Ein', [1.3, 2., 2.9, 3.2])
def test_nearest_table_moments(Ein):
    # P0-P3 moments of each group against Monte Carlo sampling as OpenMC
    # samples (shift, in-interval cosine interpolation and smearing)
    rng = np.random.default_rng(54321)
    n = 2_000_000
    E, mu = _sample_openmc(Ein, n, rng, cosines=True)
    g = np.searchsorted(TWO_GROUPS, E, side='right') - 1
    P = np.array([eval_legendre(k, mu) for k in range(ORDER + 1)])
    result = _continuous(Ein, True, TWO_GROUPS, ORDER) / 3.
    for grp in range(len(TWO_GROUPS) - 1):
        values = np.where(g == grp, P, 0.)
        mean = values.mean(axis=1)
        sigma = values.std(axis=1) / np.sqrt(n) + 1e-12
        assert np.all(np.abs(result[grp] - mean) < 5. * sigma)


def test_breakpoints():
    assert np.array_equal(sab_table_breakpoints(ENERGY, False), ENERGY)
    breaks = np.sort(sab_table_breakpoints(ENERGY, True))
    # The ends, each midpoint, and the next float above each midpoint
    assert np.array_equal(breaks[[0, -1]], [1., 4.])
    assert 1.5 in breaks and 3. in breaks
    assert np.nextafter(1.5, np.inf) in breaks
    # The result changes table exactly between the two points at a midpoint
    for mid in (1.5, 3.):
        above = np.nextafter(mid, np.inf)
        assert not np.allclose(_continuous(mid, True, FINE),
                               _continuous(above, True, FINE))
